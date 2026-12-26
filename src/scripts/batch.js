// Batch logic: read pairing, the request queue, result facts, and ZIP contents.
// Kept DOM-free so Node's built-in test runner can verify it.
import { extractCleanFasta, isChromatogramName, withoutExtension, wrapFastaSeq } from './sequtils.js';
import { assemblyOutputView, outputConflictSites, primerTrimRepeatsFullMerge, mixedSignals } from './results.js';
import { DELETED, OUTPUT_KEYS, READ_DIRECTIONS, RESULT_LABELS, outputFasta, outputName, outputReport, tsvTable } from './outputs.js';
import { compareToReference } from './reference.js';
import { readCalls } from './evidence.js';
import { identityPercent, isVariant, matchPercent, referenceDifferencesTsv, unalignedBases } from './referenceReport.js';

export const MAX_SAMPLES = 96;

// ==================== PAIRING ====================
const WORD_CUES = new Map([
  ...['f', 'fwd', 'forward', 'sense'].map(word => [word, 'forward']),
  ...['r', 'rev', 'reverse', 'antisense'].map(word => [word, 'reverse']),
]);
const LETTER_CUES = { f: 'forward', r: 'reverse' };
const MIN_PRIMER_DISTANCE = 100; // bases between the names of a forward and a reverse primer

// Use the clearest kind of direction cue in a name. F, R and numbers such as 27F win over
// F1 or R1, which win over an ending such as Sample12F. This keeps a variant name such as
// K12R out of the decision in K12R_F.ab1. The numbers 1 and 2 are not cues: in a batch they
// usually number the samples. A `number` can be a primer (27F) or a sample (colony 1F).
function directionCues(tokens) {
  const tiers = [[], [], []];
  for (const [index, token] of tokens.entries()) {
    const text = token.toLowerCase(), last = LETTER_CUES[text.at(-1)];
    if (WORD_CUES.has(text)) tiers[0].push({ index, kind: 'word', direction: WORD_CUES.get(text) });
    else if (/^m13[fr]$/.test(text)) tiers[0].push({ index, kind: 'word', direction: last });
    else if (/^\d+[fr]$/.test(text)) tiers[0].push({ index, kind: 'number', direction: last });
    else if (/^[fr]1$/.test(text)) tiers[1].push({ index, kind: 'word', direction: LETTER_CUES[text[0]] });
    else if (/\d[fr]$/.test(text)) tiers[2].push({ index, kind: 'ending', direction: last });
  }
  return tiers.find(tier => tier.length) || [];
}

function parseReadName(filename) {
  const parts = withoutExtension(filename).split(/([._\-\s]+)/);
  const tokens = parts.filter((_, i) => i % 2 === 0);
  const separators = parts.filter((_, i) => i % 2 === 1);
  const cues = directionCues(tokens);
  const directions = new Set(cues.map(cue => cue.direction));
  return { tokens, separators, cues, direction: directions.size === 1 ? cues[0].direction : null, conflicting: directions.size > 1 };
}

const isWell = token => /^[A-H](?:0?[1-9]|1[0-2])$/i.test(token);
const isOrderNumber = token => /^\d{5,}$/.test(token);

// Primers named after their position lie at least one amplicon apart, like 27F and 1492R.
// Sample numbers such as 1F and 2R are closer.
function arePrimers(first, second) {
  const position = ({ tokens, cues: [cue] }) => cue?.kind === 'number' ? parseInt(tokens[cue.index], 10) : NaN;
  const [forward, reverse] = first.direction === 'reverse' ? [second, first] : [first, second];
  return position(reverse) - position(forward) >= MIN_PRIMER_DISTANCE;
}

// The part of a file name that identifies the sample. The direction is left out, but its
// number stays unless `without` lists that kind of cue as a primer name. `ignoreIds` treats
// plate wells and order numbers as interchangeable, and `skip` leaves out one more token.
function sampleKey({ tokens, separators, cues }, { without = [], ignoreIds = false, skip = -1 } = {}) {
  const key = [];
  let name = '';
  let specific = false;
  for (let [index, token] of tokens.entries()) {
    const cue = cues.find(item => item.index === index);
    if (index === skip || !token || (cue && (cue.kind === 'word' || without.includes(cue.kind)))) continue;
    if (cue) token = token.slice(0, -1);
    if (ignoreIds && (isWell(token) || isOrderNumber(token))) {
      key.push(isWell(token) ? '{well}' : '{number}');
      continue;
    }
    key.push(token.toLowerCase());
    specific = true;
    name += (name ? separators[index - 1] : '') + token;
  }
  return specific ? { key: key.join('_'), name } : null;
}

const PRIMER_NUMBERS = { without: ['number'] }, PRIMER_NAMES = { without: ['number', 'ending'] };

// Name a pair made by hand after its first file, without the read direction.
export function pairName(first, second) {
  const [parsed, mate] = [first, second].map(({ name }) => parseReadName(name));
  return (parsed.direction && sampleKey(parsed, arePrimers(parsed, mate) ? PRIMER_NUMBERS : {})?.name) || withoutExtension(first.name);
}

// Put a known forward read first when someone pairs two files by hand.
export function orderReads(first, second) {
  const [a, b] = [first, second].map(({ name }) => parseReadName(name).direction);
  return a !== b && (a === 'reverse' || b === 'forward') ? [second, first] : [first, second];
}

// Pair reads only when one forward and one reverse file, out of the whole list, share a
// sample key. Later steps ignore more of the name but still count every file, so a missing
// mate cannot easily pull in a read from another sample. Those pairs are marked as partial.
export function pairReads(reads) {
  const parsed = reads.map(({ name }) => parseReadName(name));
  const paired = new Set();
  const pairs = [];

  function candidates(options) {
    const groups = new Map();
    for (const [index, read] of parsed.entries()) {
      const id = read.direction && sampleKey(read, options(read));
      if (!id) continue;
      if (!groups.has(id.key)) groups.set(id.key, { forward: [], reverse: [] });
      groups.get(id.key)[read.direction].push({ index, name: id.name });
    }
    return groups;
  }
  function uniquePairs(options) {
    return [...candidates(options).values()].flatMap(({ forward, reverse }) => {
      if (forward.length !== 1 || reverse.length !== 1) return [];
      const [{ index: first, name }] = forward, [{ index: second }] = reverse;
      return [{ forward: first, reverse: second, name }];
    });
  }
  function accept(found, partial) {
    for (const pair of found) {
      if ([pair.forward, pair.reverse].some(index => paired.has(index) || reads[index].locked)) continue;
      paired.add(pair.forward).add(pair.reverse);
      pairs.push({ ...pair, partial });
    }
  }
  // A primer name such as 27F or ITS1F recurs in several samples, including those paired
  // earlier. A variant such as K12F does not.
  const cueNames = ({ forward, reverse }) => [forward, reverse]
    .map(index => parsed[index].cues.map(cue => parsed[index].tokens[cue.index].toLowerCase()).join()).join('/');
  const recurring = found => found.filter(pair => found.filter(other => cueNames(other) === cueNames(pair)).length > 1);
  const primerPairs = options => uniquePairs(read => ({ ...options(read), ...PRIMER_NUMBERS }))
    .filter(({ forward, reverse }) => arePrimers(parsed[forward], parsed[reverse]));

  accept(uniquePairs(() => ({})), false);
  const primers = primerPairs(() => ({}));
  accept(recurring(primers), false);
  accept(primers, true);
  accept(recurring(uniquePairs(() => PRIMER_NAMES)), true);
  const anyId = () => ({ ignoreIds: true });
  accept(uniquePairs(anyId), true);
  accept(primerPairs(anyId), true);
  accept(recurring(uniquePairs(() => ({ ...PRIMER_NAMES, ...anyId() }))), true);

  // Some tools number the reads as well (sample_1_F and sample_2_R). Accept that only when
  // the whole list follows it for at least two samples; otherwise 1 and 2 may be samples.
  const readNumber = ({ tokens, cues }) => tokens[cues[0]?.index - 1]?.match(/^[12]$/)?.[0];
  const numbered = parsed.filter(read => read.direction && readNumber(read));
  if (numbered.every(read => (read.direction === 'forward') === (readNumber(read) === '1'))) {
    const withoutNumber = read => (readNumber(read) ? { skip: read.cues[0].index - 1 } : {});
    const found = [...uniquePairs(withoutNumber), ...primerPairs(withoutNumber)]
      .filter(({ forward, reverse }) => readNumber(parsed[forward]) && readNumber(parsed[reverse]));
    if (found.length > 1) accept(found, true);
  }

  const exact = candidates(() => ({})), byPrimer = candidates(() => PRIMER_NUMBERS);
  const notes = parsed.map((read, index) => {
    if (paired.has(index) || reads[index].locked) return '';
    if (read.conflicting) return 'The file name suggests both directions.';
    if (!read.direction) return 'No read direction in the file name.';
    const id = sampleKey(read);
    const mate = read.direction === 'forward' ? 'reverse' : 'forward';
    if (!id) return 'No sample name in the file name.';
    const primerGroup = byPrimer.get(sampleKey(read, PRIMER_NUMBERS)?.key);
    const group = exact.get(id.key)[mate].length ? exact.get(id.key)
      : primerGroup?.[mate].some(other => arePrimers(read, parsed[other.index])) ? primerGroup : null;
    if (!group) return `No matching ${mate} file.`;
    return group.forward.length === 1 && group.reverse.length === 1 ? `The matching ${mate} file is in another sample.` : 'More than one file has this sample name.';
  });
  return { pairs, notes };
}

// ==================== SAMPLES ====================
let lastId = 0;

// `reads` holds the forward file and optional reverse file. A single file runs as one read.
export function createSample(reads, name, locked = false) {
  return clearResult({ id: ++lastId, name, renamed: false, reads, locked, note: '' });
}

// `requestId` finds a failed analysis in the server log. `unanswered` marks a sample whose
// last request got no answer.
export function clearResult(sample) {
  return Object.assign(sample, { state: 'waiting', message: '', requestId: '', unanswered: false, result: null, inputs: null, edits: new Map() });
}

// Add files to the list, completing one-file samples when their mate arrives.
// Pairs and samples split by hand stay as they are.
export function arrangeSamples(samples, added = []) {
  const owner = new Map(samples.flatMap(sample => sample.reads.map(read => [read, sample])));
  const files = [...owner.keys(), ...added];
  const { pairs, notes } = pairReads(files.map(file => ({
    name: file.name, locked: owner.has(file) && (owner.get(file).locked || owner.get(file).reads.length > 1),
  })));

  const kept = new Set(samples);
  const created = [];
  for (const { forward, reverse, name, partial } of pairs) {
    const reads = [files[forward], files[reverse]];
    const [target, extra] = reads.map(read => owner.get(read)).filter(Boolean);
    const sample = target || createSample(reads, name);
    if (target) {
      const renamed = [target, extra].find(item => item?.renamed);
      Object.assign(target, { reads, name: renamed?.name ?? name, renamed: Boolean(renamed) });
      clearResult(target);
      kept.delete(extra);
    } else created.push(sample);
    sample.note = partial ? 'Paired by a partial name match. Check both files.' : '';
  }
  const pairedFiles = new Set(pairs.flatMap(({ forward, reverse }) => [files[forward], files[reverse]]));
  for (const file of added) {
    if (!pairedFiles.has(file)) created.push(createSample([file], withoutExtension(file.name)));
  }
  created.sort((a, b) => a.name.localeCompare(b.name, undefined, { numeric: true }));

  const next = [...samples.filter(sample => kept.has(sample)), ...created];
  const noteFor = new Map(files.map((file, index) => [file, notes[index]]));
  for (const sample of next) if (sample.reads.length === 1) sample.note = noteFor.get(sample.reads[0]);
  return next;
}

// Names become folder names and FASTA IDs, so keep letters and digits from any script,
// drop other characters, and number repeats.
export function exportNames(samples) {
  const bases = samples.map(sample => {
    const safe = sample.name.normalize('NFC').replace(/[^\p{L}\p{M}\p{N}._-]+/gu, '_');
    const base = [...safe].slice(0, 80).join('').replace(/^[._]+|[._]+$/g, '') || 'sample';
    return /^(?:con|prn|aux|nul|com\d|lpt\d)(?:\.|$)/i.test(base) ? `sample_${base}` : base; // reserved on Windows
  });
  // A numbered repeat of S1 must not take the name of a sample that is called S1-2.
  const originals = new Set(bases.map(base => base.toLowerCase())), used = new Set();
  return new Map(samples.map((sample, i) => {
    let name = bases[i];
    for (let n = 2; used.has(name.toLowerCase()) || (n > 2 && originals.has(name.toLowerCase())); n++) name = `${bases[i]}-${n}`;
    used.add(name.toLowerCase());
    return [sample, name];
  }));
}

export function repeatedNames(samples) {
  const key = sample => sample.name.trim().toLowerCase();
  const counts = new Map();
  for (const sample of samples) counts.set(key(sample), (counts.get(key(sample)) || 0) + 1);
  return new Set(samples.filter(sample => counts.get(key(sample)) > 1));
}

// ==================== REQUEST QUEUE ====================
// Gateway errors and rate limits concern the server, not the sample.
export function isServerUnavailable(error) {
  return error.name === 'AbortError' || error instanceof TypeError || [429, 502, 503, 504].includes(error.status);
}

// Analyze one sample at a time. A stopped or unreachable server leaves the current sample
// as it was, so continuing later never skips or repeats a finished sample.
export async function runSamples(samples, { send, signal, onChange = () => {}, errorMessage = error => error.message }) {
  for (const [index, sample] of samples.entries()) {
    if (signal.aborted) return { outcome: 'stopped' };
    const before = { state: sample.state, message: sample.message };
    Object.assign(sample, { state: 'analyzing', message: '' });
    onChange(sample, index);
    try {
      const { result, inputs } = await send(sample);
      Object.assign(clearResult(sample), { state: 'done', result, inputs });
    } catch (error) {
      if (signal.aborted || isServerUnavailable(error)) {
        Object.assign(sample, before, { unanswered: !signal.aborted });
        onChange(sample, index);
        return signal.aborted ? { outcome: 'stopped' } : { outcome: 'paused', message: errorMessage(error) };
      }
      Object.assign(clearResult(sample), { state: 'failed', message: errorMessage(error), requestId: error.requestId ?? '' });
    }
    onChange(sample, index);
  }
  return { outcome: 'finished' };
}

// ==================== RESULT FACTS ====================
const measure = fasta => {
  const { seq } = extractCleanFasta(fasta);
  return seq ? { bases: seq.length, uncalled: seq.split('N').length - 1 } : null;
};
export const editCount = edits => [...edits.values()].reduce((sum, changes) => sum + changes.size, 0);

export function sampleStatus(sample) {
  if (sample.state === 'failed') return 'failed';
  if (!sample.result) return 'not analyzed';
  const { request, outputs, overlapPassed } = sample.result;
  if (!request.files.reverse) return 'single read';
  const validated = overlapPassed ?? Boolean(extractCleanFasta(outputs.consensus_strict).seq);
  return validated ? 'assembled' : 'overlap not validated';
}

// Measure the exported sequences, including manual edits, so the list, the summary and
// the FASTA files always agree.
export function sampleFacts(sample) {
  const { result, edits } = sample;
  const status = sampleStatus(sample);
  if (!result) return { status };
  const size = id => measure(outputFasta(result, id, edits.get(id)));
  const facts = { status, warnings: result.warnings, edits: editCount(edits), mixedSignals: mixedSignals(result.reads) };
  if (status === 'single read') return { ...facts, read: size('readF'), primerTrimmed: size('readTrim') };
  const primerTrimmed = primerTrimRepeatsFullMerge(result.outputs) ? null : size('primerTrim');
  if (status !== 'assembled') return { ...facts, candidate: size('full') };
  const { consensus_strict: strict, consensus_full: full } = result.outputs;
  const conflicts = result.alignment ? assemblyOutputView(result.alignment, 'consensus_strict').conflicts : outputConflictSites(strict, full);
  const primary = extractCleanFasta(strict).seq, coded = extractCleanFasta(result.outputs.consensus_strict_iupac).seq;
  const mixed = result.reads ? [...coded].filter((base, i) => base !== primary[i]).length : null; // Older servers do not check this.
  return { ...facts, strict: size('strict'), full: size('full'), primerTrimmed, mixed, conflicts: conflicts.available ? conflicts.rows.length : null };
}

// Compare everything that was sequenced: the full merge, or the primary calls of a single
// read. The high-confidence part alone would hide a change outside the overlap. A comparison
// is null when the reference does not match. Without a validated sequence, the result is null.
export function compareSample(sample, reference) {
  const id = { assembled: 'full', 'single read': 'readF' }[sampleStatus(sample)];
  if (!id) return null;
  const { seq } = extractCleanFasta(outputFasta(sample.result, id, sample.edits.get(id)));
  if (!seq) return null;
  const comparison = compareToReference(seq, reference);
  return { id, comparison, unaligned: comparison && unalignedBases(comparison, reference, seq.length) };
}

// ==================== EXPORT ====================
const SUMMARY_COLUMNS = [
  'sample', 'fasta_id', 'status', 'forward_or_single_file', 'reverse_file',
  'forward_or_single_kept_bases', 'forward_or_single_mean_phred', 'reverse_kept_bases', 'reverse_mean_phred',
  'mixed_signal_bases', 'overlap_compared_bases', 'overlap_identity_percent',
  'high_confidence_bases', 'high_confidence_n', 'conflicts', 'mixed_bases_in_both_reads', 'full_merge_bases', 'full_merge_n',
  'primer_trimmed_bases', 'primer_trimmed_n', 'single_read_bases', 'single_read_n', 'unvalidated_merge_bases',
  'reference_aligned_bases', 'reference_identity_percent', 'reference_variants', 'reference_unaligned_bases',
  'manual_edits', 'warnings', 'message', 'folder', 'request_id',
];

const COMBINED_FASTAS = {
  strict: 'high-confidence-consensus.fasta', full: 'full-merge.fasta', primerTrim: 'primer-trimmed-consensus.fasta',
  readF: 'single-reads.fasta', readTrim: 'primer-trimmed-single-reads.fasta',
};
const combinedPath = (id, validated) => (validated ? '' : 'overlap-not-validated-') + COMBINED_FASTAS[id];
const COMBINED_PATHS = [true, false].flatMap(validated => Object.keys(COMBINED_FASTAS).map(id => combinedPath(id, validated)));

// The same FASTAs and reports as the buttons in the result view.
function sampleFiles({ result, edits }) {
  const { outputs } = result;
  const files = [];
  for (const id of Object.keys(OUTPUT_KEYS)) {
    if (!outputs[OUTPUT_KEYS[id]]) continue;
    const mixed = id.endsWith('Mixed');
    const changes = edits.get(id);
    const fasta = outputFasta(result, id, changes);
    const name = outputName(result, id, changes);
    const repeated = (id.startsWith('primerTrim') && primerTrimRepeatsFullMerge(outputs))
      || (mixed && extractCleanFasta(fasta).seq === extractCleanFasta(outputs[OUTPUT_KEYS[id.slice(0, -5)]]).seq);
    if (fasta && !repeated) files.push({ id, name: `${name}.fasta`, data: fasta, fasta: true });
    if (!mixed) files.push({ id, name: `${name}.txt`, data: outputReport(result, id, changes) });
  }
  return files;
}

// Build every file in the batch ZIP. Combined FASTAs hold validated assemblies and single
// reads; a pair that failed the overlap check only appears in separate, labeled files.
export function batchFiles(samples, {
  created = new Date(), settings = null, primers = null,
  reference = null, compare = sample => compareSample(sample, reference),
} = {}) {
  const names = exportNames(samples);
  const combined = new Map();
  const files = [], rows = [], records = [], comparisons = [];
  const addRecord = (path, header, fasta) => {
    const record = `>${header}\n${wrapFastaSeq(extractCleanFasta(fasta).seq)}\n`;
    combined.set(path, (combined.get(path) || '') + record);
  };

  for (const sample of samples) {
    const name = names.get(sample);
    const { result, edits } = sample;
    const facts = sampleFacts(sample);
    const { status } = facts;
    const validated = status !== 'overlap not validated';
    const folder = result ? `${validated ? 'samples' : 'overlap-not-validated'}/${name}/` : '';
    const contents = result ? sampleFiles(sample) : [];
    const header = id => [name, RESULT_LABELS[id].replace(/^forward-primary$/, 'single-read'),
      edits.get(id)?.size && 'edited', !validated && 'overlap-not-validated'].filter(Boolean).join(' ');
    for (const { id, name: file, data, fasta } of contents) {
      files.push({ path: folder + file, data });
      const isRead = Boolean(READ_DIRECTIONS[id]);
      if (!fasta || id.endsWith('Mixed') || isRead !== (status === 'single read')) continue;
      addRecord(combinedPath(id, validated), header(id), data);
    }
    const { id: comparedId, comparison, unaligned } = (reference && result && compare(sample)) || {};
    if (comparison) comparisons.push({ name: header(comparedId), reference, comparison, calls: readCalls(result, comparedId, edits.get(comparedId)) });

    const [first, second] = sample.reads;
    const analysis = result?.analysis;
    const size = part => [facts[part]?.bases, facts[part]?.uncalled];
    const quality = direction => [result?.reads?.[direction]?.kept, result?.reads?.[direction]?.mean_phred];
    const overlap = result?.overlapCheck;
    rows.push([
      sample.name, name, status, first.name, second?.name, ...quality('forward'), ...quality('reverse'),
      facts.mixedSignals?.map(({ direction, first: from, last: to, indelSize }) =>
        `${second ? `${direction} ` : ''}${from} to ${to}${indelSize ? ` (${indelSize}-base indel)` : ''}`).join('; '),
      overlap?.informative, overlap?.informative ? matchPercent(overlap.matches, overlap.informative) : '',
      ...size('strict'), facts.conflicts, facts.mixed, ...size('full'),
      ...size('primerTrimmed'), ...size('read'), facts.candidate?.bases,
      ...(comparison ? [comparison.identity.compared, identityPercent(comparison.identity), comparison.differences.filter(isVariant).length, unaligned]
        : ['', '', reference && result && (comparedId ? 'no match' : 'skipped'), '']),
      facts.edits || '',
      result?.warnings.join(' | '), sample.message, folder, analysis?.request_id,
    ]);
    records.push({
      sample: sample.name,
      fasta_id: name,
      status,
      message: sample.message || undefined,
      folder: folder || undefined,
      inputs: Object.fromEntries((second ? ['forward', 'reverse'] : ['forward']).map((direction, index) =>
        [second ? direction : 'single', { filename: sample.reads[index].name, sha256: analysis?.inputs?.[direction]?.sha256 }])),
      parameters: result?.request.settings,
      read_quality: result?.reads,
      overlap_check: overlap,
      warnings: result?.warnings,
      manual_edits: facts.edits ? Object.fromEntries([...edits].filter(([, changes]) => changes.size).map(([id, changes]) => {
        const { seq } = extractCleanFasta(result.outputs[OUTPUT_KEYS[id]]);
        return [RESULT_LABELS[id], [...changes].sort(([a], [b]) => a - b)
          .map(([position, base]) => ({ position, automatic_base: seq[position - 1], exported_base: base === DELETED ? null : base }))];
      })) : undefined,
      request_id: analysis?.request_id,
      analyzed_at: analysis?.created_at,
      primer_outcomes: analysis?.primer_outcomes,
      server_outputs: analysis?.outputs,
      software: analysis?.software,
    });
  }

  const manifest = {
    schema_version: 1,
    created_at: created.toISOString(),
    settings,
    primers,
    reference: reference ? { name: reference.name, bases: reference.sequence.length, circular: reference.circular, sha256: reference.hash } : undefined,
    missing: records.filter(({ folder }) => !folder).map(({ sample, status }) => ({ sample, status })),
    samples: records,
  };
  return [
    { path: 'summary.tsv', data: tsvTable([SUMMARY_COLUMNS, ...rows]) },
    ...(reference ? [{ path: 'reference-variants.tsv', data: referenceDifferencesTsv(comparisons) }] : []),
    ...COMBINED_PATHS.filter(path => combined.has(path)).map(path => ({ path, data: combined.get(path) })),
    { path: 'manifest.json', data: `${JSON.stringify(manifest, null, 2)}\n` },
    ...files,
  ];
}

// ==================== DROPPED FOLDERS ====================
const readEntries = reader => new Promise((resolve, reject) => reader.readEntries(resolve, reject));

// Collect dropped files. Folders are searched for chromatograms only, because sequencing
// providers add text and PDF files next to each chromatogram.
export async function filesFromEntries(entries, limit = 1000) {
  const files = [];
  const queue = entries.map(entry => ({ entry, dropped: true }));
  while (queue.length && files.length < limit) {
    const { entry, dropped } = queue.shift();
    if (entry.isDirectory) {
      const reader = entry.createReader();
      // The browser returns a folder in parts and ends with an empty list.
      for (let part = await readEntries(reader); part.length; part = await readEntries(reader)) {
        queue.push(...part.map(child => ({ entry: child, dropped: false })));
      }
    } else if (dropped || (isChromatogramName(entry.name) && !entry.name.startsWith('.'))) {
      files.push(await new Promise((resolve, reject) => entry.file(resolve, reject)));
    }
  }
  return files;
}
