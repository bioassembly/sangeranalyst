import test from 'node:test';
import assert from 'node:assert/strict';
import {
  arrangeSamples, batchFiles, clearResult, compareSample, createSample, exportNames, filesFromEntries, isServerUnavailable,
  orderReads, pairName, pairReads, repeatedNames, runSamples, sampleFacts, sampleStatus,
} from '../src/scripts/batch.js';
import { tsvTable } from '../src/scripts/outputs.js';
import { readAssemblyAlignment } from '../src/scripts/results.js';
import { parseReference } from '../src/scripts/reference.js';
import { createZip } from '../src/scripts/zip.js';

const file = name => ({ name });
function planned(names) {
  const { pairs, notes } = pairReads(names.map(file));
  return { pairs: pairs.map(({ forward, reverse, name }) => `${name}: ${names[forward]} + ${names[reverse]}`), partial: pairs.filter(pair => pair.partial).length, notes: names.flatMap((name, i) => notes[i] ? [`${name}: ${notes[i]}`] : []) };
}

// ==================== PAIRING ====================
test('forward and reverse files pair by sample name whatever their order', () => {
  const { pairs, notes } = planned([
    'S10_1492R.ab1', 'S2_27F.ab1', 'clone A_rev.AB1', 'S10_27F.ab1', 'S2_1492R.ab1', 'Clone-A_fwd.ab1',
    'M13F_x7.ab1', 'M13R_x7.ab1', 'Sample12F.ab1', 'Sample12R.ab1', 'Sample_1_F.ab1', 'Sample_1_R.ab1', 'Sample_2_F.ab1', 'Sample_2_R.ab1',
  ]);
  assert.deepEqual(pairs.sort(), [
    'Clone-A: Clone-A_fwd.ab1 + clone A_rev.AB1', 'S10: S10_27F.ab1 + S10_1492R.ab1', 'S2: S2_27F.ab1 + S2_1492R.ab1',
    'Sample12: Sample12F.ab1 + Sample12R.ab1', 'Sample_1: Sample_1_F.ab1 + Sample_1_R.ab1', 'Sample_2: Sample_2_F.ab1 + Sample_2_R.ab1',
    'x7: M13F_x7.ab1 + M13R_x7.ab1',
  ]);
  assert.deepEqual(notes, []);
});

test('a number before F or R names the sample unless the positions fit a primer pair', () => {
  const colonies = ['Colony_1F.ab1', 'Colony_1R.ab1', 'Colony_2F.ab1', 'Colony_2R.ab1'];
  assert.deepEqual(planned(colonies), {
    pairs: ['Colony_1: Colony_1F.ab1 + Colony_1R.ab1', 'Colony_2: Colony_2F.ab1 + Colony_2R.ab1'], partial: 0, notes: [],
  });
  assert.deepEqual(planned(['1F.ab1', '1R.ab1', '2F.ab1', '2R.ab1']).pairs, ['1: 1F.ab1 + 1R.ab1', '2: 2F.ab1 + 2R.ab1']);
  // Two colonies that lack a mate stay apart.
  assert.deepEqual(planned(['Colony_1F.ab1', 'Colony_2R.ab1']), {
    pairs: [], partial: 0, notes: ['Colony_1F.ab1: No matching reverse file.', 'Colony_2R.ab1: No matching forward file.'],
  });
  assert.deepEqual(planned([...colonies.slice(1), 'Colony_3R.ab1']).pairs, ['Colony_2: Colony_2F.ab1 + Colony_2R.ab1']);
  const primers = ['S1_27F.ab1', 'S1_1492R.ab1', 'S2_27F.ab1', 'S2_1492R.ab1'];
  assert.deepEqual([planned(primers).pairs.length, planned(primers).partial], [2, 0]);
  // One sample alone cannot show that 27F and 1492R are primers, and neither can numbers this close.
  assert.deepEqual(planned(primers.slice(0, 2)), { pairs: ['S1: S1_27F.ab1 + S1_1492R.ab1'], partial: 1, notes: [] });
  assert.deepEqual([planned(['A_1F.ab1', 'A_2R.ab1', 'B_1F.ab1', 'B_2R.ab1']).partial], [2]);
  assert.deepEqual(planned([...primers, 'S1_515F.ab1']).notes, [
    'S1_27F.ab1: More than one file has this sample name.', 'S1_1492R.ab1: More than one file has this sample name.',
    'S1_515F.ab1: More than one file has this sample name.',
  ]);
});

test('variant names such as K12R do not decide the read direction', () => {
  assert.deepEqual(planned(['K12R_F.ab1', 'K12R_R.ab1', 'D10F_27F.ab1', 'D10F_1492R.ab1']).pairs,
    ['K12R: K12R_F.ab1 + K12R_R.ab1', 'D10F: D10F_27F.ab1 + D10F_1492R.ab1']);
  // Two mutants read once each share everything except the variant.
  assert.deepEqual(planned(['pET_K12F.ab1', 'pET_D10R.ab1', 'pET_E5A.ab1']).pairs, []);
});

test('numbered samples, missing mates and unclear names are never paired', () => {
  for (const names of [
    ['Sample_1.ab1', 'Sample_2.ab1', 'Sample_3.ab1'],
    ['Sample_1_F.ab1', 'Sample_2_R.ab1'],
    ['Plate_A1_F.ab1', 'Plate_B2_R.ab1', 'Plate_C3_F.ab1', 'Plate_C3_R.ab1'].slice(0, 3),
    ['27F.ab1', '1492R.ab1'],
    ['S1_F_R.ab1', 'S1_R.ab1'],
    ['a.ab1', 'b.ab1'],
    ['S1_27F.ab1', 'S2_1492R.ab1'],
    ['constructor.ab1', 'S1_toString.ab1'],
  ]) assert.deepEqual(planned(names).pairs, [], names.join());

  const { pairs, notes } = planned(['Plate_A1_F.ab1', 'Plate_B2_R.ab1', 'Plate_C3_F.ab1', 'Plate_C3_R.ab1']);
  assert.deepEqual(pairs, ['Plate_C3: Plate_C3_F.ab1 + Plate_C3_R.ab1'], 'paired files still count, so A1 and B2 stay apart');
  assert.deepEqual(notes, ['Plate_A1_F.ab1: No matching reverse file.', 'Plate_B2_R.ab1: No matching forward file.']);
});

test('every unpaired file says why', () => {
  assert.deepEqual(planned(['S1_F.ab1', 'S1-F.ab1', 'S1_R.ab1', 'S2_F.ab1', 'S3.ab1', 'S4_F_R.ab1', '27F.ab1', 'F.ab1']).notes, [
    'S1_F.ab1: More than one file has this sample name.', 'S1-F.ab1: More than one file has this sample name.',
    'S1_R.ab1: More than one file has this sample name.', 'S2_F.ab1: No matching reverse file.',
    'S3.ab1: No read direction in the file name.', 'S4_F_R.ab1: The file name suggests both directions.',
    '27F.ab1: No matching reverse file.', 'F.ab1: No sample name in the file name.',
  ]);
});

test('order numbers and plate wells are ignored only when the match stays unique', () => {
  const provider = ['1st_BASE_4012345_S1_27F.ab1', '1st_BASE_4012346_S1_1492R.ab1', '1st_BASE_4012347_S2_27F.ab1', '1st_BASE_4012348_S2_1492R.ab1'];
  assert.deepEqual(planned(provider).pairs, [
    '1st_BASE_S1: 1st_BASE_4012345_S1_27F.ab1 + 1st_BASE_4012346_S1_1492R.ab1',
    '1st_BASE_S2: 1st_BASE_4012347_S2_27F.ab1 + 1st_BASE_4012348_S2_1492R.ab1',
  ]);
  assert.ok(pairReads(provider.map(file)).pairs.every(pair => pair.partial));
  assert.deepEqual(planned(['S1-27F_A01.ab1', 'S1-1492R_B01.ab1']).pairs, ['S1: S1-27F_A01.ab1 + S1-1492R_B01.ab1']);
  // A third read of the same sample makes the match unclear. One name without a well has another layout.
  assert.deepEqual(planned(['S1-27F_A01.ab1', 'S1-1492R_B01.ab1', 'S1-27F_C01.ab1']).pairs, []);
  assert.deepEqual(planned(['S1-27F_A01.ab1', 'S1-1492R.ab1']).pairs, []);
  assert.deepEqual(planned(['12345_27F.ab1', '12346_1492R.ab1']).pairs, [], 'numbers alone are the sample names');
});

test('primer names and read numbers need the same pattern in at least two samples', () => {
  const its = ['S1_ITS1F.ab1', 'S1_ITS4R.ab1', 'S2_ITS1F.ab1', 'S2_ITS4R.ab1'];
  assert.deepEqual(planned(its).pairs, ['S1: S1_ITS1F.ab1 + S1_ITS4R.ab1', 'S2: S2_ITS1F.ab1 + S2_ITS4R.ab1']);
  assert.deepEqual(planned(its.slice(0, 2)).pairs, []);

  const numbered = ['ACHLO006-09_1_F.ab1', 'ACHLO006-09_2_R.ab1', 'ACHLO007-09_1_F.ab1', 'ACHLO007-09_2_R.ab1'];
  assert.deepEqual(planned(numbered).pairs, [
    'ACHLO006-09: ACHLO006-09_1_F.ab1 + ACHLO006-09_2_R.ab1', 'ACHLO007-09: ACHLO007-09_1_F.ab1 + ACHLO007-09_2_R.ab1',
  ]);
  assert.deepEqual(planned([...numbered, 'ACHLO008-09_1_R.ab1']).pairs, [], 'one contradiction means the numbers may be samples');
});

test('names and order of hand-made pairs follow the file names', () => {
  const named = (a, b) => pairName(file(a), file(b));
  assert.equal(named('S1-27F_A01.ab1', 'S1-1492R_B01.ab1'), 'S1_A01');
  assert.equal(named('S1_1492R.ab1', 'S1_27F.ab1'), 'S1');
  assert.equal(named('Colony_1F.ab1', 'Colony_3R.ab1'), 'Colony_1');
  assert.equal(named('contig 7.ab1', 'x_R.ab1'), 'contig 7');
  const names = (a, b) => orderReads(file(a), file(b)).map(item => item.name);
  assert.deepEqual(names('S1_1492R.ab1', 'S1_27F.ab1'), ['S1_27F.ab1', 'S1_1492R.ab1']);
  assert.deepEqual(names('x.ab1', 'S1_27F.ab1'), ['S1_27F.ab1', 'x.ab1']);
  assert.deepEqual(names('S1_R.ab1', 'x.ab1'), ['x.ab1', 'S1_R.ab1']);
  assert.deepEqual(names('b.ab1', 'a.ab1'), ['b.ab1', 'a.ab1']);
});

// ==================== SAMPLE LIST ====================
test('files added later are judged together with the whole list', () => {
  const add = (samples, ...names) => arrangeSamples(samples, names.map(file));
  const describe = samples => samples.map(({ name, reads, note }) => `${name} (${reads.length})${note && `: ${note}`}`);
  // One sample cannot show that 27F and 1492R are primers. Pairs already in the list can.
  let samples = add([], 'S1_27F.ab1', 'S1_1492R.ab1');
  assert.deepEqual(describe(samples), ['S1 (2): Paired by a partial name match. Check both files.']);
  samples = add(samples, 'S2_27F.ab1', 'S2_1492R.ab1');
  assert.equal(describe(samples)[1], 'S2 (2)');
  samples = add(samples, 'ITS_1_F.ab1', 'ITS_2_R.ab1');
  assert.deepEqual(describe(samples).slice(2), ['ITS_1_F (1): No matching reverse file.', 'ITS_2_R (1): No matching forward file.']);

  // Two listed files that had a rival join once it is gone, and leave one sample behind.
  samples = add([], 'S1_F.ab1', 'S1-F.ab1', 'S1_R.ab1');
  assert.equal(samples.length, 3);
  samples = add(samples.filter(({ name }) => name !== 'S1-F'), 'S2_F.ab1');
  assert.deepEqual(describe(samples), ['S1 (2)', 'S2_F (1): No matching reverse file.']);
});

test('files added later complete a sample and keep a name the user chose', () => {
  const forward = file('S2_F.ab1'), other = file('S10_F.ab1');
  let samples = arrangeSamples([], [other, forward]);
  assert.deepEqual(samples.map(sample => [sample.name, sample.note]), [
    ['S2_F', 'No matching reverse file.'], ['S10_F', 'No matching reverse file.'],
  ]);
  Object.assign(samples[0], { name: 'Liver', renamed: true, state: 'done', result: {} });
  const { id } = samples[0];
  const reverse = file('S2_R.ab1'), late = file('S10_R.ab1');
  samples = arrangeSamples(samples, [reverse, late]);
  assert.deepEqual(samples.map(sample => [sample.name, sample.reads.map(read => read.name), sample.note]), [
    ['Liver', ['S2_F.ab1', 'S2_R.ab1'], ''], ['S10', ['S10_F.ab1', 'S10_R.ab1'], ''],
  ]);
  assert.equal(samples[0].id, id);
  assert.equal(samples[0].state, 'waiting', 'a result for one read does not describe the pair');
  assert.equal(samples[0].result, null);
});

test('samples split by hand stay apart when more files arrive', () => {
  const [forward, reverse] = [file('S1_F.ab1'), file('S1_R.ab1')];
  const split = [createSample([forward], 'S1_F', true), createSample([reverse], 'S1_R', true)];
  const samples = arrangeSamples(split, [file('S2_R.ab1'), file('S2_F.ab1')]);
  assert.deepEqual(samples.map(sample => sample.reads.length), [1, 1, 2]);
  assert.deepEqual(samples.map(sample => sample.note), ['', '', '']);

  const manual = [createSample([file('S3_F.ab1'), file('S4_R.ab1')], 'mixed')];
  assert.equal(arrangeSamples(manual, [file('S3_R.ab1')])[1].note, 'The matching forward file is in another sample.');
});

test('export names are unique, readable and valid folder names', () => {
  const names = ['S1', 's1', 'S1-2', 'S1', ' a/b: c ', '試料 1', 'con', '..', 'x'.repeat(200), 'COM1.a'];
  const samples = names.map(name => createSample([file('a.ab1')], name));
  const result = [...exportNames(samples).values()];
  // S1-2 keeps its own name, so the repeats of S1 skip it.
  assert.deepEqual(result.slice(0, 8), ['S1', 's1-3', 'S1-2', 'S1-4', 'a_b_c', '試料_1', 'sample_con', 'sample']);
  assert.equal(result[8].length, 80);
  assert.equal(result[9], 'sample_COM1.a');
  assert.equal(new Set(result.map(name => name.toLowerCase())).size, names.length);
  assert.deepEqual([...repeatedNames(samples)].map(sample => sample.name), ['S1', 's1', 'S1']);
});

// ==================== QUEUE ====================
const failure = (message, extra = {}) => Object.assign(new Error(message), extra);
const queue = names => names.map(name => createSample([file(`${name}.ab1`)], name));

test('samples run one at a time and a rejected sample does not stop the others', async () => {
  const samples = queue(['a', 'b', 'c']);
  let active = 0, peak = 0;
  const seen = [];
  const outcome = await runSamples(samples, {
    signal: new AbortController().signal,
    onChange: (sample, index) => seen.push(`${index} ${sample.name} ${sample.state}`),
    send: async sample => {
      peak = Math.max(peak, ++active);
      await new Promise(resolve => setTimeout(resolve, 5));
      active--;
      if (sample.name === 'b') throw failure('Choose a read range.', { status: 400, requestId: 'id-b' });
      return { result: { of: sample.name }, inputs: 'key' };
    },
  });
  assert.equal(peak, 1);
  assert.deepEqual(outcome, { outcome: 'finished' });
  assert.deepEqual(samples.map(({ state, message, requestId, result }) => [state, message, requestId, result?.of]), [
    ['done', '', '', 'a'], ['failed', 'Choose a read range.', 'id-b', undefined], ['done', '', '', 'c'],
  ]);
  assert.deepEqual(seen, ['0 a analyzing', '0 a done', '1 b analyzing', '1 b failed', '2 c analyzing', '2 c done']);
});

test('an unreachable server or timeout pauses the batch with later samples untouched', async () => {
  for (const error of [new TypeError('Failed to fetch'), new DOMException('timeout', 'AbortError'), failure('Server returned 502.', { status: 502 })]) {
    const samples = queue(['a', 'b', 'c']);
    const outcome = await runSamples(samples, {
      signal: new AbortController().signal,
      errorMessage: () => 'No connection.',
      send: async sample => { if (sample.name === 'b') throw error; return { result: {}, inputs: 'key' }; },
    });
    assert.deepEqual(outcome, { outcome: 'paused', message: 'No connection.' });
    assert.deepEqual(samples.map(sample => [sample.state, sample.unanswered]), [['done', false], ['waiting', true], ['waiting', false]]);
    await runSamples([samples[1]], { signal: new AbortController().signal, send: async () => ({ result: {}, inputs: 'key' }) });
    assert.equal(samples[1].unanswered, false);
  }
  assert.equal(isServerUnavailable(failure('Analysis failed on the server.', { status: 500 })), false);
});

test('stopping keeps finished samples and an older result of the interrupted sample', async () => {
  const samples = queue(['a', 'b', 'c']);
  Object.assign(samples[1], { state: 'done', result: { old: true }, inputs: 'old key' });
  const controller = new AbortController();
  const outcome = await runSamples(samples, {
    signal: controller.signal,
    send: async sample => {
      if (sample.name === 'b') { controller.abort(); throw new DOMException('stopped', 'AbortError'); }
      return { result: { new: true }, inputs: 'new key' };
    },
  });
  assert.deepEqual(outcome, { outcome: 'stopped' });
  assert.deepEqual(samples.map(({ state, inputs }) => [state, inputs]), [['done', 'new key'], ['done', 'old key'], ['waiting', null]]);
  assert.deepEqual(samples[1].result, { old: true });
});

// ==================== RESULTS AND EXPORT ====================
const conflicts = position => `
forward          1 ACGTACGT 8
                   ||||||||
reverse_rc       1 ACGTACGT 8

# ==== Conflicts:
# Note: R.ab1_pos counts from the last base of the original reverse .ab1 read.
#
# F.ab1_pos    R.ab1_pos    Position  F_read F_phred  R_read R_phred  Using
# 3            3            ${position}         G      42       A      40       'G'
#
#=======================================
`;
const fasta = (header, seq, rest = '') => `>${header}\n${seq}\n${rest}`;

function analyzed(name, { single = false, overlapPassed = true, strict, full, primerTrim, mixed, warnings = [], message } = {}) {
  const reads = [file(`${name}_F.ab1`), ...(single ? [] : [file(`${name}_R.ab1`)])];
  const sample = createSample(reads, name);
  if (message) return Object.assign(sample, { state: 'failed', message });
  const outputs = single
    ? { read_forward: fasta('Forward_Read', full, '\n# report\n'), read_forward_iupac: fasta('Forward_Read_IUPAC', mixed || full) }
    : {
      consensus_strict: fasta('Consensus_Strict', strict || '', conflicts(3)), consensus_full: fasta('Consensus', full, conflicts(3)),
      read_forward: fasta('Forward_Read', 'ACGT', '\n# F report\n'), read_forward_iupac: fasta('Forward_Read_IUPAC', 'ACGT'),
      read_reverse: fasta('Reverse_Read', 'TTTT', '\n# R report\n'), read_reverse_iupac: fasta('Reverse_Read_IUPAC', 'TTYT'),
      ...(primerTrim && { primer_trim: fasta('Consensus_primer_trimmed', primerTrim, '\n# Primer Trim Report:\n') }),
    };
  const directions = single ? ['forward'] : ['forward', 'reverse'];
  return Object.assign(sample, {
    state: 'done', inputs: 'key',
    result: {
      request: {
        files: { forward: reads[0], ...(!single && { reverse: reads[1] }) },
        filenames: { forward: reads[0].name, reverse: reads[1]?.name },
        primers: { forward: null, reverse: null }, settings: { mottCutoff: 0.1 },
      },
      outputs, warnings, overlapPassed: single ? undefined : overlapPassed, alignment: null,
      analysis: {
        request_id: `id-${name}`, created_at: '2026-12-23T00:00:00Z', software: { revision: 'abc' }, outputs: {}, primer_outcomes: {},
        inputs: Object.fromEntries(directions.map((direction, i) => [direction, { filename: reads[i].name, sha256: `hash-${reads[i].name}` }])),
      },
    },
  });
}
const byPath = files => new Map(files.map(({ path, data }) => [path, data]));

test('result facts describe the exported sequence, including manual edits', () => {
  const pair = analyzed('S1', { strict: 'ACNTACGT', full: 'ACNTACGTNN', primerTrim: 'CNTA', warnings: ['Check.'] });
  assert.equal(sampleStatus(pair), 'assembled');
  assert.deepEqual(sampleFacts(pair), {
    status: 'assembled', warnings: ['Check.'], edits: 0, mixedSignals: [], strict: { bases: 8, uncalled: 1 }, full: { bases: 10, uncalled: 3 },
    primerTrimmed: { bases: 4, uncalled: 1 }, conflicts: 1, mixed: null,
  });
  // Newer servers send the alignment with its conflicts, and compare the mixed bases of both reads.
  const { outputs } = pair.result, span = (start, end) => ({ span: [start, end], notes: [] });
  const alignment = readAssemblyAlignment({ alignment: {
    schema_version: 1, forward: 'ACGTACGTNN', reverse: 'ACATCCGTNN', overlap_span: [0, 10], conflicts: [{ column: 2 }, { column: 4 }, { column: 9 }],
    outputs: { consensus_strict: span(0, 8), consensus_full: span(0, 10), primer_trim: span(1, 5) },
  } }, outputs);
  const { conflicts, mixed } = sampleFacts({ ...pair, result: { ...pair.result, alignment, reads: {} } });
  assert.deepEqual([conflicts, mixed], [2, 0]);
  pair.edits.set('strict', new Map([[3, 'G']]));
  assert.deepEqual(sampleFacts(pair).strict, { bases: 8, uncalled: 0 });
  assert.equal(sampleFacts(pair).edits, 1);

  assert.deepEqual(sampleFacts(analyzed('S2', { single: true, full: 'ACGTN' })).read, { bases: 5, uncalled: 1 });
  const rejected = sampleFacts(analyzed('S3', { overlapPassed: false, full: 'ACGTACGT' }));
  assert.deepEqual([rejected.status, rejected.candidate, rejected.full], ['overlap not validated', { bases: 8, uncalled: 0 }, undefined]);
  assert.equal(sampleStatus(analyzed('S4', { message: 'No.' })), 'failed');
  assert.equal(sampleStatus(createSample([file('x.ab1')], 'x')), 'not analyzed');
  // Older API answers have no overlap flag. An empty high-confidence consensus still counts as rejected.
  assert.equal(sampleStatus(analyzed('S5', { overlapPassed: null, full: 'ACGT' })), 'overlap not validated');
});

test('spreadsheet cells cannot start a formula or shift columns', () => {
  const tsvCell = value => tsvTable([[value]]).replace(/\n$/, '');
  assert.equal(tsvCell('=HYPERLINK("x")'), '\'=HYPERLINK("x")');
  assert.deepEqual(['-', '+', '-1', '+A1', '='].map(tsvCell), ['-', '+', "'-1", "'+A1", "'="]);
  for (const text of ['+1', '-F.ab1', '@cmd', '\t=1', '"=1+1"', '"S1']) assert.match(tsvCell(text), /^'/);
  assert.equal(tsvCell('a\tb\r\nc'), 'a b c');
  assert.deepEqual([tsvCell(undefined), tsvCell(null), tsvCell(0)], ['', '', '0']);
});

test('the export keeps unvalidated assemblies, failures and single reads apart', () => {
  const samples = [
    analyzed('Good', { strict: 'GGGGACGT', full: 'GGGGACGTAA', primerTrim: 'GGACGT' }),
    analyzed('Rejected', { overlapPassed: false, full: 'CCCCACGTCC', primerTrim: 'CCACGT', warnings: ['WARNING: Overlap validation failed.\nCheck files.'] }),
    analyzed('Alone', { single: true, full: 'TTTTACGN', mixed: 'TTTTRCGN' }),
    analyzed('=Broken', { message: 'The forward chromatogram could not be read.' }),
    createSample([file('Later_F.ab1')], 'Later'),
  ];
  samples[0].edits.set('strict', new Map([[1, 'A']]));
  const created = new Date('2026-12-23T01:02:03Z');
  const files = batchFiles(samples, { created, settings: { mottCutoff: 0.1 }, primers: { forward: null, reverse: null } });
  const contents = byPath(files);
  assert.deepEqual([...contents.keys()], [
    'summary.tsv', 'high-confidence-consensus.fasta', 'full-merge.fasta', 'primer-trimmed-consensus.fasta', 'single-reads.fasta',
    'overlap-not-validated-full-merge.fasta', 'overlap-not-validated-primer-trimmed-consensus.fasta', 'manifest.json',
    'samples/Good/SangerAnalyst-Good_F-high-confidence-consensus-edited.fasta', 'samples/Good/SangerAnalyst-Good_F-high-confidence-consensus-edited.txt',
    'samples/Good/SangerAnalyst-Good_F-full-merge.fasta', 'samples/Good/SangerAnalyst-Good_F-full-merge.txt',
    'samples/Good/SangerAnalyst-Good_F-primer-trimmed-consensus.fasta', 'samples/Good/SangerAnalyst-Good_F-primer-trimmed-consensus.txt',
    'samples/Good/SangerAnalyst-Good_F-forward-primary.fasta', 'samples/Good/SangerAnalyst-Good_F-forward-primary.txt',
    'samples/Good/SangerAnalyst-Good_R-reverse-primary.fasta', 'samples/Good/SangerAnalyst-Good_R-reverse-primary.txt',
    'samples/Good/SangerAnalyst-Good_R-reverse-iupac.fasta',
    'overlap-not-validated/Rejected/SangerAnalyst-Rejected_F-high-confidence-consensus.txt',
    'overlap-not-validated/Rejected/SangerAnalyst-Rejected_F-full-merge.fasta', 'overlap-not-validated/Rejected/SangerAnalyst-Rejected_F-full-merge.txt',
    'overlap-not-validated/Rejected/SangerAnalyst-Rejected_F-primer-trimmed-consensus.fasta', 'overlap-not-validated/Rejected/SangerAnalyst-Rejected_F-primer-trimmed-consensus.txt',
    'overlap-not-validated/Rejected/SangerAnalyst-Rejected_F-forward-primary.fasta', 'overlap-not-validated/Rejected/SangerAnalyst-Rejected_F-forward-primary.txt',
    'overlap-not-validated/Rejected/SangerAnalyst-Rejected_R-reverse-primary.fasta', 'overlap-not-validated/Rejected/SangerAnalyst-Rejected_R-reverse-primary.txt',
    'overlap-not-validated/Rejected/SangerAnalyst-Rejected_R-reverse-iupac.fasta',
    'samples/Alone/SangerAnalyst-Alone_F-single-read-primary.fasta', 'samples/Alone/SangerAnalyst-Alone_F-single-read-primary.txt',
    'samples/Alone/SangerAnalyst-Alone_F-single-read-iupac.fasta',
  ]);
  assert.equal(contents.get('high-confidence-consensus.fasta'), '>Good high-confidence-consensus edited\nAGGGACGT\n');
  assert.equal(contents.get('full-merge.fasta'), '>Good full-merge\nGGGGACGTAA\n');
  assert.equal(contents.get('primer-trimmed-consensus.fasta'), '>Good primer-trimmed-consensus\nGGACGT\n');
  assert.equal(contents.get('single-reads.fasta'), '>Alone single-read\nTTTTACGN\n');
  // Tools identify a record by its first word, so each file has one record per sample.
  assert.equal(contents.get('overlap-not-validated-full-merge.fasta'), '>Rejected full-merge overlap-not-validated\nCCCCACGTCC\n');
  assert.equal(contents.get('overlap-not-validated-primer-trimmed-consensus.fasta'), '>Rejected primer-trimmed-consensus overlap-not-validated\nCCACGT\n');
  assert.equal(contents.get('samples/Good/SangerAnalyst-Good_F-high-confidence-consensus-edited.fasta'), '>Consensus_Strict_edited\nAGGGACGT\n');
  assert.match(contents.get('samples/Good/SangerAnalyst-Good_F-high-confidence-consensus-edited.txt'), /# Manual FASTA edits.*\n# 1\tG\tA\n$/);

  const [header, ...rows] = contents.get('summary.tsv').split('\n').slice(0, -1).map(line => line.split('\t'));
  assert.ok(rows.every(row => row.length === header.length));
  const cell = (row, name) => rows[row][header.indexOf(name)];
  assert.deepEqual(rows.map(row => row.slice(0, 3)), [
    ['Good', 'Good', 'assembled'], ['Rejected', 'Rejected', 'overlap not validated'], ['Alone', 'Alone', 'single read'],
    ["'=Broken", 'Broken', 'failed'], ['Later', 'Later', 'not analyzed'],
  ]);
  assert.deepEqual([cell(0, 'high_confidence_bases'), cell(0, 'conflicts'), cell(0, 'manual_edits'), cell(0, 'request_id')], ['8', '1', '1', 'id-Good']);
  assert.deepEqual([cell(1, 'full_merge_bases'), cell(1, 'unvalidated_merge_bases'), cell(1, 'folder')], ['', '10', 'overlap-not-validated/Rejected/']);
  assert.equal(cell(1, 'warnings'), 'WARNING: Overlap validation failed. Check files.');
  assert.deepEqual([cell(2, 'single_read_bases'), cell(2, 'single_read_n'), cell(2, 'reverse_file')], ['8', '1', '']);
  assert.equal(cell(3, 'message'), 'The forward chromatogram could not be read.');

  const manifest = JSON.parse(contents.get('manifest.json'));
  assert.equal(manifest.created_at, '2026-12-23T01:02:03.000Z');
  assert.deepEqual(manifest.missing, [{ sample: '=Broken', status: 'failed' }, { sample: 'Later', status: 'not analyzed' }]);
  assert.deepEqual(manifest.samples[0].inputs, {
    forward: { filename: 'Good_F.ab1', sha256: 'hash-Good_F.ab1' }, reverse: { filename: 'Good_R.ab1', sha256: 'hash-Good_R.ab1' },
  });
  assert.deepEqual(manifest.samples[0].manual_edits, { 'high-confidence-consensus': [{ position: 1, automatic_base: 'G', exported_base: 'A' }] });
  assert.deepEqual([manifest.samples[0].request_id, manifest.samples[0].software.revision], ['id-Good', 'abc']);
  assert.deepEqual(Object.keys(manifest.samples[2].inputs), ['single']);
  assert.doesNotThrow(() => createZip(files));
});

test('a deleted base is missing from every sequence, and the report lists it at its old position', () => {
  const sample = analyzed('S1', { strict: 'GGGGACGT', full: 'GGGGACGTAA' });
  sample.edits.set('strict', new Map([[8, '-'], [5, '-'], [6, 'T']]));
  const contents = byPath(batchFiles([sample])), folder = 'samples/S1/SangerAnalyst-S1_F-high-confidence-consensus-edited';
  assert.equal(contents.get('high-confidence-consensus.fasta'), '>S1 high-confidence-consensus edited\nGGGGTG\n');
  assert.equal(contents.get(`${folder}.fasta`), '>Consensus_Strict_edited\nGGGGTG\n');
  assert.equal(contents.get('full-merge.fasta'), '>S1 full-merge\nGGGGACGTAA\n');
  assert.match(contents.get(`${folder}.txt`), /# Manual FASTA edits.*\n# 5\tA\tdeleted\n# 6\tC\tT\n# 8\tT\tdeleted\n$/);
  assert.deepEqual(JSON.parse(contents.get('manifest.json')).samples[0].manual_edits, { 'high-confidence-consensus': [
    { position: 5, automatic_base: 'A', exported_base: null }, { position: 6, automatic_base: 'C', exported_base: 'T' },
    { position: 8, automatic_base: 'T', exported_base: null }] });
  const { strict, edits } = sampleFacts(sample);
  assert.deepEqual([strict, edits], [{ bases: 6, uncalled: 0 }, 3]);
});

test('the summary compares every finished sample with one reference and reports read quality', () => {
  const insert = 'GATTACAGGCTTAACGTCCATGCAAGTTCAGGTACCTTGACCGTA', changed = insert.replace('CATGC', 'CACGC');
  const samples = [
    analyzed('Same', { strict: insert, full: insert }),
    // The change lies outside the validated overlap.
    analyzed('Changed', { strict: changed.slice(25), full: changed }),
    analyzed('Other', { single: true, full: 'TTGCGCAATCGGATCCTAGGCATTAGCGGCTATCCAAGTGGCA' }),
    analyzed('Rejected', { overlapPassed: false, full: insert }),
    analyzed('Broken', { message: 'No.' }),
    analyzed('Half', { single: true, full: insert + 'TTGCGCAATCGGATCCTAGGCATTAGCGG' }),
  ];
  samples[1].edits.set('full', new Map([[1, 'C']]));
  const [{ result }] = samples;
  result.outputs.consensus_strict_iupac = fasta('Consensus_Strict_IUPAC', insert.replace('CATGC', 'CAYGC'));
  const mixed = (first_base, last_base, indel_size = null) => ({ first_base, last_base, double_peaks: 0.7, indel_size });
  result.reads = { forward: { kept: 700, mean_phred: 48.2, mixed_signal: mixed(203, 445, 14) }, reverse: { kept: 650, mean_phred: 40, mixed_signal: mixed(80, 300) } };
  samples[2].result.reads = { forward: { kept: 43, mean_phred: 50, mixed_signal: mixed(1, 41) } };
  result.overlapCheck = { status: 'passed', informative: 300, matches: 299, p_value: 0 };
  const reference = { ...parseReference(`>Insert 1\nACCTGA${insert}GGATCC`), hash: 'abc' };
  // Manual edits count, as in the exported FASTA. Bases that match nothing are counted on their own.
  assert.deepEqual(samples.map(sample => compareSample(sample, reference)?.comparison?.differences.length), [0, 2, undefined, undefined, undefined, 0]);
  assert.deepEqual(samples.map(sample => compareSample(sample, reference)?.unaligned), [0, 0, null, undefined, undefined, 29]);

  const contents = byPath(batchFiles(samples, { reference }));
  const [header, ...rows] = contents.get('summary.tsv').split('\n').slice(0, -1).map(line => line.split('\t'));
  const column = name => rows.map(row => row[header.indexOf(name)]);
  assert.deepEqual(column('reference_aligned_bases'), ['45', '45', '', '', '', '45']);
  assert.deepEqual(column('reference_identity_percent'), ['100', '95.6', '', '', '', '100']);
  assert.deepEqual(column('reference_variants'), ['0', '2', 'no match', 'skipped', '', '0']);
  assert.deepEqual(column('reference_unaligned_bases'), ['0', '0', '', '', '', '29']);
  assert.deepEqual(column('mixed_bases_in_both_reads').slice(0, 3), ['1', '', '']); // The second result comes from an older server.
  assert.deepEqual(column('mixed_signal_bases'), ['forward 203 to 445 (14-base indel); reverse 80 to 300', '', '1 to 41', '', '', '']);
  assert.deepEqual(['forward_or_single_kept_bases', 'forward_or_single_mean_phred', 'reverse_kept_bases', 'reverse_mean_phred',
    'overlap_compared_bases', 'overlap_identity_percent'].map(name => column(name)[0]), ['700', '48.2', '650', '40', '300', '99.7']);
  assert.deepEqual(contents.get('reference-variants.tsv').split('\n').slice(1), [
    'Changed full-merge edited\tSNV\t7\t7\tG\tC\t\t\t\t\t\t1\t1\t+\tInsert 1',
    'Changed full-merge edited\tSNV\t27\t27\tT\tC\t\t\t\t\t\t21\t21\t+\tInsert 1', '',
  ]);
  assert.deepEqual(JSON.parse(contents.get('manifest.json')).reference, { name: 'Insert 1', bases: 57, circular: false, sha256: 'abc' });
  assert.equal(byPath(batchFiles(samples)).has('reference-variants.tsv'), false);
});

test('a primer trim that changes nothing is reported without a second copy of the sequence', () => {
  const sample = analyzed('S1', { strict: 'ACGT', full: 'ACGTACGT', primerTrim: 'ACGTACGT' });
  const paths = batchFiles([sample]).map(({ path }) => path);
  assert.equal(paths.includes('primer-trimmed-consensus.fasta'), false);
  assert.deepEqual(paths.filter(path => /primer-trimmed/.test(path)), ['samples/S1/SangerAnalyst-S1_F-primer-trimmed-consensus.txt']);
  assert.equal(sampleFacts(sample).primerTrimmed, null);

  // The same holds for the mixed bases that both reads show.
  const mixedFiles = primerTrim => {
    const mixed = analyzed('S1', { strict: 'ACGT', full: 'ACGTACGT', primerTrim });
    Object.assign(mixed.result.outputs, {
      consensus_full_iupac: fasta('Consensus_IUPAC', 'ACGTRCGT'), primer_trim_iupac: fasta('Consensus_primer_trimmed_IUPAC', primerTrim.replace('TA', 'TR')),
    });
    return batchFiles([mixed]).map(({ path }) => path).filter(path => /(merge|consensus)-iupac/.test(path));
  };
  assert.deepEqual(mixedFiles('ACGTACGT'), ['samples/S1/SangerAnalyst-S1_F-full-merge-iupac.fasta']);
  assert.deepEqual(mixedFiles('GTACGT'), ['full-merge', 'primer-trimmed-consensus'].map(name => `samples/S1/SangerAnalyst-S1_F-${name}-iupac.fasta`));
});

test('every exported sequence of a full plate belongs to its own sample', () => {
  const code = index => [...index.toString(4).padStart(4, '0')].map(digit => 'ACGT'[digit]).join('');
  const samples = Array.from({ length: 96 }, (_, i) => analyzed(i % 2 ? `P${i}` : 'Same name', {
    strict: `${code(i)}GATTACA`, full: `${code(i)}GATTACAGG`, primerTrim: `${code(i)}GATT`,
  }));
  const names = exportNames(samples);
  const contents = byPath(batchFiles(samples));
  for (const [path, count] of [['high-confidence-consensus.fasta', 7], ['full-merge.fasta', 9], ['primer-trimmed-consensus.fasta', 4]]) {
    const records = contents.get(path).trimEnd().split('>').slice(1).map(record => record.trimEnd().split('\n'));
    assert.equal(records.length, 96);
    for (const [i, [header, sequence]] of records.entries()) {
      assert.equal(header.split(' ')[0], names.get(samples[i]));
      assert.equal(sequence, code(i) + 'GATTACAGG'.slice(0, count));
    }
  }
  for (const [i, sample] of samples.entries()) {
    const own = [...contents].filter(([path]) => path.startsWith(`samples/${names.get(sample)}/`));
    assert.equal(own.length, 11);
    assert.ok(own.filter(([path]) => /consensus|full-merge/.test(path)).every(([, data]) => data.includes(`\n${code(i)}GATT`)));
  }
  assert.doesNotThrow(() => createZip([...contents].map(([path, data]) => ({ path, data }))));
});

test('clearing a result also removes its edits', () => {
  const sample = analyzed('S1', { strict: 'ACGT', full: 'ACGT' });
  sample.edits.set('strict', new Map([[1, 'T']]));
  clearResult(sample);
  assert.deepEqual([sample.state, sample.result, sample.inputs, sample.edits.size], ['waiting', null, null, 0]);
});

test('dropped folders contribute their chromatograms, in parts and with subfolders', async () => {
  const fileEntry = name => ({ name, isDirectory: false, file: resolve => resolve({ name }) });
  const folder = (name, ...parts) => ({
    name, isDirectory: true,
    createReader: () => { const left = [...parts, []]; return { readEntries: resolve => resolve(left.shift()) }; },
  });
  const files = await filesFromEntries([
    folder('order', [fileEntry('a_F.ab1'), fileEntry('a_F.seq'), fileEntry('._a_F.ab1')], [fileEntry('a_R.AB1'), folder('sub', [fileEntry('b_F.ab1')])]),
    fileEntry('notes.pdf'),
  ]);
  assert.deepEqual(files.map(item => item.name), ['notes.pdf', 'a_F.ab1', 'a_R.AB1', 'b_F.ab1']);
  assert.equal((await filesFromEntries(Array.from({ length: 20 }, (_, i) => fileEntry(`${i}.ab1`)), 5)).length, 5);
});
