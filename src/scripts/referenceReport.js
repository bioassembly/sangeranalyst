// Text, table, and file output for a reference alignment. Kept DOM-free, like results.js.
import { columnType } from './reference.js';
import { differenceEvidence } from './evidence.js';
import { tsvTable } from './outputs.js';
import { baseCodes } from './sequtils.js';

// Names for one row, and for a count of one or more.
const TYPES = {
  substitution: ['SNV', 'SNV', 'SNVs'], mnv: ['MNV', 'MNV', 'MNVs'], insertion: ['Insertion', 'insertion', 'insertions'],
  deletion: ['Deletion', 'deletion', 'deletions'], indel: ['Indel', 'indel', 'indels'],
  mixed: ['Mixed base', 'mixed base', 'mixed bases'], uncalled: ['Uncalled', 'uncalled base', 'uncalled bases'],
};
const FULL_NAMES = { substitution: 'Single nucleotide variant', mnv: 'Multi-nucleotide variant' };
const VARIANTS = ['substitution', 'mnv', 'insertion', 'deletion', 'indel'];
const COLUMN_CLASSES = { substitution: 'aln-mismatch', insertion: 'aln-gap', deletion: 'aln-gap', mixed: 'amb', uncalled: 'uncalled' };
const MARKERS = { match: '|', substitution: '.', mixed: ':' };
const possibleBases = new Map(baseCodes);

export const formatNumber = value => value.toLocaleString('en-US');
const range = (start, end) => start === end ? formatNumber(start) : `${formatNumber(start)}–${formatNumber(end)}`;
const MAX_BASES = 12; // Longer sequences are cut. The alignment and the table file have all of them.

// Bases as they fit into a table, with their number if they are cut or if it is asked for.
function shorten(bases, { mark = shown => shown, size = false } = {}) {
  const cut = bases.length > MAX_BASES;
  return `${mark(cut ? `${bases.slice(0, MAX_BASES - 2)}…` : bases)}${cut || size ? ` (${formatNumber(bases.length)} bp)` : ''}`;
}

/** Mixed and uncalled bases are listed with the differences, but they are not variants. */
export const isVariant = difference => VARIANTS.includes(difference.type);

// The inserted or deleted bases, or the reference bases and what replaces them.
function describeBases({ type, reference, observed }, mark) {
  if (!reference || !observed) return shorten(reference || observed, { mark, size: true });
  const possible = type !== 'uncalled' && possibleBases.get(observed);
  return `${shorten(reference, { mark })} → ${shorten(observed, { mark })}${possible ? ` (${possible})` : ''}`;
}

/** One difference in words: its kind, its bases, and where it is in both sequences. */
export function describeDifference(difference) {
  const { type, reference, observed, referenceStart, referenceEnd, sequenceStart, sequenceEnd } = difference;
  return {
    kind: TYPES[type][0], bases: describeBases(difference),
    referencePlace: reference ? range(referenceStart, referenceEnd) : `after ${formatNumber(referenceStart)}`,
    sequencePlace: observed ? range(sequenceStart, sequenceEnd) : `after ${formatNumber(sequenceStart)}`,
  };
}

// [read, evidence] for each read, or nothing if the calls of the reads are unknown.
const evidenceOf = (difference, { calls, comparison }) => calls ? Object.entries(differenceEvidence(difference, calls, comparison)) : [];

/** What one read shows, such as "T, Q58", or "no base, Q40" where it skips the difference. */
export function describeEvidence(evidence) {
  if (!evidence) return 'not covered';
  const { bases, phred, partly } = evidence;
  return [bases ? shorten(bases) : partly ? '' : 'no base', phred === null ? '' : `Q${phred}`, partly ? 'partly covered' : ''].filter(Boolean).join(', ');
}

const READ_LABELS = { forward: 'Forward', reverse: 'Reverse' };

/**
 * What two reads say about a difference, in a few words. `doubtful` marks reads that contradict
 * the FASTA. The result is null for a single read, which has nothing to agree with.
 */
export function describeSupport(difference, item) {
  const reads = evidenceOf(difference, item);
  if (reads.length < 2) return null;
  const covering = reads.filter(([, evidence]) => evidence && !evidence.partly);
  const against = covering.filter(([, evidence]) => evidence.differs).length;
  if (against) return { text: against < covering.length ? 'Reads differ' : 'Not in the reads', doubtful: true };
  if (!covering.length) return { text: 'Partly covered' };
  const [[read, { bases }], other] = covering;
  if (!other) return { text: `${READ_LABELS[read]} only` };
  return { text: bases === other[1].bases ? 'Both agree' : 'Reads differ' };
}

/** Counts such as "2 SNVs, 1 deletion" for the given kinds, or an empty string. */
export function countDifferences(differences, types = VARIANTS) {
  return types.map(type => {
    // A run of Ns is one row in the table, but its bases are what count.
    const count = differences.reduce((sum, item) => sum + (item.type !== type ? 0 : type === 'uncalled' ? item.observed.length : 1), 0);
    const [, one, many] = TYPES[type];
    return count && `${formatNumber(count)} ${count === 1 ? one : many}`;
  }).filter(Boolean).join(', ');
}

/** The outcome in a few words, such as "99.8% identity, 2 variants, 1 mixed base". */
export function describeVerdict({ differences, identity }) {
  const variants = differences.filter(isVariant).length;
  return [`${identityPercent(identity)}% identity`, `${variants ? formatNumber(variants) : 'no'} variant${variants === 1 ? '' : 's'}`,
    countDifferences(differences, ['mixed'])].filter(Boolean).join(', ');
}

/** How much was aligned, such as "1,089 bases aligned, 8 N skipped". */
export function describeAligned({ differences, identity }) {
  const uncalled = differences.reduce((sum, { type, observed }) => sum + (type === 'uncalled' ? observed.length : 0), 0);
  return `${formatNumber(identity.compared)} base${identity.compared === 1 ? '' : 's'} aligned${uncalled ? `, ${formatNumber(uncalled)} N skipped` : ''}`;
}

/** Percentage of matches. It only reads 100 when every position matches. */
export const matchPercent = (matches, positions) => matches === positions ? '100' : Math.min(100 * matches / positions, 99.9).toFixed(1);
/** Every base of a gap counts against the identity, as in BLAST and in the read alignments of the page. */
export const identityPercent = ({ matches, compared, gaps }) => matchPercent(matches, compared + gaps);

/** Where the two sequences align, and whether the sequence reads the other strand. */
export function describeSpan({ referenceSpan, sequenceSpan, reversed }, reference) {
  const length = reference.sequence.length, [start, end] = referenceSpan;
  const place = end > length ? `${range(start + 1, length)} and ${range(1, end - length)}` : range(start + 1, end);
  return `FASTA bases ${range(sequenceSpan[0] + 1, sequenceSpan[1])} align with reference bases ${place} of ${formatNumber(length)}`
    + (reversed ? ' on the opposite strand. Changes are written in the direction of the reference.' : ' on the same strand.');
}

// Ends of the sequence that are not part of the match. `beyond` names the end of a linear
// reference that the sequence runs past. Without it, the bases differ from the reference.
function unalignedEnds({ referenceSpan, sequenceSpan, reversed }, reference, sequenceLength) {
  const ends = [[1, sequenceSpan[0], reversed ? 'end' : 'start'], [sequenceSpan[1] + 1, sequenceLength, reversed ? 'start' : 'end']];
  return ends.filter(([first, last]) => first <= last).map(([first, last, side]) => {
    const atEdge = side === 'start' ? referenceSpan[0] === 0 : referenceSpan[1] === reference.sequence.length;
    return { first, last, beyond: atEdge && !reference.circular ? side : '' };
  });
}

/** Number of bases that neither align nor run past an end of the reference. */
export function unalignedBases(comparison, reference, sequenceLength) {
  return unalignedEnds(comparison, reference, sequenceLength).reduce((sum, { first, last, beyond }) => sum + (beyond ? 0 : last - first + 1), 0);
}

/** Limits of an alignment that the reader should know about. The page leaves out ends beyond the reference. */
export function comparisonNotes(comparison, reference, sequenceLength, { overhangs = true } = {}) {
  const ends = unalignedEnds(comparison, reference, sequenceLength);
  const unaligned = ends.filter(({ beyond }) => !beyond).map(({ first, last }) => range(first, last));
  return [
    unaligned.length && `Not aligned to the reference: FASTA ${unaligned.join(' and ')}.`,
    ...ends.filter(({ beyond }) => overhangs && beyond).map(({ first, last, beyond }) => `Beyond the ${beyond} of the reference: FASTA ${range(first, last)}.`),
    comparison.repeated && 'Another part of the reference matches almost as well as this one.',
  ].filter(Boolean);
}

function alignmentBlocks({ rows, referenceSpan, sequenceSpan, reversed }, reference, width = 60) {
  const length = reference.sequence.length, step = reversed ? -1 : 1, blocks = [];
  let referenceAt = referenceSpan[0], sequenceAt = reversed ? sequenceSpan[1] : sequenceSpan[0] + 1;
  for (let start = 0; start < rows.reference.length; start += width) {
    const bases = [rows.reference.slice(start, start + width), rows.sequence.slice(start, start + width)];
    const types = [...bases[0]].map((wanted, i) => columnType(wanted, bases[1][i]));
    const [referenceCount, sequenceCount] = bases.map(row => row.replaceAll('-', '').length);
    // A row without bases in this block shows the position of its next base.
    const last = count => Math.max(0, count - 1);
    blocks.push({
      types, markers: types.map(type => MARKERS[type] ?? ' ').join(''),
      reference: [referenceAt % length + 1, bases[0], (referenceAt + last(referenceCount)) % length + 1],
      sequence: [sequenceAt, bases[1], sequenceAt + step * last(sequenceCount)],
    });
    referenceAt += referenceCount;
    sequenceAt += step * sequenceCount;
  }
  return blocks;
}

const alignmentLine = (label, [start, bases, end]) => `${label.padEnd(9)} ${String(start).padStart(7)} ${bases} ${end}`;
const MARKER_INDENT = ' '.repeat(18);

export function renderReferenceAlignmentHtml(comparison, reference) {
  // Join neighbouring columns of one kind, so long gaps stay cheap to draw.
  const paint = (text, types) => {
    let html = '';
    for (let start = 0; start < text.length;) {
      const className = COLUMN_CLASSES[types[start]];
      let end = start + 1;
      while (end < text.length && COLUMN_CLASSES[types[end]] === className) end++;
      const part = text.slice(start, end);
      html += className ? `<span class="${className}">${part}</span>` : part;
      start = end;
    }
    return html;
  };
  return alignmentBlocks(comparison, reference).map(({ types, markers, reference: top, sequence }) => [
    alignmentLine('reference', [top[0], paint(top[1], types), top[2]]),
    MARKER_INDENT + paint(markers, types),
    alignmentLine('sequence', [sequence[0], paint(sequence[1], types), sequence[2]]),
  ].join('\n')).join('\n\n');
}

/** Table rows with a button per difference. With two reads, each row says whether they agree. */
export function renderDifferenceRows(differences, item = {}) {
  return differences.map(difference => {
    const { kind, bases, referencePlace } = describeDifference(difference), support = describeSupport(difference, item);
    const reads = support ? `<td>${support.doubtful ? `<mark class="aln-mismatch">${support.text}</mark>` : support.text}</td>` : '';
    const fullName = FULL_NAMES[difference.type], name = fullName ? `<abbr title="${fullName}">${kind}</abbr>` : kind;
    const sequence = describeBases(difference, shown => `<code>${shown}</code>`).replaceAll(' bp', '&nbsp;bp');
    return `<tr><th scope="row">${name}</th><td>${sequence}</td><td>${referencePlace}</td>${reads}`
      + `<td><button type="button" class="result-btn" data-sequence-position="${difference.sequenceStart}" aria-label="View ${kind} ${bases}, reference ${referencePlace}, in the chromatograms">View<span> ↑</span></button></td></tr>`;
  }).join('');
}

/** Identity, variants, and alignment as plain text. */
export function referenceReportText({ comparison, reference, name, sequence, warning, calls }) {
  const { differences, identity } = comparison;
  const other = countDifferences(differences, ['mixed', 'uncalled']);
  return [
    'SangerAnalyst reference alignment', '',
    `Sequence: ${name} (${formatNumber(sequence.length)} bases)`,
    `Reference: ${reference.name} (${formatNumber(reference.sequence.length)} bases${reference.circular ? ', circular' : ''})`,
    `Reference SHA-256: ${reference.hash}`,
    describeSpan(comparison, reference),
    `Identity: ${identityPercent(identity)}% (${formatNumber(identity.matches)} of ${formatNumber(identity.compared + identity.gaps)} positions${identity.gaps ? ', gaps included' : ''})`,
    `Variants: ${countDifferences(differences) || 'none'}`,
    ...(other ? [`Not counted as variants: ${other}`] : []),
    ...(warning ? [`WARNING: ${warning}`] : []), ...comparisonNotes(comparison, reference, sequence.length), '',
    'Positions start at 1. Insertions and deletions in repeats are placed as far as possible towards the end of the reference (HGVS 3′ rule).', '',
    ...differences.map(difference => {
      const { kind, bases, referencePlace, sequencePlace } = describeDifference(difference);
      return [`${kind}: ${bases}, reference ${referencePlace}, FASTA ${sequencePlace}`,
        ...evidenceOf(difference, { calls, comparison }).map(([read, evidence], i, { length }) =>
          `${length > 1 ? `${read} ` : ''}read: ${describeEvidence(evidence)}`)].join('; ');
    }),
    ...(calls && differences.length ? ['', 'Q is the lowest Phred score of these bases in the read. Without a base, it belongs to the bases beside it.'] : []),
    ...(differences.length ? [''] : []),
    ...alignmentBlocks(comparison, reference).flatMap(block =>
      [alignmentLine('reference', block.reference), MARKER_INDENT + block.markers, alignmentLine('sequence', block.sequence), '']),
  ].join('\n');
}

// Bases that one read has, "-" where it has none, and empty if its calls are unknown.
function readCell(evidence) {
  if (!evidence) return evidence === null ? 'not covered' : '';
  const { bases, partly } = evidence;
  if (partly) return bases ? `${bases} (partly covered)` : 'partly covered';
  return bases || '-';
}

/**
 * Differences of one or more comparisons as one table. `ref` and `alt` have the direction of the
 * reference and hold "-" for no bases. `start` and `end` are reference positions, and an insertion
 * lies between them. A single read fills the forward columns.
 */
export function referenceDifferencesTsv(entries) {
  const header = ['sample', 'type', 'start', 'end', 'ref', 'alt', 'reads', 'fwd_base', 'fwd_phred', 'rev_base', 'rev_phred',
    'fasta_start', 'fasta_end', 'strand', 'reference'];
  const rows = entries.flatMap(({ name, reference, comparison, calls }) => comparison.differences.map(difference => {
    const { forward, reverse } = Object.fromEntries(evidenceOf(difference, { calls, comparison }));
    return [
      name, TYPES[difference.type][0], difference.referenceStart, difference.referenceEnd, difference.reference || '-', difference.observed || '-',
      describeSupport(difference, { calls, comparison })?.text, readCell(forward), forward?.phred, readCell(reverse), reverse?.phred,
      difference.sequenceStart, difference.sequenceEnd, comparison.reversed ? '-' : '+', reference.name,
    ];
  }));
  return tsvTable([header, ...rows]);
}
