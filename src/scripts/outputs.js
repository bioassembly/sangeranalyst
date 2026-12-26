// Output names and exported text, shared by the result view and batch export.
// Kept DOM-free so Node's built-in test runner can verify them.
import { extractCleanFasta, wrapFastaSeq } from './sequtils.js';
import { sampleSlug } from './runstate.js';

export const RESULT_LABELS = {
  strict: 'high-confidence-consensus', full: 'full-merge', primerTrim: 'primer-trimmed-consensus',
  readF: 'forward-primary', readFMixed: 'forward-iupac', readR: 'reverse-primary', readRMixed: 'reverse-iupac',
  readTrim: 'primer-trimmed-read-primary', readTrimMixed: 'primer-trimmed-read-iupac',
  strictMixed: 'high-confidence-consensus-iupac', fullMixed: 'full-merge-iupac', primerTrimMixed: 'primer-trimmed-consensus-iupac',
};
export const OUTPUT_KEYS = {
  strict: 'consensus_strict', full: 'consensus_full', primerTrim: 'primer_trim',
  readF: 'read_forward', readFMixed: 'read_forward_iupac', readR: 'read_reverse', readRMixed: 'read_reverse_iupac',
  readTrim: 'read_primer_trim', readTrimMixed: 'read_primer_trim_iupac',
  strictMixed: 'consensus_strict_iupac', fullMixed: 'consensus_full_iupac', primerTrimMixed: 'primer_trim_iupac',
};
export const READ_DIRECTIONS = { readF: 'forward', readR: 'reverse', readTrim: 'forward' };

// Manual edits map a position of the automatic FASTA to another base, or to this mark.
export const DELETED = '-';
export const deletedPositions = edits => [...edits ?? []].filter(([, base]) => base === DELETED)
  .map(([position]) => position).sort((a, b) => a - b);

/** Position in the automatic FASTA of a base in the edited one, which does not count deleted bases. */
export const automaticPosition = (position, edits) =>
  deletedPositions(edits).reduce((at, deleted) => deleted <= at ? at + 1 : at, position);

export function outputFasta(result, id, edits) {
  const { fasta, header, seq } = extractCleanFasta(result.outputs[OUTPUT_KEYS[id]]);
  if (edits?.size && seq) {
    const bases = [...seq];
    for (const [position, base] of edits) bases[position - 1] = base === DELETED ? '' : base;
    return `>${header}_edited\n${wrapFastaSeq(bases.join(''))}\n`;
  }
  if (result.request.files.reverse) return fasta;
  const singleHeader = { readF: 'Single_Read', readFMixed: 'Single_Read_IUPAC' }[id];
  return singleHeader ? fasta.replace(/^>[^\n]+/, `>${singleHeader}`) : fasta;
}

export function outputReport(result, id, edits) {
  const report = result.outputs[OUTPUT_KEYS[id]];
  if (!edits?.size) return report;
  const { seq } = extractCleanFasta(report);
  const changes = [...edits].sort(([left], [right]) => left - right).map(([position, base]) =>
    `# ${position}\t${seq[position - 1]}\t${base === DELETED ? 'deleted' : base}`);
  return `${report.trimEnd()}\n\n# Manual FASTA edits (position, automatic base, exported base)\n${changes.join('\n')}\n`;
}

// File name without its extension.
export function outputName(result, id, edits) {
  const direction = READ_DIRECTIONS[id.replace(/Mixed$/, '')] || 'forward';
  const { files, filenames } = result.request;
  const slug = sampleSlug(filenames[direction] || filenames.reverse || filenames.forward || 'sample');
  const label = files.reverse ? RESULT_LABELS[id] : RESULT_LABELS[id].replace(/^forward-/, 'single-read-');
  return `SangerAnalyst-${slug}-${label}${edits?.size ? '-edited' : ''}`;
}

// Tabs and line breaks would shift columns, and so would a leading quote, which opens a
// quoted cell. Spreadsheets run a leading = + - or @ as a formula. A lone + or - is only text.
function tsvCell(value) {
  const text = String(value ?? '').replace(/\s+/g, ' ').trim();
  return /^([=@"]|[+-].)/.test(text) ? `'${text}` : text;
}

export function tsvTable(rows) {
  return `${rows.map(row => row.map(tsvCell).join('\t')).join('\n')}\n`;
}
