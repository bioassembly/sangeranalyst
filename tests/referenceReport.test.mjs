import test from 'node:test';
import assert from 'node:assert/strict';

import { compareToReference, reverseComplement } from '../src/scripts/reference.js';
import {
  comparisonNotes, countDifferences, describeAligned, describeDifference, describeSpan, describeVerdict, identityPercent,
  referenceDifferencesTsv, referenceReportText, renderDifferenceRows, renderReferenceAlignmentHtml,
} from '../src/scripts/referenceReport.js';

const dna = (length, seed) => {
  let state = seed;
  return Array.from({ length }, () => { state = (state * 1103515245 + 12345) & 0x7fffffff; return 'ACGT'[(state >> 16) & 3]; }).join('');
};
const bases = dna(400, 3);
const reference = { name: 'Reference', sequence: bases, circular: false };

test('identity counts every base of a gap and reads 100 only when everything matches', () => {
  const identity = (matches, compared, gaps = 0) => identityPercent({ matches, compared, gaps });
  assert.deepEqual([identity(3000, 3000), identity(2999, 3000), identity(3000, 3000, 1)], ['100', '99.9', '99.9']);
  assert.deepEqual([identity(1091, 1092), identity(696, 696, 3), identity(1, 3)], ['99.9', '99.6', '33.3']);
});

test('differences are described with readable changes and places', () => {
  const place = { referenceStart: 1204, referenceEnd: 1206, sequenceStart: 9, sequenceEnd: 11 };
  const described = (type, reference, observed) => Object.values(describeDifference({ ...place, type, reference, observed }));
  assert.deepEqual(described('uncalled', 'ACG', 'NNN'), ['Uncalled', 'ACG → NNN', '1,204–1,206', '9–11']);
  assert.deepEqual(described('deletion', 'ACGTACGTACGT', ''), ['Deletion', 'ACGTACGTACGT (12 bp)', '1,204–1,206', 'after 9']);
  assert.deepEqual(described('deletion', 'ACGTACGTACGTA', ''), ['Deletion', 'ACGTACGTAC… (13 bp)', '1,204–1,206', 'after 9']);
  assert.deepEqual(described('insertion', '', 'TTA'), ['Insertion', 'TTA (3 bp)', 'after 1,204', '9–11']);
  assert.deepEqual(described('mnv', 'GCT', 'AAA').slice(0, 2), ['MNV', 'GCT → AAA']);
  assert.deepEqual(described('indel', 'ACGT'.repeat(300), 'TT').slice(0, 2), ['Indel', 'ACGTACGTAC… (1,200 bp) → TT']);
  assert.deepEqual(described('mixed', 'A', 'R').slice(0, 2), ['Mixed base', 'A → R (A or G)']);
  assert.deepEqual(described('substitution', 'A', 'Y').slice(0, 2), ['SNV', 'A → Y (C or T)']);
  const list = ['substitution', 'substitution', 'deletion', 'mixed'].map(type => ({ type, observed: 'R' })).concat({ type: 'uncalled', observed: 'NNN' });
  assert.equal(countDifferences(list), '2 SNVs, 1 deletion');
  assert.equal(countDifferences(['substitution', 'mnv', 'indel', 'indel'].map(type => ({ type }))), '1 SNV, 1 MNV, 2 indels');
  assert.equal(countDifferences(list, ['mixed', 'uncalled']), '1 mixed base, 3 uncalled bases');
  assert.equal(countDifferences([]), '');
});

test('the outcome fits into a few words', () => {
  const list = (types, matches = 1204, gaps = 0) => ({ differences: types.map(type => ({ type, observed: type === 'uncalled' ? 'NNN' : 'R' })), identity: { matches, compared: 1204, gaps } });
  assert.deepEqual([list([]), list(['uncalled']), list(['deletion'], 1204, 3), list(['substitution', 'insertion', 'uncalled'], 1203, 40), list(['mixed']),
    list(['deletion', 'mixed', 'mixed'], 1204, 1)].map(describeVerdict), [
    '100% identity, no variants', '100% identity, no variants', '99.8% identity, 1 variant', '96.7% identity, 2 variants', '100% identity, no variants, 1 mixed base',
    '99.9% identity, 1 variant, 2 mixed bases']);
  assert.equal(describeAligned(list(['deletion'])), '1,204 bases aligned');
  assert.equal(describeAligned(list(['uncalled', 'deletion', 'uncalled'])), '1,204 bases aligned, 6 N skipped');
});

test('unaligned ends are told apart from bases beyond a linear reference', () => {
  const sequence = reverseComplement(dna(40, 8) + bases.slice(0, 200)) + dna(50, 9);
  const comparison = { referenceSpan: [0, 200], sequenceSpan: [0, 200], reversed: true, repeated: false };
  assert.deepEqual(comparisonNotes(comparison, reference, 290), ['Beyond the start of the reference: FASTA 201–290.']);
  assert.deepEqual(comparisonNotes({ ...comparison, reversed: false, sequenceSpan: [1, 201], repeated: true }, reference, 290), [
    'Not aligned to the reference: FASTA 202–290.', 'Beyond the start of the reference: FASTA 1.',
    'Another part of the reference matches almost as well as this one.']);
  assert.deepEqual(comparisonNotes(comparison, reference, 290, { overhangs: false }), [], 'the page leaves out bases beyond the reference');
  assert.deepEqual(comparisonNotes({ ...comparison, sequenceSpan: [5, 205] }, { ...reference, circular: true }, 290),
    ['Not aligned to the reference: FASTA 1–5 and 206–290.']);
  assert.equal(sequence.length, 290);
});

test('alignment rows count down on the opposite strand and mark every kind of column', () => {
  const swap = base => ({ A: 'C', C: 'A', G: 'T', T: 'G' })[base];
  const code = { A: 'R', G: 'R', C: 'Y', T: 'Y' }[bases[150]];
  const observed = `${bases.slice(80, 100)}${swap(bases[100])}${bases.slice(101, 150)}${code}${bases.slice(151, 170)}N${bases.slice(171, 200)}${bases.slice(265, 340)}`;
  const comparison = compareToReference(reverseComplement(observed), reference);
  const text = referenceReportText({ comparison, reference: { ...reference, hash: 'hash' }, name: 'Sample', sequence: observed, warning: '' });
  assert.match(text, /on the opposite strand\. Changes are written in the direction of the reference\./);
  assert.match(text, /Identity: 74\.4% \(192 of 258 positions, gaps included\)\nVariants: 1 SNV, 1 deletion\nNot counted as variants: 1 mixed base, 1 uncalled base\n/);
  const blocks = text.split('\n\n').filter(block => block.startsWith('reference ')).map(block => block.trimEnd().split('\n'));
  const numbers = line => [...line.matchAll(/ (\d+)(?= |$)/g)].map(match => Number(match[1]));
  assert.deepEqual(blocks.map(block => numbers(block[0])), [[81, 140], [141, 200], [201, 260], [261, 320], [321, 340]]);
  // The third block falls inside the deletion, so the sequence shows only its next base.
  assert.deepEqual(blocks.map(block => numbers(block[2])), [[195, 136], [135, 76], [75, 75], [75, 21], [20, 1]]);
  const markers = blocks.map(block => block[1].slice(18).padEnd(60)).join('');
  assert.deepEqual([20, 70, 90, 120, 0].map(column => markers[column]), ['.', ':', ' ', ' ', '|']);

  const html = renderReferenceAlignmentHtml(comparison, reference);
  assert.equal(html.replace(/<[^>]+>/g, ''), blocks.map(block => block.join('\n')).join('\n\n'));
  for (const name of ['aln-mismatch', 'amb', 'uncalled', 'aln-gap']) assert.ok(html.includes(`class="${name}"`), name);
  assert.equal(renderDifferenceRows(comparison.differences).match(/data-sequence-position="\d+"/g).length, 4);
});

test('a span across the origin of a circular reference names both parts', () => {
  const span = { referenceSpan: [380, 460], sequenceSpan: [0, 80], reversed: false };
  assert.match(describeSpan(span, { ...reference, circular: true }), /reference bases 381–400 and 1–60 of 400 on the same strand/);
});

test('exported tables join comparisons and neutralize spreadsheet formulas', () => {
  const comparison = { reversed: true, differences: [
    { type: 'insertion', reference: '', observed: 'GAT', referenceStart: 5, referenceEnd: 6, sequenceStart: 7, sequenceEnd: 9 }] };
  const entry = name => ({ name, reference: { name: '@SUM(A1)\tx', hash: 'abc' }, comparison });
  assert.deepEqual(referenceDifferencesTsv([entry('one'), entry('=two')]).split('\n'), [
    'sample\ttype\tstart\tend\tref\talt\treads\tfwd_base\tfwd_phred\trev_base\trev_phred\tfasta_start\tfasta_end\tstrand\treference',
    "one\tInsertion\t5\t6\t-\tGAT\t\t\t\t\t\t7\t9\t-\t'@SUM(A1) x",
    "'=two\tInsertion\t5\t6\t-\tGAT\t\t\t\t\t\t7\t9\t-\t'@SUM(A1) x", '']);
});
