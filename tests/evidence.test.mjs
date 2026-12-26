import test from 'node:test';
import assert from 'node:assert/strict';
import { differenceEvidence, readCalls } from '../src/scripts/evidence.js';
import { automaticPosition, outputFasta } from '../src/scripts/outputs.js';
import { compareToReference, parseReference, reverseComplement } from '../src/scripts/reference.js';
import { describeEvidence, describeSupport, referenceDifferencesTsv, referenceReportText, renderDifferenceRows } from '../src/scripts/referenceReport.js';
import { readAssemblyAlignment } from '../src/scripts/results.js';
import { extractCleanFasta } from '../src/scripts/sequtils.js';

// The score of every base equals its .ab1 position, plus 20 in the reverse read.
const scores = (length, extra = 0) => Array.from({ length }, (_, i) => i + 1 + extra);
const outputs = { consensus_full: '>full\nACGTACGTTGCA\n', consensus_strict: '>strict\nGTACGTTG\n' };
const summary = { orientation: 'revcomp', trim_f: [2, 11, 12], trim_r: [1, 11, 12], alignment: {
  schema_version: 1, forward: 'ACGTAC-TTG--', reverse: '--GTACGTTGCA', overlap_span: [2, 10],
  outputs: { consensus_full: { span: [0, 12] }, consensus_strict: { span: [2, 10] } },
} };
const pair = {
  outputs, alignment: readAssemblyAlignment(summary, outputs), readWindows: { forward: [2, 11, 12], reverse: [1, 11, 12] },
  baseCalls: { forward: { bases: 'NNACGTACTTGN', qual: scores(12) }, reverse: { bases: 'NTGCAACGTACN', qual: scores(12, 20) } },
};
const at = (sequenceStart, sequenceEnd, observed, reference = '') => ({
  type: observed ? 'insertion' : 'deletion', observed, reference, sequenceStart, sequenceEnd,
});

test('each difference shows the bases of both reads and their lowest score', () => {
  const calls = readCalls(pair, 'full'), comparison = { rows: { sequence: 'ACGTACGTTGCA', reference: '-'.repeat(12) }, sequenceSpan: [0, 12], reversed: false };
  assert.deepEqual([calls.forward.length, calls.reverse.length], [12, 12]);
  const evidence = (...difference) => Object.values(differenceEvidence(at(...difference), calls, comparison))
    .map(item => item && [item.bases, item.phred, item.differs]);
  assert.deepEqual(evidence(5, 5, 'A'), [['A', 7, false], ['A', 29, false]]);
  assert.deepEqual(evidence(4, 6, 'TAC'), [['TAC', 6, false], ['TAC', 28, false]]);
  // The forward read skips base 7. Bases 6 and 8 beside it have the scores 8 and 9.
  assert.deepEqual(evidence(7, 7, 'G'), [['', 8, true], ['G', 27, false]]);
  assert.deepEqual(evidence(1, 1, 'A'), [['A', 3, false], null]);
  // Deletions lie between two bases, and a read has to reach both.
  assert.deepEqual(evidence(4, 5, '', 'G'), [['', 6, false], ['', 29, false]]);
  assert.deepEqual(evidence(10, 11, '', 'A'), [null, ['', 23, false]]);
  // Changes are written in the direction of the reference.
  assert.equal(differenceEvidence(at(4, 6, 'GTA', 'CCC'), calls, { reversed: true }).forward.bases, 'GTA');
});

test('positions follow the selected output and its FASTA with ambiguity codes', () => {
  for (const target of ['strict', 'strictMixed']) {
    const { forward, reverse } = readCalls(pair, target);
    assert.deepEqual([forward[0], reverse[0], forward[4], reverse.length], [{ base: 'G', phred: 5 }, { base: 'G', phred: 31 }, { base: '-', phred: null }, 8]);
  }
  assert.equal(readCalls({ ...pair, alignment: null }, 'full'), null);
  const withoutScores = readCalls({ ...pair, baseCalls: { forward: null, reverse: { bases: '', qual: null } } }, 'full');
  const { forward, reverse } = differenceEvidence(at(5, 5, 'A', 'G'), withoutScores, { reversed: false });
  assert.deepEqual([forward.bases, forward.phred, reverse.bases, reverse.phred], ['A', null, 'A', null]);
});

test('a read FASTA shows the original call below an N, but no other letters of the file', () => {
  const calls = readCalls(pair, 'readR');
  assert.deepEqual(Object.keys(calls), ['reverse']);
  assert.deepEqual([calls.reverse[0], calls.reverse.length], [{ base: 'T', phred: 22 }, 10]);
  assert.equal(readCalls({ ...pair, baseCalls: { forward: null, reverse: null } }, 'readR'), null);
  assert.equal(readCalls({ ...pair, readWindows: { reverse: [1, 11, 13] } }, 'readR'), null, 'another version of the file');

  const letters = 'NA<IMG SRC=X ONERROR=B>TN';
  const crafted = readCalls({ ...pair, readWindows: { reverse: [1, 24, 25] }, baseCalls: { reverse: { bases: letters, qual: null } } }, 'readR');
  assert.equal(crafted.reverse.map(({ base }) => base).join(''), 'ANNMGNSRCNNNNNNRRNRNBNT');
  const uncalled = { type: 'uncalled', reference: 'A', observed: 'N', referenceStart: 1, referenceEnd: 1, sequenceStart: 1, sequenceEnd: 1 };
  const html = renderDifferenceRows([uncalled], { calls: { forward: [{ base: '<b>', phred: 5 }] }, comparison: { reversed: false } });
  assert.doesNotMatch(html, /<b>|Q5/, 'the table shows no letters of the file');
});

// Base calls from a row. A space means that the read does not reach the column.
const callsOf = (row, phred) => [...row].map((base, i) => base === ' ' ? null : { base, phred: base === '-' ? null : phred(i) });
const start = 'GATTACAGGCTTAACCGTATGCC', end = 'TGTTAGCAATCGGATCTGACC';

test('insertions and deletions in repeats show the bases that each read really has', () => {
  // The part of the FASTA and of the reference between the same ends, then rows of one read with
  // their evidence: its bases, and whether they differ. The other read has the FASTA without gaps.
  const cases = [
    ['AAAA', 'AAA', { AAAA: ['A', false], '-AAA': ['', true], 'AAA-': ['', true], 'A--A': ['', true] }],
    ['AAAA', 'AA', { AAAA: ['AA', false], 'AA-A': ['A', true] }],
    ['AAAA', 'AAAAA', { AAAA: ['', false], 'AA-A': ['', false] }],
    ['CATCAT', 'CAT', { CATCAT: ['CAT', false], 'CATC-T': ['CT', true], '---CAT': ['', true] }],
    ['CACACA', 'CACA', { CACACA: ['CA', false], 'CAC-CA': ['C', true], '--CACA': ['', true] }],
    ['GTTAC', '', { GTTAC: ['GTTAC', false], 'GTT-C': ['GTTC', true] }],
    ['GNTAC', '', { GTTAC: ['GTTAC', false], 'G-TAC': ['GTAC', true] }, 'GTTAC'],
    // The read has another base in front of the repeat.
    ['AAAAA', 'AAAA', { TAAAA: ['T', true] }],
    // The FASTA has an N, an ambiguity code, or an edited base in the run. The reads do not.
    ['AANAAA', 'AAAAA', { 'A-AAAA': ['', true], 'AAAAA-': ['', true], AAAAAA: ['A', false] }, 'AAAAAA'],
    ['AARAAA', 'AAAAA', { 'A-AAAA': ['', true], 'AAAAA-': ['', true], AAAAAA: ['A', false] }, 'AAAAAA'],
    ['AACAAA', 'AAAAA', { 'A-AAAA': ['', true], 'AAAAA-': ['', true], AAAAAA: ['A', true] }, 'AAAAAA'],
    // A change of another base in the same run. If the two are side by side, they are one variant.
    ['AAAAAA', 'AAAAG', { 'AAAAA-': ['', true, 'A'], '-AAAAA': ['', true, 'A'], AAAAAA: ['A', false, 'AA'] }],
  ];
  for (const reversed of [false, true]) {
    const strand = row => reversed ? [...row].reverse().map(base => base === '-' ? base : reverseComplement(base)).join('') : row;
    for (const [middle, expected, rows, other = middle] of cases) {
      const comparison = compareToReference(strand(start + middle + end), parseReference(`>ref\n${start}${expected}${end}`));
      const change = comparison.differences.find(({ reference, observed }) => reference.length !== observed.length);
      for (const [row, [single, differs, joined]] of Object.entries(rows)) {
        const calls = middle => callsOf(strand(start + middle + end), () => 40);
        const { forward } = differenceEvidence(change, { forward: calls(row), reverse: calls(other) }, comparison);
        assert.deepEqual([forward.bases, forward.differs, forward.partly, forward.phred], [change.parts ? joined : single, differs, false, 40],
          `${middle} against ${expected || 'nothing'}, read ${row}, ${reversed ? 'opposite' : 'same'} strand`);
      }
    }
  }
});

test('the weakest base of a repeat stands for an extra or missing one', () => {
  const sequence = `${start}AAAA${end}`, comparison = compareToReference(sequence, parseReference(`>ref\n${start}AAA${end}`));
  const phred = i => i === start.length + 1 ? 14 : 50;
  const { forward, reverse } = differenceEvidence(comparison.differences[0], {
    forward: callsOf(sequence, phred), reverse: callsOf(`${start}AAA-${end}`, phred),
  }, comparison);
  assert.deepEqual([forward.phred, reverse.phred], [14, 14]);
});

test('a read shows a joined variant only if it has all of its changes', () => {
  // GCT became AAA, and CC became T. The reads have both, one of the changes, or end inside.
  const evidence = (wanted, observed, rows) => {
    const sequence = start + observed + end, comparison = compareToReference(sequence, parseReference(`>ref\n${start}${wanted}${end}`));
    assert.equal(comparison.differences.length, 1);
    return Object.values(differenceEvidence(comparison.differences[0], Object.fromEntries(Object.entries(rows).map(([read, row]) =>
      [read, callsOf(row.padEnd(sequence.length), i => i === start.length + 1 ? 12 : 40)])), comparison))
      .map(item => item && [item.bases, item.phred, item.partly, item.differs]);
  };
  assert.deepEqual(evidence('GCT', 'AAA', { forward: `${start}AAA${end}`, reverse: `${start}ACA${end}` }), [['AAA', 12, false, false], ['ACA', 12, false, true]]);
  assert.deepEqual(evidence('GCT', 'AAA', { forward: `${start}AA`, reverse: start }), [['AA', 12, true, false], null]);
  // A gap can be anywhere in a run that goes on beside the variant.
  for (const row of ['TAAAA-', 'T-AAAA']) assert.deepEqual(evidence('GAAAA', 'TAAAAA', { forward: start + row + end })[0].filter((_, i) => i !== 1), ['T', false, true], row);
  for (const row of ['AAA-', '-AAA']) assert.deepEqual(evidence('CCCAAA', 'AAAA', { forward: start + row + end })[0].filter((_, i) => i !== 1), ['', false, true], row);
  assert.deepEqual(evidence('CC', 'T', { forward: `${start}T${end}`, reverse: `${start}G${end}` }), [['T', 12, false, false], ['G', 12, false, true]], 'the weak T beside it is in the same run');
});

test('a read that ends inside a difference is only partly covered', () => {
  const insert = 'GAAGTCCGATACGGTTCAGATTCACCGTGAATCTTGG', sequence = `${start}${insert}${end}`;
  const evidence = (row, target) => {
    const comparison = compareToReference(sequence, parseReference(`>ref\n${target}`));
    return differenceEvidence(comparison.differences[0], { forward: callsOf(row.padEnd(sequence.length), () => 40) }, comparison).forward;
  };
  const part = evidence(`${start}${insert.slice(0, 20)}`, start + end);
  assert.deepEqual(part, { bases: insert.slice(0, 20), phred: 40, partly: true, differs: false });
  assert.equal(describeEvidence(part), 'GAAGTCCGAT… (20 bp), Q40, partly covered');
  assert.equal(evidence(`${start}${insert.slice(0, 19)}C`, start + end).differs, true);
  assert.equal(evidence(start, start + end), null);

  // The read ends inside the run, so its number of bases stays unknown.
  const run = `${start}AAAA${end}`, comparison = compareToReference(run, parseReference(`>ref\n${start}AAAAA${end}`));
  const { forward } = differenceEvidence(comparison.differences[0], { forward: callsOf(`${start}AAA`.padEnd(run.length), () => 40) }, comparison);
  assert.deepEqual([forward.partly, describeEvidence(forward)], [true, 'partly covered']);
  const table = referenceDifferencesTsv([{ name: 'x', reference: { name: 'ref' }, comparison, calls: { forward: callsOf(`${start}AAA`.padEnd(run.length), () => 40) } }]);
  assert.equal(table.split('\n')[1].split('\t')[7], 'partly covered');
});

test('the table says in a few words whether both reads show a difference', () => {
  const change = at(5, 5, 'A', 'G');
  const support = (forward, reverse, type = 'substitution') => {
    const list = call => Array.from({ length: 9 }, (_, i) => i === 4 ? call : { base: 'C', phred: 40 });
    const { text, doubtful = false } = describeSupport({ ...change, type }, { comparison: { reversed: false }, calls: { forward: list(forward), reverse: list(reverse) } });
    return [text, doubtful];
  };
  const call = base => ({ base, phred: 30 });
  assert.deepEqual(support(call('A'), call('A')), ['Both agree', false]);
  assert.deepEqual(support(call('A'), null), ['Forward only', false]);
  assert.deepEqual(support(null, call('A')), ['Reverse only', false]);
  assert.deepEqual(support(call('A'), call('G')), ['Reads differ', true]);
  assert.deepEqual(support(call('G'), call('G')), ['Not in the reads', true], 'an edited base');
  assert.deepEqual(support(null, call('G')), ['Not in the reads', true]);
  assert.deepEqual(support(null, null), ['Partly covered', false]);
  // A mixed base can come from two reads that each show one of its bases.
  const mixed = { ...change, observed: 'R', type: 'mixed' };
  const item = calls => ({ comparison: { reversed: false }, calls: Object.fromEntries(Object.entries(calls).map(([read, base]) => [read, Array(9).fill(call(base))])) });
  assert.deepEqual(describeSupport(mixed, item({ forward: 'A', reverse: 'G' })), { text: 'Reads differ' });
  assert.deepEqual(describeSupport(mixed, item({ forward: 'A', reverse: 'A' })), { text: 'Both agree' });
  assert.equal(describeSupport(mixed, item({ forward: 'A' })), null);
});

// A pair whose reads show the given rows. Every score is 50, unless `weak` names an .ab1 base of the forward read.
function assembledRows(forward, reverse, weak = {}) {
  const sequence = [...forward].map((base, i) => base === '-' ? reverse[i] : base).join(''), length = sequence.length;
  const letters = { forward: forward.replaceAll('-', ''), reverse: reverse.replaceAll('-', '') };
  const window = ({ length }) => [0, length, length], outputs = { consensus_full: `>full\n${sequence}\n` };
  return { sequence, outputs, request: { files: { reverse: {} } },
    alignment: readAssemblyAlignment({ orientation: 'raw', trim_f: window(letters.forward), trim_r: window(letters.reverse), alignment: {
      schema_version: 1, forward, reverse, overlap_span: [0, length], outputs: { consensus_full: { span: [0, length] } },
    } }, outputs),
    baseCalls: Object.fromEntries(Object.entries(letters).map(([read, bases]) =>
      [read, { bases, qual: [...bases].map((_, i) => read === 'forward' && weak[i + 1] || 50) }])) };
}

test('after a deletion, positions and calls still belong to the same bases', () => {
  const forward = `${start}AAAA${end}`, reverse = `${start}AA-A${end}`, result = assembledRows(forward, reverse);
  const automatic = readCalls(result, 'full');
  for (const deleted of [[1], [forward.length], [26], [5, 6, 7], [1, 2, 26, forward.length - 1, forward.length]]) {
    const edits = new Map(deleted.map(position => [position, '-']).reverse());
    const { seq } = extractCleanFasta(outputFasta(result, 'full', edits)), calls = readCalls(result, 'full', edits);
    assert.deepEqual([seq.length, calls.forward.length, calls.reverse.length], Array(3).fill(forward.length - deleted.length));
    [...seq].forEach((base, i) => {
      const position = automaticPosition(i + 1, edits);
      assert.equal(deleted.includes(position), false);
      assert.equal(base, result.sequence[position - 1]);
      for (const read of ['forward', 'reverse']) {
        const { deleted: before, ...call } = calls[read][i];
        assert.deepEqual(call, automatic[read][position - 1]);
      }
    });
  }
  assert.equal(automaticPosition(7), 7);
});

test('the evidence shows a deleted base that the reads have', () => {
  // Forward: four A, the second one weak. The FASTA has three, because the user deleted one.
  const forward = `${start}AAAA${end}`;
  const cases = [
    // The reverse read agrees with the deletion.
    [`${start}AAA-${end}`, 'AAAA', { bases: 'A', phred: 7, differs: true }, { bases: '', phred: 50, differs: false }, 'Reads differ'],
    [`${start}AAA-${end}`, 'AA', { bases: 'AA', phred: 7, differs: true }, { bases: 'A', phred: 50, differs: false }, 'Reads differ'],
    // Both reads have the deleted base.
    [forward, 'AAAA', { bases: 'A', phred: 7, differs: true }, { bases: 'A', phred: 50, differs: true }, 'Not in the reads'],
  ];
  for (const [reverse, expected, ...reads] of cases) {
    const text = reads.pop(), result = assembledRows(forward, reverse, { 25: 7 });
    for (const deleted of [24, 25, 26, 27]) {
      const edits = new Map([[deleted, '-']]), { seq } = extractCleanFasta(outputFasta(result, 'full', edits));
      assert.equal(seq, `${start}AAA${end}`);
      for (const reversed of [false, true]) {
        const target = `${start}${expected}${end}`, label = `${expected}, base ${deleted}, ${reversed ? 'opposite' : 'same'} strand`;
        const comparison = compareToReference(seq, parseReference(`>ref\n${reversed ? reverseComplement(target) : target}`));
        assert.equal(comparison.differences.length, 1, label);
        const calls = readCalls(result, 'full', edits), evidence = differenceEvidence(comparison.differences[0], calls, comparison);
        const shown = ({ bases, phred, differs }) => ({ bases: reversed ? reverseComplement(bases) : bases, phred, differs });
        assert.deepEqual(Object.values(evidence).map(shown), reads, label);
        assert.equal(describeSupport(comparison.differences[0], { calls, comparison }).text, text, label);
      }
    }
  }
  // Beside a deletion in another place, nothing changes.
  const result = assembledRows(forward, forward), edits = new Map([[10, '-']]);
  const comparison = compareToReference(extractCleanFasta(outputFasta(result, 'full', edits)).seq, parseReference(`>ref\n${forward.replace('AAAA', 'AAAAA')}`));
  const [, insertion] = comparison.differences, { forward: read } = differenceEvidence(insertion, readCalls(result, 'full', edits), comparison);
  assert.deepEqual([comparison.differences.length, read.bases, read.differs], [2, '', false]);
});

test('the table, the report and the TSV describe the evidence', () => {
  const item = (bases, phred, partly = false) => ({ bases, phred, partly });
  assert.deepEqual([item('T', 58), item('', 40), item('', null), item('ACGTTGACGTTGA', 9), null].map(describeEvidence),
    ['T, Q58', 'no base, Q40', 'no base', 'ACGTTGACGT… (13 bp), Q9', 'not covered']);

  const region = 'GATTACAGGCTTAACCGTATGCCATTGACCGTTAGCAATCGGATCTGACC';
  const sequence = `${region.slice(0, 20)}A${region.slice(21, 40)}${region.slice(41)}`; // G → A at 21, a G deleted at 41
  const reference = { ...parseReference(`>ref\n${region}`), hash: 'hash' };
  const comparison = compareToReference(sequence, reference);
  assert.deepEqual(comparison.differences.map(({ type }) => type), ['substitution', 'deletion']);
  const calls = { forward: callsOf(sequence.slice(0, 30).padEnd(sequence.length), () => 50),
    reverse: callsOf(`${sequence.slice(0, 20)}G${sequence.slice(21)}`, i => i === 20 ? 8 : 60) };
  const cells = shown => renderDifferenceRows(comparison.differences, { comparison, calls: shown }).split('</tr>').slice(0, 2)
    .map(row => row.match(/<td>.*?<\/td>/g).slice(0, -1).join(''));
  const [change, missing] = ['<td><code>G</code> → <code>A</code></td><td>21</td>', '<td><code>G</code> (1&nbsp;bp)</td><td>42</td>'];
  assert.deepEqual(cells(calls), [`${change}<td><mark class="aln-mismatch">Reads differ</mark></td>`, `${missing}<td>Reverse only</td>`]);
  assert.deepEqual(cells({ reverse: calls.forward }), [change, missing], 'one read has nothing to agree with');
  const report = shown => referenceReportText({ comparison, reference, name: 'Sample', sequence, warning: '', calls: shown });
  assert.match(report(calls), /^SNV: G → A, reference 21, FASTA 21; forward read: A, Q50; reverse read: G, Q8$/m);
  assert.match(report(calls), /^Deletion: G \(1 bp\), .*; forward read: not covered; reverse read: no base, Q60$/m);
  assert.match(report({ reverse: calls.reverse }), /FASTA 21; read: G, Q8$/m);
  const rows = [calls, { reverse: calls.reverse }, null].flatMap(shown => referenceDifferencesTsv([{ name: 'x', reference, comparison, calls: shown }])
    .split('\n').slice(1, 3).map(row => row.split('\t').slice(6, 11)));
  assert.deepEqual(rows, [
    ['Reads differ', 'A', '50', 'G', '8'], ['Reverse only', 'not covered', '', '-', '60'],
    ['', '', '', 'G', '8'], ['', '', '', '-', '60'],
    ['', '', '', '', ''], ['', '', '', '', ''],
  ]);
  assert.doesNotMatch(renderDifferenceRows(comparison.differences), /Both|only|Reads/);
  assert.doesNotMatch(report(null), /read:|Phred/);
});
