import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';

import { MAX_REFERENCE_BASES, beatsChance, compareToReference, parseReference, reverseComplement } from '../src/scripts/reference.js';
import { computeMottTrimWindow, parseABIF } from '../src/scripts/traceviewer.js';

const CODES = { R: 'AG', Y: 'CT', S: 'CG', W: 'AT', K: 'GT', M: 'AC', B: 'CGT', D: 'AGT', H: 'ACT', V: 'ACG' };

function random(seed) {
  let state = seed;
  const next = () => {
    state = (state + 0x6D2B79F5) | 0;
    let t = Math.imul(state ^ (state >>> 15), 1 | state);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  const int = n => Math.floor(next() * n);
  const pick = options => options[int(options.length)];
  const dna = (length, letters = 'ACGT') => Array.from({ length }, () => pick(letters)).join('');
  return { next, int, pick, dna };
}

const compare = (sequence, reference, circular = false) => compareToReference(sequence, { sequence: reference, circular });
const other = base => 'ACGT'.replace(base, '')[0];
const summary = difference => {
  const { type, reference, observed, referenceStart, referenceEnd } = difference;
  return [type, referenceStart, referenceEnd, reference, observed];
};

// The reported differences and the reference must reproduce the sequence exactly.
function rebuild(reference, comparison) {
  const base = index => reference[index % reference.length];
  let [at, end] = comparison.referenceSpan, rebuilt = '';
  for (const { reference: removed, observed, referenceStart } of comparison.differences) {
    let start = referenceStart - (removed ? 1 : 0);
    while (start < comparison.referenceSpan[0]) start += reference.length;
    while (at < start) rebuilt += base(at++);
    rebuilt += observed;
    at += removed.length;
  }
  while (at < end) rebuilt += base(at++);
  return rebuilt;
}

const GENBANK = `LOCUS       TOYPLASMID                48 bp    DNA     circular SYN 01-JAN-2026
DEFINITION  Example record.
FEATURES             Location/Qualifiers
     source          1..48
ORIGIN
        1 acgtacgtac gtaaccggtt acgtacgtac gtaaccggtt
       41 ggccttaa
//
`;

test('references are read from FASTA, GenBank, numbered lines, and plain DNA', () => {
  const sequence = 'ACGTACGTACGTAACCGGTTACGTACGTACGTAACCGGTTGGCCTTAA';
  assert.deepEqual(parseReference(`\uFEFF\n> My   gene, partial\r\n${sequence.slice(0, 30)}\r\n${sequence.slice(30).toLowerCase()}\r\n`),
    { name: 'My gene, partial', sequence, circular: false });
  assert.deepEqual(parseReference(GENBANK), { name: 'TOYPLASMID', sequence, circular: true });
  assert.equal(parseReference(GENBANK.replace('TOYPLASMID', 'Exported  '), 'pToy').name, 'pToy');
  assert.equal(parseReference(GENBANK.replace('circular', 'linear')).circular, false);
  assert.deepEqual(parseReference('        1 acgtacgtac gtaaccggtt\n       21 acguacguac'), { name: 'Reference', sequence: 'ACGTACGTACGTAACCGGTTACGTACGTAC', circular: false });
  assert.equal(parseReference(`>\n${sequence}`, 'file name').name, 'file name');
  assert.equal(parseReference('RYSWKMBDHVNACGTACGTACGT').sequence, 'RYSWKMBDHVNACGTACGTACGT');
});

test('unusable references are refused with a reason', () => {
  const refused = [
    ['', /Paste a reference/], [' \n ', /Paste a reference/],
    ['>a\nACGTACGTACGTACGTACGT\n>b\nACGTACGTACGTACGTACGT', /exactly one FASTA record/],
    ['ACGTACGTACGTACGTACGT\n>late\nACGT', /exactly one FASTA record/],
    [GENBANK + GENBANK, /one GenBank record/],
    [GENBANK.replace(/ORIGIN[\s\S]*/, '//\n'), /no sequence/], [GENBANK.replace(/ORIGIN[\s\S]*/, 'ORIGIN\n//\n'), /no sequence/],
    ['>protein\nMKTAYIAKQRQISFVKSHFSRQ', /DNA letters only.*“I”/], ['ACGT-ACGTACGTACGTACGTACGT', /“-”/],
    ['ACGTACGTAC', /at least 20 bases/], ['A'.repeat(MAX_REFERENCE_BASES + 1), /1,000,001 bases. The limit is 1,000,000/],
    ['\tSnapGene\0\0\u0001', /not plain text/],
  ];
  for (const [text, message] of refused) assert.throws(() => parseReference(text), message);
});

test('each kind of difference has its reference and sequence position on both strands', () => {
  const reference = random(11).dna(900);
  const [snp, mixed, uncalled, deleted, inserted, excluded] = [220, 270, 320, 380, 440, 500];
  const code = Object.keys(CODES).find(key => CODES[key].length === 2 && CODES[key].includes(reference[mixed]));
  const conflict = Object.keys(CODES).find(key => CODES[key].length === 2 && !CODES[key].includes(reference[excluded]));
  // Neighbouring bases differ from the edits, so each event has only one possible place.
  const insert = `${other(reference[inserted])}GAT${other(reference[inserted - 1])}`;
  const removed = reference.slice(deleted, deleted + 7);
  assert.notEqual(removed[0], reference[deleted + 7]);
  const sequence = reference.slice(200, snp) + other(reference[snp]) + reference.slice(snp + 1, mixed) + code
    + reference.slice(mixed + 1, uncalled) + 'NNN' + reference.slice(uncalled + 3, deleted) + reference.slice(deleted + 7, inserted)
    + insert + reference.slice(inserted, excluded) + conflict + reference.slice(excluded + 1, 600);
  const expected = [
    ['substitution', 221, 221, reference[snp], other(reference[snp])],
    ['mixed', 271, 271, reference[mixed], code],
    ['uncalled', 321, 323, reference.slice(uncalled, uncalled + 3), 'NNN'],
    ['deletion', 381, 387, removed, ''],
    ['insertion', 440, 441, '', insert],
    ['substitution', 501, 501, reference[excluded], conflict],
  ];
  const places = [[21, 21], [71, 71], [121, 123], [180, 181], [234, 238], [299, 299]];
  const direct = compare(sequence, reference);
  assert.deepEqual(direct.differences.map(summary), expected);
  assert.deepEqual(direct.differences.map(({ sequenceStart, sequenceEnd }) => [sequenceStart, sequenceEnd]), places);
  assert.deepEqual([direct.reversed, direct.referenceSpan, direct.sequenceSpan, direct.repeated], [false, [200, 600], [0, sequence.length], false]);
  // Mixed bases and Ns are left out of the identity. The two substitutions and every base of a gap count.
  assert.deepEqual(direct.identity, { matches: 400 - 7 - 3 - 1 - 2, compared: 400 - 7 - 3 - 1, gaps: removed.length + insert.length });
  assert.equal(direct.rows.reference.replaceAll('-', ''), reference.slice(200, 600));
  assert.equal(direct.rows.sequence.replaceAll('-', ''), sequence);

  const reverse = compare(reverseComplement(sequence), reference);
  assert.equal(reverse.reversed, true);
  assert.deepEqual(reverse.differences.map(summary), expected);
  assert.deepEqual(reverse.differences.map(({ sequenceStart, sequenceEnd }) => [sequenceStart, sequenceEnd]),
    places.map(([start, end]) => [sequence.length + 1 - end, sequence.length + 1 - start]));
});

test('equivalent insertions and deletions follow the HGVS 3′ rule', () => {
  const { dna } = random(5);
  const cases = [
    // Repeat in the reference, repeat in the sequence, next base, and the expected event counted from the repeat.
    ['AAAAAAAA', 'AAAAAAA', 'C', ['deletion', 8, 8, 'A', '']],
    ['AAAAAAAA', 'AAAAAAAAAA', 'C', ['insertion', 8, 9, '', 'AA']],
    ['CACACACACA', 'CACACACA', 'G', ['deletion', 9, 10, 'CA', '']],
    ['CACACACACA', 'CACACACA', 'CG', ['deletion', 10, 11, 'AC', '']], // The repeat runs one base further.
    ['TGATGATGA', 'TGATGATGATGA', 'C', ['insertion', 9, 10, '', 'TGA']],
  ];
  for (const [before, after, next, [type, start, end, removed, added]] of cases) {
    const left = `${dna(150)}G`, right = `${next}${dna(150)}`;
    const expected = [[type, left.length + start, left.length + end, removed, added]];
    for (const sequence of [left + after + right, reverseComplement(left + after + right)]) {
      assert.deepEqual(compare(sequence, left + before + right).differences.map(summary), expected, `${before} to ${after}`);
    }
  }
});

test('changes side by side are one variant on both strands', () => {
  const { dna, int, pick } = random(27), left = `${dna(80)}CA`, right = `TG${dna(80)}`;
  const variants = (wanted, observed, flip = bases => bases) => {
    const reference = left + wanted + right, comparison = compare(flip(left + observed + right), reference);
    assert.equal(rebuild(reference, comparison), left + observed + right);
    return comparison.differences;
  };
  for (const flip of [bases => bases, reverseComplement]) {
    assert.deepEqual(variants('GCT', 'AAA', flip).map(summary), [['mnv', 83, 85, 'GCT', 'AAA']], 'a replaced codon');
    assert.deepEqual(variants('GCT', 'ACA', flip).map(summary), [['substitution', 83, 83, 'G', 'A'], ['substitution', 85, 85, 'T', 'A']], 'a match in between');
    assert.deepEqual(variants('GG', 'C', flip).map(summary), [['indel', 83, 84, 'GG', 'C']]);
    assert.deepEqual(variants('G', 'CCC', flip).map(summary), [['indel', 83, 83, 'G', 'CCC']]);
    assert.deepEqual(variants('GNG', 'CNC', flip).map(({ type }) => type), ['substitution', 'uncalled', 'substitution'], 'an N is no change');
    const [joined] = variants('GG', 'C', flip), size = left.length + 1 + right.length;
    assert.deepEqual([joined.sequenceStart, joined.sequenceEnd], flip === reverseComplement ? [size - 82, size - 82] : [83, 83]);
    assert.deepEqual(joined.parts.map(({ type }) => type).sort(), ['deletion', 'substitution']);
  }
  // Two variants never touch, and together with the reference they always give the sequence.
  const places = { substitution: 0, mnv: 0, indel: 0, insertion: 0, deletion: 0 };
  for (let round = 0; round < 300; round++) {
    const reference = left + dna(12, pick(['ACGT', 'AC'])) + right, at = 82 + int(8), removed = int(5);
    const sequence = reference.slice(0, at) + dna(int(5)) + reference.slice(at + removed);
    const comparison = compare(sequence, reference);
    assert.equal(rebuild(reference, comparison), sequence);
    let previous = 0;
    for (const { type, reference: wanted, observed, referenceStart, referenceEnd, parts } of comparison.differences) {
      const [first, last] = wanted ? [referenceStart, referenceEnd] : [referenceEnd, referenceStart];
      assert.ok(first > previous + 1, 'at least one matching base in between');
      previous = last;
      places[type]++;
      assert.equal(type, !observed ? 'deletion' : !wanted ? 'insertion' : wanted.length !== observed.length ? 'indel' : wanted.length > 1 ? 'mnv' : 'substitution');
      if (parts) assert.deepEqual(['reference', 'observed'].map(row => parts.map(part => part[row]).join('')), [wanted, observed]);
    }
  }
  assert.ok(Object.values(places).every(count => count > 15), JSON.stringify(places));
});

test('simulated edits are recovered exactly on both strands and across a circular origin', () => {
  const { next, int, pick, dna } = random(20261223);
  let events = 0, acrossOrigin = 0;
  for (let run = 0; run < 60; run++) {
    let reference = '';
    const length = 300 + int(1500), circular = run % 3 === 0;
    while (reference.length < length) {
      reference += next() < .12 ? pick('ACGT').repeat(3 + int(10)) : next() < .06 ? dna(2 + int(4)).repeat(3 + int(8)) : dna(20 + int(60));
    }
    reference = reference.slice(0, length);
    const base = index => reference[index % length];
    const bases = (from, to) => Array.from({ length: to - from }, (_, i) => base(from + i)).join('');
    const size = Math.min(length - 10, 150 + int(600)), first = circular ? int(length) : int(length - size + 1), stop = first + size;
    const expected = [];
    let sequence = '', at = first, edit = first + 25 + int(60);
    while (at < stop) {
      if (at !== edit || at > stop - 40) { sequence += base(at++); continue; }
      const kind = next();
      edit += 45 + int(80);
      if (kind < .5) {
        const mixed = kind > .35, codes = Object.keys(CODES).filter(code => CODES[code].includes(base(at)));
        const observed = mixed ? pick(codes) : pick('ACGT'.replace(base(at), ''));
        expected.push([mixed ? 'mixed' : 'substitution', at, at, base(at), observed]);
        sequence += observed;
        at++;
      } else if (kind < .6) {
        const count = 1 + int(5);
        expected.push(['uncalled', at, at + count - 1, bases(at, at + count), 'N'.repeat(count)]);
        sequence += 'N'.repeat(count);
        at += count;
      } else if (kind < .8) {
        let from = at, to = at + (next() < .7 ? 1 + int(4) : 5 + int(100));
        if (to > stop - 25) continue;
        at = to;
        while (base(from) === base(to)) { from++; to++; } // The 3' rule, applied to the reference itself.
        expected.push(['deletion', from, to - 1, bases(from, to), '']);
        edit = Math.max(edit, to + 40);
      } else {
        let added = next() < .4 ? base(at).repeat(1 + int(3)) : dna(1 + int(next() < .7 ? 5 : 90)), before = at;
        sequence += added;
        while (added[0] === base(before)) { added = added.slice(1) + added[0]; before++; }
        expected.push(['insertion', before - 1, before, '', added]);
        edit = Math.max(edit, before + 40);
      }
    }
    if (expected.some(([, , last]) => last > stop - 12)) continue; // Too close to the end to have one answer.
    const wanted = expected.map(([type, from, to, ...rest]) => [type, from % length + 1, to % length + 1, ...rest]);
    for (const reversed of [false, true]) {
      const given = reversed ? reverseComplement(sequence) : sequence;
      const comparison = compare(given, reference, circular);
      assert.deepEqual(comparison.differences.map(summary), wanted, `run ${run}`);
      assert.equal(comparison.reversed, reversed);
      assert.deepEqual([comparison.referenceSpan, comparison.sequenceSpan], [[first % length, first % length + size], [0, sequence.length]]);
      assert.equal(rebuild(reference, comparison), sequence);
      for (const { observed, sequenceStart, sequenceEnd } of comparison.differences) {
        const found = given.slice(sequenceStart - 1, sequenceEnd);
        if (observed) assert.equal(reversed ? reverseComplement(found) : found, observed);
        else assert.equal(sequenceEnd, sequenceStart + 1);
      }
    }
    events += wanted.length;
    acrossOrigin += Number(first % length + size > length);
  }
  assert.ok(events > 200 && acrossOrigin >= 5, `${events} events, ${acrossOrigin} across the origin`);
});

test('the alignment is as good as an exhaustive search', () => {
  const { next, int, pick, dna } = random(42);
  const gap = length => Math.min(5 + 2 * length, 30);
  const possible = base => CODES[base] ?? base;
  const score = (a, b) => a === 'N' || b === 'N' ? 0 : a === b && 'ACGT'.includes(a) ? 2
    : [...possible(a)].some(base => possible(b).includes(base)) ? 1 : -3;
  const best = (sequence, reference) => {
    const table = Array.from({ length: sequence.length + 1 }, () => new Array(reference.length + 1).fill(-Infinity));
    let highest = -Infinity;
    for (let i = 0; i <= sequence.length; i++) {
      for (let j = 0; j <= reference.length; j++) {
        let value = i === 0 || j === 0 ? 0 : Math.max(-10, table[i - 1][j - 1] + score(sequence[i - 1], reference[j - 1]));
        if (j) for (let k = 1; k <= i; k++) value = Math.max(value, table[i - k][j] - gap(k));
        if (i) for (let k = 1; k <= j; k++) value = Math.max(value, table[i][j - k] - gap(k));
        table[i][j] = value;
        if (i && j) highest = Math.max(highest, i === sequence.length || j === reference.length ? value : value - 10);
      }
    }
    return highest;
  };
  let checked = 0;
  for (let run = 0; run < 30; run++) {
    const reference = dna(80 + int(40));
    const bases = [...reference.slice(int(12), reference.length - int(12))];
    for (let edit = int(5); edit > 0; edit--) {
      const at = int(bases.length), kind = next();
      if (kind < .5) bases[at] = pick('ACGTRYSWKMN');
      else if (kind < .75) bases.splice(at, 1 + int(20));
      else bases.splice(at, 0, ...dna(1 + int(20)));
    }
    const sequence = dna(int(14)) + bases.join('') + dna(int(14));
    const comparison = compare(sequence, reference);
    if (!comparison) continue;
    const { rows, referenceSpan, sequenceSpan } = comparison;
    let total = 0;
    for (const row of [rows.reference, rows.sequence]) for (const [run] of row.matchAll(/-+/g)) total -= gap(run.length);
    [...rows.sequence].forEach((base, i) => { if (base !== '-' && rows.reference[i] !== '-') total += score(base, rows.reference[i]); });
    // An unmatched end costs 10 unless the sequence simply extends past the reference.
    const [start, end] = sequenceSpan, ends = [[start, referenceSpan[0]], [sequence.length - end, reference.length - referenceSpan[1]]];
    for (const [left, remaining] of ends) if (left && remaining) total -= 10;
    assert.equal(comparison.reversed, false);
    assert.equal(total, best(sequence, reference), `${sequence} against ${reference}`);
    checked++;
  }
  assert.ok(checked >= 24, `${checked} matches checked`);
});

test('large insertions and deletions stay single events', () => {
  const { dna } = random(8);
  const reference = dna(30_000);
  const added = `C${dna(398)}C`;
  const wide = compare(reference.slice(4000, 4300) + reference.slice(24_300, 24_500), reference);
  assert.deepEqual(wide.differences.map(({ type, reference: removed }) => [type, removed.length]), [['deletion', 20_000]]);
  const long = compare(reference.slice(4000, 4300) + added + reference.slice(4300, 4450), reference);
  assert.deepEqual(long.differences.map(({ type, observed }) => [type, observed.length]), [['insertion', 400]]);
});

test('bases outside the shared part are left out and are not reported as differences', () => {
  const { dna } = random(21);
  const reference = dna(400), before = dna(80), after = dna(60);
  const longer = compare(before + reference + after, reference);
  assert.deepEqual([longer.referenceSpan, longer.sequenceSpan, longer.differences], [[0, 400], [80, 480], []]);
  // Vector sequence beside the insert does not match the surrounding reference.
  const inside = compare(reverseComplement(before + reference.slice(100, 300) + after), reference);
  const [from, to] = inside.sequenceSpan;
  assert.ok(Math.abs(from - 60) <= 6 && Math.abs(to - 260) <= 6, `kept ${from}-${to}`);
  assert.ok(inside.differences.length <= 1);
});

test('unrelated, repetitive, and uncalled sequences do not match', () => {
  const { dna } = random(99);
  for (const letters of ['ACGT', 'AAAATTTTCG', 'GGGCCCAT', 'AAAAACGT']) {
    for (let run = 0; run < 10; run++) assert.equal(compare(dna(80 + 60 * run, letters), dna(300 + 900 * run, letters)), null);
  }
  // Long stretches of few bases align well by chance, so they need more than a good score.
  for (const letters of ['AT', 'AAAAAAAAATTTTTTTTTCG', 'CCCCGGGGAT']) {
    for (let run = 0; run < 12; run++) {
      const around = dna(600) + dna(700, letters) + dna(400) + dna(900, letters) + dna(500);
      assert.equal(compare(dna(150) + dna(300, letters) + dna(150), around), null, letters);
    }
  }
  for (const repeat of ['CA', 'A', 'GATA', 'TTAGGG']) {
    assert.equal(compare(dna(200) + repeat.repeat(25) + dna(200), dna(500) + repeat.repeat(25) + dna(500)), null, `shared ${repeat} repeat`);
  }
  for (const sequence of ['', 'N'.repeat(300), 'ACGTACGTAC']) assert.equal(compare(sequence, dna(1000)), null);
});

test('bases that agree less often than chance are no evidence', () => {
  const { pick } = random(7);
  const row = letters => [...'ACGTTGCAAGCTC', ...Array.from({ length: 320 }, () => pick(letters))];
  const reference = row('AC'), sequence = row('GT');
  assert.equal(reference.filter((base, i) => base === sequence[i]).length, 13);
  assert.equal(beatsChance({ reference, sequence }, 1), false);
  assert.equal(beatsChance({ reference, sequence: reference }, 1e9), true);
});

test('a sequence is found in the longest reference, and near-identical copies are flagged', () => {
  const { dna } = random(1);
  const reference = dna(MAX_REFERENCE_BASES);
  const sequence = reference.slice(700_000, 700_600);
  const found = compare(reverseComplement(sequence), reference);
  assert.deepEqual([found.reversed, found.referenceSpan, found.differences, found.repeated], [true, [700_000, 700_600], [], false]);
  const gene = dna(500), copy = gene.slice(0, 250) + other(gene[250]) + gene.slice(251);
  const twice = compare(gene, dna(300) + copy + dna(300) + gene + dna(300));
  assert.deepEqual([twice.repeated, twice.referenceSpan, twice.differences], [true, [1100, 1600], []]);
  assert.equal(compare(gene, dna(300) + gene + dna(300) + reverseComplement(copy)).repeated, true);
  assert.equal(compare(gene, dna(300) + gene + dna(300), true).repeated, false);
  // A short match is accepted if it is exact, also where most bases are A or T.
  const rich = dna(3000, 'AAAATTTTCG');
  assert.deepEqual(compare(rich.slice(1000, 1040), rich)?.referenceSpan, [1000, 1040]);
});

test('the bundled forward and reverse reads match each other on opposite strands', () => {
  const [forward, reverse] = ['fwd', 'rev'].map(name => {
    const { buffer, byteOffset, byteLength } = readFileSync(new URL(`../public/demo/${name}_control.ab1`, import.meta.url));
    const { bases, qual } = parseABIF(buffer.slice(byteOffset, byteOffset + byteLength));
    return bases.slice(...computeMottTrimWindow(qual, 0.05));
  });
  const comparison = compare(reverse, forward);
  assert.equal(comparison.reversed, true);
  assert.ok(comparison.identity.compared > 300 && comparison.identity.matches / comparison.identity.compared > 0.97, JSON.stringify(comparison.identity));
});
