import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

import {
  parseABIF,
  revcomp,
  alignColumns,
  placeReads,
  followAnalysis,
  computeMottTrimWindow,
  filterSecondaryPeaks,
  attachTraceViewer,
  resolveTracePosition,
  calculateTraceScale,
} from '../src/scripts/traceviewer.js';
import { readAssemblyAlignment, tracePlacement } from '../src/scripts/results.js';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const DEMO_DIR = path.resolve(__dirname, '../public/demo');

// Helper: builds a minimal valid ABIF binary buffer from synthetic tag entries.
function buildSyntheticAbif(tagSpecs) {
  const dirOffset = 64;
  const dirBytes = tagSpecs.length * 28;
  let heapOffset = dirOffset + dirBytes;
  const heapChunks = [];

  const prepared = tagSpecs.map((spec) => {
    const { tag, number, elemType, elemSize, bytes } = spec;
    const dataSize = bytes.length;
    const numElems = Math.floor(dataSize / elemSize);
    let dataOffset = 0;
    if (dataSize > 4) {
      dataOffset = heapOffset;
      heapChunks.push(bytes);
      heapOffset += dataSize;
    }
    return { tag, number, elemType, elemSize, numElems, dataSize, dataOffset, bytes };
  });

  const buf = new ArrayBuffer(heapOffset);
  const view = new DataView(buf);
  const u8 = new Uint8Array(buf);

  // 'ABIF' magic + version 101 + root tdir header
  u8.set([0x41, 0x42, 0x49, 0x46], 0);
  view.setUint16(4, 101);
  view.setUint32(18, prepared.length);
  view.setUint32(26, dirOffset);

  prepared.forEach((entry, idx) => {
    const p = dirOffset + idx * 28;
    for (let k = 0; k < 4; k++) {
      u8[p + k] = entry.tag.charCodeAt(k) || 0;
    }
    view.setUint32(p + 4, entry.number);
    view.setUint16(p + 8, entry.elemType);
    view.setUint16(p + 10, entry.elemSize);
    view.setUint32(p + 12, entry.numElems);
    view.setUint32(p + 16, entry.dataSize);
    if (entry.dataSize <= 4) {
      for (let k = 0; k < entry.bytes.length; k++) {
        u8[p + 20 + k] = entry.bytes[k];
      }
    } else {
      view.setUint32(p + 20, entry.dataOffset);
      u8.set(entry.bytes, entry.dataOffset);
    }
  });

  return buf;
}

function encodeInt16BE(values) {
  const buf = new ArrayBuffer(values.length * 2);
  const v = new DataView(buf);
  values.forEach((n, i) => v.setInt16(i * 2, n));
  return new Uint8Array(buf);
}

test('parseABIF parses bundled demo .ab1 files with numeric Phred scores', () => {
  const fwdBuf = fs.readFileSync(path.join(DEMO_DIR, 'fwd_control.ab1'));
  const revBuf = fs.readFileSync(path.join(DEMO_DIR, 'rev_control.ab1'));
  const fwd = parseABIF(fwdBuf.buffer.slice(fwdBuf.byteOffset, fwdBuf.byteOffset + fwdBuf.byteLength));
  const rev = parseABIF(revBuf.buffer.slice(revBuf.byteOffset, revBuf.byteOffset + revBuf.byteLength));

  assert.equal(fwd.bases.length, 399);
  assert.equal(rev.bases.length, 397);
  assert.ok(Array.isArray(fwd.qual), 'qual must be a numeric array, not a string');
  assert.equal(fwd.qual.length, 399);
  assert.equal(typeof fwd.qual[20], 'number');
  assert.equal(fwd.ploc.length, 399);
  assert.equal(fwd.positionsKnown, true);
  for (const ch of ['G', 'A', 'T', 'C']) {
    assert.ok(fwd.channels[ch].length > 1000, `channel ${ch} has trace samples`);
  }
});

test('a mismatched edited call table cannot supply exact base positions', () => {
  const text = (tag, number, value) => ({ tag, number, elemType: 2, elemSize: 1, bytes: new TextEncoder().encode(value) });
  const numbers = (tag, number, value) => ({ tag, number, elemType: 4, elemSize: 2, bytes: encodeInt16BE(value) });
  const input = [text('PBAS', 2, 'ACG'), text('PBAS', 1, 'AGG'), numbers('PLOC', 1, [1, 3, 6]),
    numbers('DATA', 9, new Array(12).fill(100))];
  const read = parseABIF(buildSyntheticAbif(input));
  assert.equal(read.positionsKnown, false);
  assert.equal(read.bases, 'ACG');
  assert.deepEqual(filterSecondaryPeaks(read, [{position: 2, percentage: 60, primary_base: 'C', secondary_base: 'G'}], 33), []);
  input[1] = text('PBAS', 1, 'ACG');
  assert.equal(parseABIF(buildSyntheticAbif(input)).positionsKnown, true);
  input[2] = numbers('PLOC', 1, [1, 1, 6]);
  const duplicate = parseABIF(buildSyntheticAbif(input));
  const candidates = [1, 2, 3].map(position => ({position, percentage: 60, primary_base: 'C', secondary_base: 'G'}));
  assert.deepEqual(filterSecondaryPeaks(duplicate, candidates, 33).map(peak => peak.position), [3]);
});

test('typical-peak scaling keeps normal peaks visible despite a tall outlier', () => {
  const heights = [98, 100, 102, 105, 10000];
  const balanced = calculateTraceScale(heights, 10000, 10000, 1, 'balanced');
  assert.ok(balanced.scale >= 105 && balanced.scale <= 250);
  assert.equal(balanced.clipped, true);
  const fitAll = calculateTraceScale(heights, 10000, 10000, 1, 'all');
  assert.ok(fitAll.scale > 10000);
  assert.equal(fitAll.clipped, false);
  assert.ok(calculateTraceScale(heights, 10000, 10000, 2, 'balanced').scale < balanced.scale);
  assert.equal(calculateTraceScale([], 200, 200, 1, 'balanced').clipped, false);
  assert.equal(calculateTraceScale([100], 100, 100, 1, 'balanced').clipped, false);
});

test('report trace coordinates map through the original read for either display orientation', () => {
  assert.deepEqual(resolveTracePosition(15, 100, false, false), { originalPosition: 15, displayIndex: 14 });
  assert.deepEqual(resolveTracePosition(15, 100, true, true), { originalPosition: 86, displayIndex: 14 });
  assert.deepEqual(resolveTracePosition(15, 100, true, false), { originalPosition: 86, displayIndex: 85 });
  assert.deepEqual(resolveTracePosition(15, 100, false, true), { originalPosition: 15, displayIndex: 85 });
  assert.deepEqual(resolveTracePosition(1, 100, true, true), { originalPosition: 100, displayIndex: 0 });
  assert.deepEqual(resolveTracePosition(100, 100, true, true), { originalPosition: 1, displayIndex: 99 });
  for (const position of [0, -1, 101, 1.5, null, 'inbetween 1-2']) assert.equal(resolveTracePosition(position, 100, true, true), null);
  assert.equal(resolveTracePosition(15, 100, null, true), null);
});

test('trace focusing preserves raw coordinates, accepts one-sided gaps and rejects unavailable bases', () => {
  const read = filename => {
    const buf = fs.readFileSync(path.join(DEMO_DIR, filename));
    return parseABIF(buf.buffer.slice(buf.byteOffset, buf.byteOffset + buf.byteLength));
  };
  const viewer = attachTraceViewer({});
  viewer.setData(read('fwd_control.ab1'), read('rev_control.ab1'), 'forward', 'reverse');
  assert.deepEqual(viewer.focusPositions({ forward: 15, reverse: 44 }, true), { forward: 15, reverse: 354 });
  assert.deepEqual(viewer.focusPositions({ forward: null, reverse: 34 }, true), { forward: null, reverse: 364 });
  assert.equal(viewer.focusPositions({ forward: 999, reverse: 44 }, true), null);
  assert.equal(viewer.focusPositions({ forward: 15, reverse: 44 }, null), null);
  viewer.clear();
  assert.equal(viewer.focusPositions({ forward: 15, reverse: 44 }, true), null);
});

test('parseABIF decodes inline FWO_1 != GATC and keeps PCON2 >= 32 numeric', () => {
  // Regression test for two critical ABIF bugs:
  // 1) Inline FWO_1 ('CTAG', 4 bytes at entryOffset + 20) must map DATA9->C, DATA10->T, DATA11->A, DATA12->G.
  // 2) PCON2 with all Q=45 (ASCII '-') must stay a number array, never decoded as text.
  const bases = 'ACGTACGT';
  const quals = new Uint8Array(8).fill(45); // ASCII 45 === '-' (printable!)
  const ploc = encodeInt16BE([5, 15, 25, 35, 45, 55, 65, 75]);
  const chC = encodeInt16BE(new Array(90).fill(111));
  const chT = encodeInt16BE(new Array(90).fill(222));
  const chA = encodeInt16BE(new Array(90).fill(333));
  const chG = encodeInt16BE(new Array(90).fill(444));

  const buf = buildSyntheticAbif([
    { tag: 'FWO_', number: 1, elemType: 2, elemSize: 1, bytes: new TextEncoder().encode('CTAG') },
    { tag: 'PBAS', number: 2, elemType: 2, elemSize: 1, bytes: new TextEncoder().encode(bases) },
    { tag: 'PCON', number: 2, elemType: 1, elemSize: 1, bytes: quals },
    { tag: 'PLOC', number: 2, elemType: 4, elemSize: 2, bytes: ploc },
    { tag: 'DATA', number: 9, elemType: 4, elemSize: 2, bytes: chC },
    { tag: 'DATA', number: 10, elemType: 4, elemSize: 2, bytes: chT },
    { tag: 'DATA', number: 11, elemType: 4, elemSize: 2, bytes: chA },
    { tag: 'DATA', number: 12, elemType: 4, elemSize: 2, bytes: chG },
  ]);

  const parsed = parseABIF(buf);
  assert.equal(parsed.fwo, 'CTAG');
  assert.equal(parsed.channels.C[0], 111);
  assert.equal(parsed.channels.T[0], 222);
  assert.equal(parsed.channels.A[0], 333);
  assert.equal(parsed.channels.G[0], 444);
  assert.ok(Array.isArray(parsed.qual));
  assert.deepEqual(parsed.qual, [45, 45, 45, 45, 45, 45, 45, 45]);
});

test('computeMottTrimWindow trims low-quality 5-prime and 3-prime tails identically to backend', () => {
  const quals = [
    ...new Array(8).fill(5),   // P(err) = 0.316 > 0.05 -> trimmed
    ...new Array(30).fill(40), // P(err) = 0.0001 < 0.05 -> kept
    ...new Array(7).fill(4),   // P(err) = 0.398 > 0.05 -> trimmed
  ];
  const [start, end] = computeMottTrimWindow(quals, 0.05);
  assert.equal(start, 8);
  assert.equal(end, 38);

  // All-low-quality safeguard returns full length
  const allBad = new Array(30).fill(2);
  assert.deepEqual(computeMottTrimWindow(allBad, 0.05), [0, 30]);
});

test('cached server peaks are filtered without accessing trace channels', () => {
  const raw = { bases: 'AAAAAA', get channels() { throw new Error('Must not rescreen'); } };
  const candidates = Array.from({length: 6}, (_, i) => ({position: i + 1, primary_base: 'A', secondary_base: 'G', percentage: 42, ratio: 42}));
  assert.deepEqual(filterSecondaryPeaks(raw, candidates, 33, false, [2,4]).map(p => p.position), [3,4]);
  assert.deepEqual(filterSecondaryPeaks(raw, candidates, 33, true, [2,4]).map(p => [p.primaryBase,p.secondaryBase]), [['T','C'],['T','C']]);
  assert.equal(filterSecondaryPeaks(raw, candidates, 50).length, 0);
  assert.equal(filterSecondaryPeaks(raw, candidates, 1).length, 6);
  assert.equal(filterSecondaryPeaks(raw, [{...candidates[0], percentage:33, ratio:32.999}], 33).length, 0);
});

// Repeatable random bases, optionally with a different share of A and T.
function randomBases(length, seed, letters = 'ACGT') {
  let state = seed, bases = '';
  for (let i = 0; i < length; i++) {
    state = Math.imul(state ^ (state >>> 15), 0x2c1b3c6d) + 0x9e3779b9 | 0;
    bases += letters[(state >>> 8) % letters.length];
  }
  return bases;
}

test('placeReads finds short overlaps in both orientations and rejects unrelated reads', () => {
  for (const letters of ['ACGT', 'AAAATTTTCG']) {
    const template = randomBases(1340, 11, letters);
    const forward = template.slice(0, 700), oriented = template.slice(640);
    // Bases before and after the analysis window must not disturb the alignment.
    const [before, after] = [randomBases(30, 5, letters), randomBases(250, 6, letters)];
    const read = bases => ({ bases: before + bases + after, window: [30, 730] });
    const f = read(forward);
    for (const [orientation, r] of [['revcomp', read(revcomp(oriented))], ['raw', read(oriented)]]) {
      const placed = placeReads(f.bases, r.bases, f.window, r.window);
      assert.equal(placed.orientation, orientation);
      const start = orientation === 'raw' ? 30 : 250;
      assert.equal(placed.columns.F[30 + 640], placed.columns.R[start]);
      assert.equal(placed.columns.F[30 + 699], placed.columns.R[start + 59]);
      for (const columns of [placed.columns.F, placed.columns.R]) {
        assert.equal(columns.length, 980);
        assert.ok(columns.every((column, i) => i === 0 || column > columns[i - 1]));
      }
      assert.equal(Math.min(placed.columns.F[0], placed.columns.R[0]), 0);
      assert.equal(placed.totalCols, Math.max(placed.columns.F.at(-1), placed.columns.R.at(-1)) + 1);
    }
    const unrelated = randomBases(700, 23, letters);
    assert.deepEqual(placeReads(forward, unrelated, [0, 700], [0, 700]), { orientation: 'no_overlap', columns: null });
  }
  // Uncalled bases can line up two reads whose called bases hardly ever agree.
  const [ac, gt] = ['AC', 'GT'].map((letters, i) => `ACGTTGCAAGCTC${randomBases(320, 3 + i, letters).replace(/./g, 'NN$&')}`);
  assert.deepEqual(placeReads(ac, revcomp(gt), [0, ac.length], [0, gt.length]), { orientation: 'no_overlap', columns: null });
  assert.deepEqual(placeReads('ACGT', '', [0, 4], [0, 0]), { orientation: 'too_long', columns: null });
});

test('after the analysis, the traces stand on the columns of its alignment', () => {
  const { summary, outputs } = JSON.parse(fs.readFileSync(new URL('./fixtures/demo-analysis.json', import.meta.url), 'utf8'));
  const [forward, reverse] = ['fwd_control.ab1', 'rev_control.ab1'].map(name => {
    const file = fs.readFileSync(path.join(DEMO_DIR, name));
    return parseABIF(file.buffer.slice(file.byteOffset, file.byteOffset + file.length)).bases;
  });
  const alignment = readAssemblyAlignment(summary, outputs), { trim_f: [startF, endF], trim_r: [startR, endR] } = summary;
  // Read the rows back from the columns, without the bases outside the analysis windows.
  const rowsOf = (orientation, model = alignment) => {
    const oriented = orientation === 'revcomp' ? revcomp(reverse) : reverse;
    const windowR = orientation === 'revcomp' ? [reverse.length - endR, reverse.length - startR] : [startR, endR];
    const { columns } = followAnalysis(forward, reverse, tracePlacement({ overlapPassed: true, alignment: { ...model, orientation } }));
    const origin = Math.min(columns.F[startF], columns.R[windowR[0]]);
    return [[forward, columns.F, [startF, endF]], [oriented, columns.R, windowR]].map(([bases, at, [start, end]]) => {
      const row = Array(model.full.length).fill('-');
      for (let i = start; i < end; i++) row[at[i] - origin] = bases[i];
      return row.join('');
    });
  };
  assert.equal(summary.orientation, 'revcomp');
  assert.deepEqual(rowsOf('revcomp'), [alignment.forward, alignment.reverse]);
  // A gap that the browser would place elsewhere stays where the analysis put it.
  const gap = alignment.reverse.indexOf('-', 100);
  const moved = { ...alignment, reverse: `${alignment.reverse.slice(0, gap - 30)}-${alignment.reverse.slice(gap - 30, gap)}${alignment.reverse.slice(gap + 1)}` };
  assert.notEqual(moved.reverse, alignment.reverse);
  assert.deepEqual(rowsOf('revcomp', moved), [moved.forward, moved.reverse]);

  // Only two orientations can be drawn, and only a validated overlap counts.
  assert.deepEqual(followAnalysis(forward, reverse, tracePlacement({ overlapPassed: true, alignment: { ...alignment, orientation: 'reverse' } })), { orientation: 'reverse', columns: null });
  for (const unusable of [{ overlapPassed: false, alignment }, { overlapPassed: true, alignment: null }, { overlapPassed: true, alignment: { ...alignment, trim_f: null } }]) {
    assert.equal(tracePlacement(unusable), null);
  }
});

test('alignColumns aligns semi-global overlap and attachTraceViewer handles Reverse-only preview', () => {
  const overlap = 'ACGTACGTACGTACGTACGTACGTACGTACGT';
  const fwdSeq = 'TTTTTT' + overlap;
  const revRcSeq = overlap + 'CCCCCC';
  const aln = alignColumns(fwdSeq, revRcSeq);
  assert.ok(aln);
  // Base 6 of fwdSeq aligns with base 0 of revRcSeq
  assert.equal(aln.colOfA[6], aln.colOfB[0]);

  function makeMockCanvas(width) {
    return {
      clientWidth: width,
      clientHeight: 190,
      width: width,
      height: 190,
      style: {},
      parentElement: { style: {}, parentElement: { style: {} } },
      addEventListener() {},
      getBoundingClientRect: () => ({ left: 0, width }),
      getContext: () => ({
        setTransform() {},
        clearRect() {},
        fillRect() {},
        strokeRect() {},
        fillText() {},
        measureText(text) { return { width: String(text).length * 6 }; },
        beginPath() {},
        rect() {},
        clip() {},
        moveTo() {},
        lineTo() {},
        closePath() {},
        fill() {},
        stroke() {},
        save() {},
        restore() {},
        setLineDash() {},
      }),
    };
  }

  // Simulate hidden Forward canvas (clientWidth = 0) with visible Reverse canvas (clientWidth = 640)
  const canvasF = makeMockCanvas(0);
  const canvasR = makeMockCanvas(640);
  const viewer = attachTraceViewer({ canvasF, canvasR });

  const sampleRead = {
    bases: revcomp(revRcSeq),
    ploc: Array.from({ length: revRcSeq.length }, (_, i) => i * 10 + 5),
    qual: new Array(revRcSeq.length).fill(40),
    channels: {
      A: new Array(500).fill(100),
      C: new Array(500).fill(100),
      G: new Array(500).fill(100),
      T: new Array(500).fill(100),
    },
    fwo: 'GATC',
  };

  const origBases = sampleRead.bases;
  const statsSolo = viewer.setData(null, sampleRead, '', 'rev.ab1');
  assert.equal(statsSolo.revComplemented, false);
  // Caller's read object must not be mutated
  assert.equal(sampleRead.bases, origBases);
});

test('outlier notice is determined on load and is not refreshed during panning', () => {
  const listeners = {};
  const scrollbar = { clientWidth: 600, scrollLeft: 0, firstElementChild: { style: {} }, addEventListener(event, handler) { listeners[event] = handler; } };
  let hidden = true, writes = 0;
  const note = { get hidden() { return hidden; }, set hidden(value) { hidden = value; writes++; } };
  const signal = new Array(210).fill(0);
  const ploc = Array.from({ length: 20 }, (_, i) => 5 + i * 10);
  for (const sample of ploc) signal[sample] = 100;
  signal[ploc[10]] = 10000;
  const read = { bases: 'A'.repeat(20), ploc, qual: new Array(20).fill(40), channels: { A: signal } };
  const viewer = attachTraceViewer({ scrollBar: scrollbar, scaleNote: note });
  viewer.setData(read, null);
  assert.equal(note.hidden, false);
  const writesAfterLoad = writes;
  for (let i = 0; i < 10; i++) { scrollbar.scrollLeft = i * 20; listeners.scroll(); }
  assert.equal(note.hidden, false);
  assert.equal(writes, writesAfterLoad);
  const clean = { ...read, channels: { A: signal.map(value => Math.min(value, 100)) } };
  viewer.setData(clean, null);
  assert.equal(note.hidden, true);
  viewer.setData(read, null);
  viewer.clear();
  assert.equal(note.hidden, true);
});
