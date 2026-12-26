// Client-side ABIF parser + Benchling-style stacked chromatogram viewer.
// Forward and reverse traces are oriented and aligned (semi-global
// Needleman-Wunsch) so both render in a shared column space, with per-base
// Phred quality bars, live Mott trim shading, secondary-peak markers,
// an amplitude slider — mirroring the
// tags the backend pipeline reads (DATA9-12, PLOC2, PBAS2, FWO_1, PCON2).
import { beatsChance } from './reference.js';

const CHANNEL_COLORS = { A: '#16a34a', C: '#2563eb', G: '#111827', T: '#dc2626' };
const QUAL_COLORS = { good: '#16a34a', mid: '#eab308', bad: '#dc2626' };
const COMPLEMENT = { A: 'T', T: 'A', G: 'C', C: 'G', N: 'N' };
const MAX_ALIGN_CELLS = 4_000_000;
// The analysis uses the same scores, so the preview rarely differs from its alignment.
const MATCH = 2, MISMATCH = -2, GAP_OPEN = 8, GAP_EXTEND = 1;
const MIN_QUALITY_SPACING_PX = 18;

export function revcomp(s) {
  let out = '';
  for (let i = s.length - 1; i >= 0; i--) {
    const ch = s[i].toUpperCase();
    out += COMPLEMENT[ch] || 'N';
  }
  return out;
}

export function parseABIF(buffer) {
  if (!buffer || buffer.byteLength < 34) {
    throw new Error('Not an ABIF file (truncated header)');
  }
  const view = new DataView(buffer);
  const magic = String.fromCharCode(
    view.getUint8(0), view.getUint8(1), view.getUint8(2), view.getUint8(3)
  );
  if (magic !== 'ABIF') throw new Error('Not an ABIF file');

  const dirCount = view.getUint32(18);
  const dirOffset = view.getUint32(26);

  const entries = new Map();
  for (let i = 0; i < dirCount; i++) {
    const p = dirOffset + i * 28;
    if (p < 0 || p + 28 > buffer.byteLength) break;
    const tag = String.fromCharCode(...new Uint8Array(buffer, p, 4)).replace(/\0/g, '');
    const number = view.getUint32(p + 4);
    entries.set(tag + number, {
      entryOffset: p,
      elemType: view.getUint16(p + 8),
      elemSize: view.getUint16(p + 10),
      numElems: view.getUint32(p + 12),
      dataSize: view.getUint32(p + 16),
      dataOffset: view.getUint32(p + 20),
    });
  }

  function resolveBaseOffset(e) {
    // ABIF spec: payloads <= 4 bytes are stored inline inside the directory
    // entry's 4-byte dataOffset field at entryOffset + 20.
    return e.dataSize <= 4 ? e.entryOffset + 20 : e.dataOffset;
  }

  function readText(tag, number = 1) {
    const e = entries.get(tag + number);
    if (!e || e.elemSize !== 1 || e.numElems === 0) return null;
    const inline = e.dataSize <= 4;
    const base = resolveBaseOffset(e);
    const limit = inline ? Math.min(e.numElems, 4) : e.numElems;
    let startIdx = 0;
    let count = limit;
    // ABIF pString (elemType 18) prefixes length at byte 0
    if (e.elemType === 18 && limit >= 1 && base < buffer.byteLength) {
      const pLen = view.getUint8(base);
      startIdx = 1;
      count = Math.min(limit, 1 + pLen);
    }
    const chars = [];
    for (let i = startIdx; i < count; i++) {
      const p = base + i;
      if (p < 0 || p >= buffer.byteLength) break;
      chars.push(String.fromCharCode(view.getUint8(p)));
    }
    return chars.join('').replace(/\0+$/, '');
  }

  function readNumbers(tag, number = 1) {
    const e = entries.get(tag + number);
    if (!e || e.elemSize <= 0) return null;
    const { elemType, elemSize, numElems, dataSize } = e;
    const inline = dataSize <= 4;
    const base = resolveBaseOffset(e);
    const out = [];
    for (let i = 0; i < numElems; i++) {
      if (inline && (i + 1) * elemSize > 4) break;
      const p = base + i * elemSize;
      if (p < 0 || p + elemSize > buffer.byteLength) break;
      if (elemType === 7 && elemSize === 4) {
        out.push(view.getFloat32(p));
      } else {
        switch (elemSize) {
          case 1: out.push(view.getUint8(p)); break;
          case 2: out.push(elemType === 3 ? view.getUint16(p) : view.getInt16(p)); break;
          case 4: out.push(elemType === 5 ? view.getUint32(p) : view.getInt32(p)); break;
          default: return null;
        }
      }
    }
    return out;
  }

  const basecalls = readText('PBAS', 2)?.toUpperCase();
  const edited = readText('PBAS', 1)?.toUpperCase();
  const bases = basecalls || edited || '';
  const rawFwo = (readText('FWO_', 1) || readText('FWO', 1) || 'GATC')
    .toUpperCase()
    .replace(/[^GATC]/g, '');
  const fwo = (rawFwo.length >= 4 && new Set(rawFwo.slice(0, 4)).size === 4)
    ? rawFwo.slice(0, 4)
    : 'GATC';

  const rawPloc = (basecalls ? readNumbers('PLOC', 2) : null)
    || (edited === bases ? readNumbers('PLOC', 1) : null) || [];
  const rawQual = readNumbers('PCON', 2) || readNumbers('PCON', 1) || readNumbers('PQU1', 1) || null;

  const rawChannels = {};
  let sampleCount = 0;
  for (let i = 0; i < 4; i++) {
    const data = readNumbers('DATA', 9 + i);
    if (data && data.length > 0) {
      rawChannels[fwo[i]] = data;
      if (data.length > sampleCount) sampleCount = data.length;
    }
  }

  if (!bases.length || sampleCount === 0 || !Object.keys(rawChannels).length) {
    throw new Error('ABIF file is missing base-call or trace data');
  }

  const channels = {};
  for (const b of ['G', 'A', 'T', 'C']) {
    channels[b] = rawChannels[b] || new Array(sampleCount).fill(0);
  }

  const positionsKnown = rawPloc.length === bases.length && rawPloc.every((position, i) =>
    Number.isSafeInteger(position) && position >= 0 && position < sampleCount && (i === 0 || position >= rawPloc[i - 1]));
  // Keep the raw trace browsable when exact base-to-signal locations are missing.
  const ploc = positionsKnown ? rawPloc : Array.from({ length: bases.length }, (_, i) =>
    Math.round(((i + 0.5) / bases.length) * (sampleCount - 1)));

  let qual = null;
  if (rawQual && rawQual.length > 0) {
    qual = new Array(bases.length);
    for (let i = 0; i < bases.length; i++) {
      qual[i] = i < rawQual.length ? rawQual[i] : 0;
    }
  }

  return { bases, channels, ploc, qual, fwo, positionsKnown };
}

// Kadane Mott quality trimming window [start, end) in read coordinates —
// exact match to backend sangeranalyst.py:abi_trim.
export function computeMottTrimWindow(qual, cutoff = 0.1) {
  if (!qual || qual.length === 0) return [0, 0];
  const n = qual.length;
  if (n <= 20) return [0, n];
  const c = Number(cutoff);
  if (!Number.isFinite(c) || c <= 0) return [0, n];

  let bestSum = 0, bestStart = 0, bestEnd = 0;
  let cur = 0, curStart = 0;
  for (let i = 0; i < n; i++) {
    const s = c - Math.pow(10, qual[i] / -10.0);
    cur += s;
    if (cur <= 0) {
      cur = 0;
      curStart = i + 1;
    } else if (cur > bestSum) {
      bestSum = cur;
      bestStart = curStart;
      bestEnd = i + 1;
    }
  }
  if (bestEnd - bestStart < 5) return [0, n];
  return [bestStart, bestEnd];
}

function isMeasuredPosition(read, index) {
  if (read.positionsKnown === false) return false;
  const locations = read.ploc;
  return !locations || (locations[index] !== locations[index - 1] && locations[index] !== locations[index + 1]);
}

// Filtering cached server candidates never reads or screens trace channels.
export function filterSecondaryPeaks(rawRead, candidates, thresholdPct, complementBases = false, trimWindow = null) {
  if (!rawRead || rawRead.positionsKnown === false || !Array.isArray(candidates)) return [];
  const start = trimWindow?.[0] ?? 0;
  const end = trimWindow?.[1] ?? rawRead.bases.length;
  return candidates.filter(peak => Number.isInteger(peak.position)
    && peak.position > start && peak.position <= end
    && isMeasuredPosition(rawRead, peak.position - 1)
    && Number.isFinite(peak.ratio ?? peak.percentage)
    && (peak.ratio ?? peak.percentage) >= thresholdPct).map(peak => ({
      rawIndex: peak.position - 1, position: peak.position,
      primaryBase: complementBases ? (COMPLEMENT[peak.primary_base] || peak.primary_base) : peak.primary_base,
      secondaryBase: complementBases ? (COMPLEMENT[peak.secondary_base] || peak.secondary_base) : peak.secondary_base,
      percentage: peak.percentage,
    }));
}

/**
 * Align two sequences with affine gaps and free ends. Cheaper gaps would prefer a
 * long chance alignment to a short true overlap.
 */
export function alignColumns(a, b) {
  const n = a.length, m = b.length;
  if (n === 0 || m === 0 || n * m > MAX_ALIGN_CELLS) return null;
  const width = m + 1;
  const best = new Int32Array(width); // Scores of the previous row, replaced from left to right.
  const gapInB = new Int32Array(width).fill(-GAP_OPEN);
  const trace = new Uint8Array((n + 1) * width); // Bits 0-1: best move. Bits 2 and 3: that gap continues.
  let end = { score: 0, i: n, j: 0 };
  for (let i = 1; i <= n; i++) {
    const row = i * width, base = a.charCodeAt(i - 1);
    let diagonal = 0, left = 0, gapInA = -GAP_OPEN;
    for (let j = 1; j <= m; j++) {
      const up = best[j];
      let flags = 0;
      if (gapInB[j] - GAP_EXTEND >= up - GAP_OPEN) { gapInB[j] -= GAP_EXTEND; flags = 4; } else gapInB[j] = up - GAP_OPEN;
      if (gapInA - GAP_EXTEND >= left - GAP_OPEN) { gapInA -= GAP_EXTEND; flags |= 8; } else gapInA = left - GAP_OPEN;
      let score = diagonal + (base === b.charCodeAt(j - 1) ? MATCH : MISMATCH), move = 1;
      if (gapInB[j] > score) { score = gapInB[j]; move = 2; }
      if (gapInA > score) { score = gapInA; move = 3; }
      trace[row + j] = flags | move;
      diagonal = up;
      best[j] = left = score;
      if ((i === n || j === m) && score > end.score) end = { score, i, j };
    }
  }

  // Walk back from the end of the overlap, counting columns down from zero.
  const colOfA = new Int32Array(n), colOfB = new Int32Array(m);
  let { i, j } = end, column = 0, openGap = 0;
  while (i > 0 || j > 0) {
    const cell = i === 0 ? 3 : j === 0 ? 2 : trace[i * width + j];
    const move = openGap || cell & 3;
    column--;
    if (move !== 3) colOfA[--i] = column;
    if (move !== 2) colOfB[--j] = column;
    openGap = (move === 2 && cell & 4) || (move === 3 && cell & 8) ? move : 0;
  }
  const length = -column;
  const place = (columns, stop) => columns.map((value, at) => length + (at < stop ? value : at - stop));
  return {
    colOfA: place(colOfA, end.i), colOfB: place(colOfB, end.j),
    totalCols: length + Math.max(n - end.i, m - end.j), score: end.score,
  };
}

// The overlap of two aligned sequences as gapped rows, without their overhangs.
function overlapRows(a, colOfA, b, colOfB) {
  const start = Math.max(colOfA[0], colOfB[0]), end = Math.min(colOfA.at(-1), colOfB.at(-1));
  const row = (bases, columns) => {
    const cells = Array(Math.max(0, end - start + 1)).fill('-');
    for (const [i, base] of [...bases].entries()) {
      if (columns[i] >= start && columns[i] <= end) cells[columns[i] - start] = base;
    }
    return cells;
  };
  return { reference: row(a, colOfA), sequence: row(b, colOfB) };
}

// Columns of a whole read from the columns of its bases from `start` on. Beyond them, it continues without gaps.
const extend = (columns, start, length) => Array.from({ length }, (_, i) => {
  const at = Math.min(Math.max(i - start, 0), columns.length - 1);
  return columns[at] + i - start - at;
});

function onSharedColumns(orientation, F, R) {
  const first = Math.min(F[0], R[0]);
  return {
    orientation, columns: { F: F.map(column => column - first), R: R.map(column => column - first) },
    totalCols: Math.max(F.at(-1), R.at(-1)) - first + 1,
  };
}

/**
 * Place two reads like the analysis did. `columns` holds the .ab1 base numbers of both reads for
 * every column of its alignment. The result has no columns for a reverse read that is only
 * reversed or only complemented, because the viewer cannot draw it.
 */
export function followAnalysis(forward, reverse, { orientation, columns }) {
  if (!['raw', 'revcomp'].includes(orientation)) return { orientation, columns: null };
  const [F, R] = [forward, reverse].map((bases, side) => {
    const reversed = side === 1 && orientation === 'revcomp', known = [];
    let start = null;
    for (const [column, positions] of columns.entries()) {
      if (positions[side] === null) continue;
      const index = reversed ? bases.length - positions[side] : positions[side] - 1;
      start ??= index;
      known[index - start] = column;
    }
    return extend(known, start, bases.length);
  });
  return onSharedColumns(orientation, F, R);
}

/**
 * Preview how two reads overlap: align their analysis windows and let the score decide whether
 * the reverse read needs reverse-complementing. Columns are null when the overlap could be chance.
 */
export function placeReads(forward, reverse, windowF, windowR) {
  const size = reverse.length, analyzed = forward.slice(...windowF);
  const candidates = [true, false].map(reversed => {
    const start = reversed ? size - windowR[1] : windowR[0];
    const bases = (reversed ? revcomp(reverse) : reverse).slice(start, start + windowR[1] - windowR[0]);
    return { reversed, start, bases, aligned: alignColumns(analyzed, bases) };
  });
  if (candidates.some(({ aligned }) => !aligned)) return { orientation: 'too_long', columns: null };
  const match = candidates.sort((x, y) => y.aligned.score - x.aligned.score)
    .find(({ bases, aligned }) => beatsChance(overlapRows(analyzed, aligned.colOfA, bases, aligned.colOfB), 2 * analyzed.length * bases.length));
  if (!match) return { orientation: 'no_overlap', columns: null };
  return onSharedColumns(match.reversed ? 'revcomp' : 'raw',
    extend(match.aligned.colOfA, windowF[0], forward.length), extend(match.aligned.colOfB, match.start, size));
}

// Piecewise-linear sample<->column mapping through per-base anchors.
function makeColToSample(ploc, colOf) {
  if (!ploc || ploc.length === 0) return () => 0;
  if (ploc.length === 1) {
    const c0 = colOf[0] ?? 0;
    const s0 = ploc[0] ?? 0;
    return (col) => s0 + (col - c0) * 12;
  }
  const anchors = ploc.map((s, i) => [colOf[i] ?? i, s]);
  return function (col) {
    if (col <= anchors[0][0]) {
      const [c0, s0] = anchors[0], [c1, s1] = anchors[1];
      return s0 + (col - c0) * (s1 - s0) / (c1 - c0 || 1);
    }
    const last = anchors.length - 1;
    if (col >= anchors[last][0]) {
      const [c0, s0] = anchors[last - 1], [c1, s1] = anchors[last];
      return s1 + (col - c1) * (s1 - s0) / (c1 - c0 || 1);
    }
    let lo = 0, hi = last;
    while (hi - lo > 1) {
      const mid = (lo + hi) >> 1;
      if (anchors[mid][0] <= col) lo = mid; else hi = mid;
    }
    const [c0, s0] = anchors[lo], [c1, s1] = anchors[hi];
    return s0 + (col - c0) * (s1 - s0) / (c1 - c0 || 1);
  };
}

function computeScaleMax(channels) {
  let maximum = 0;
  for (const values of Object.values(channels)) {
    if (!values || !values.length) continue;
    for (const value of values) maximum = Math.max(maximum, value);
  }
  // Fit the highest recorded peak at the default height so real signal is not
  // hidden above the chart. The peak-height control can still zoom vertically.
  return Math.max(maximum, 10);
}

// Keep all channels on the same linear scale within a read. The balanced mode
// uses typical called peaks, so a single outlier does not flatten its neighbors.
export function calculateTraceScale(heights, visibleMax, fullMax, amplitude, mode) {
  const usable = heights.filter(value => Number.isFinite(value) && value > 0).sort((a, b) => a - b);
  const magnification = Number.isFinite(amplitude) && amplitude > 0 ? amplitude : 1;
  const typical = usable.length >= 2 ? usable[Math.floor((usable.length - 1) * 0.75)] * 1.8 : visibleMax * 1.05;
  const scale = mode === 'all'
    ? Math.max(fullMax / magnification, visibleMax * 1.05, 1)
    : Math.max(typical / magnification, 1);
  return { scale, clipped: visibleMax > scale };
}

function qualColor(q) {
  return q >= 40 ? QUAL_COLORS.good : q >= 20 ? QUAL_COLORS.mid : QUAL_COLORS.bad;
}

// Translate a one-based report coordinate through the original ABIF read to
// the displayed orientation. Server and browser orientation can differ.
export function resolveTracePosition(position, length, reportComplemented, displayComplemented) {
  if (!Number.isSafeInteger(position) || position < 1 || position > length || typeof reportComplemented !== 'boolean') return null;
  const originalPosition = reportComplemented ? length - position + 1 : position;
  const displayIndex = displayComplemented ? length - originalPosition : originalPosition - 1;
  return { originalPosition, displayIndex };
}

function createReadRenderer(canvas) {
  const trimEdges = [...(canvas?.parentElement?.querySelectorAll?.('[data-trim-edge]') ?? [])];
  let read = null;
  let amp = 1;
  let colOf = null;
  let colToSample = () => 0;
  let sampleCount = 1;
  let scaleMax = 10;
  let scaleMode = 'balanced';
  let baseHeights = [];

  function setRead(r) {
    read = r;
    if (!r) {
      colOf = null;
      colToSample = () => 0;
      sampleCount = 1;
      scaleMax = 10;
      baseHeights = [];
      for (const edge of trimEdges) edge.hidden = true;
      return false;
    }
    colOf = r.colOf || r.ploc.map((_, i) => i);
    colToSample = makeColToSample(r.ploc, colOf);
    const firstChan = r.channels.A || r.channels.C || r.channels.G || r.channels.T || [];
    sampleCount = Math.max(1, firstChan.length);
    scaleMax = computeScaleMax(r.channels);
    const channels = Object.values(r.channels);
    baseHeights = r.ploc.map(sample => {
      let height = 0;
      for (const values of channels) height = Math.max(height, values?.[sample] || 0);
      return height;
    });
    return calculateTraceScale(baseHeights, scaleMax, scaleMax, 1, 'balanced').clipped;
  }

  function setAmplitude(v) { amp = v; }
  function setScaleMode(mode) { scaleMode = mode === 'all' ? 'all' : 'balanced'; }

  function trimBoundary(window, side) {
    return side === 'start' ? colOf[window[0]] - 0.5 : colOf[window[1] - 1] + 0.5;
  }

  function draw(view) {
    if (!read || !canvas) return;
    const dpr = (typeof window !== 'undefined' && window.devicePixelRatio) || 1;
    const w = canvas.clientWidth, h = canvas.clientHeight;
    if (w <= 0 || h <= 0) return;
    canvas.width = w * dpr;
    canvas.height = h * dpr;
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    const painted = paint(ctx, w, h, view);

    const trimWin = view.trimPreview ?? read.trimWindow;
    for (const edge of trimEdges) {
      const side = edge.dataset.trimEdge;
      const x = trimWin ? (trimBoundary(trimWin, side) - view.col) / view.colsPerPx : NaN;
      edge.hidden = !view.trimEditable || !Number.isFinite(x) || ((x < 0 || x > w) && view.activeTrimEdge !== side);
      if (!edge.hidden) edge.style.left = `${Math.max(0, Math.min(w, x))}px`;
    }
    return painted;
  }

  // Draw the visible part of the read into a w × h area of any canvas context.
  function paint(ctx, w, h, view) {
    const sampleAt = (col) => {
      const s = colToSample(col);
      return s >= 0 && s <= sampleCount - 1 ? s : null;
    };

    const padBottom = 34;
    const posH = 12;
    // Leave space for both quality values and the secondary-peak label.
    const padTop = posH + (read.qual ? 22 : 6) + 14;
    const plotH = h - padBottom - padTop;
    const baseline = h - padBottom;
    const spacing = 1 / view.colsPerPx;

    // 2. Shade the bases outside the active analysis window.
    const trimWin = view.trimPreview ?? read.trimWindow;
    const boundaryX = side => (trimBoundary(trimWin, side) - view.col) / view.colsPerPx;
    if (trimWin && read.bases.length > 0) {
      const [tStart, tEnd] = trimWin;
      const left = boundaryX('start');
      const right = boundaryX('end');
      ctx.save();
      if (view.trimPreview) {
        const startX = Math.max(0, left), endX = Math.min(w, right);
        if (startX < endX) {
          ctx.fillStyle = 'rgba(0, 123, 255, 0.14)';
          ctx.fillRect(startX, posH, endX - startX, h - posH);
        }
      }
      ctx.fillStyle = 'rgba(100, 116, 139, 0.14)';
      if (tStart > 0 && left > 0) ctx.fillRect(0, posH, Math.min(w, left), h - posH);
      if (tEnd < read.bases.length && right < w) {
        const x = Math.max(0, right);
        ctx.fillRect(x, posH, w - x, h - posH);
      }
      if (!view.trimEditable) {
        ctx.strokeStyle = 'rgba(71, 85, 105, 0.65)';
        ctx.setLineDash([4, 3]);
        ctx.lineWidth = 1.2;
        for (const x of [tStart > 0 ? left : -1, tEnd < read.bases.length ? right : -1]) {
          if (x < 0 || x > w) continue;
          ctx.beginPath();
          ctx.moveTo(x, posH);
          ctx.lineTo(x, h);
          ctx.stroke();
        }
      }
      ctx.restore();
    }

    // 3. Position ruler: one-based .ab1 positions of this read, as in links and reports
    const steps = [5, 10, 20, 25, 50, 100, 200, 250, 500, 1000];
    const step = view.trimOpen && spacing >= 32 ? 1 : steps.find(s => s * spacing >= 60) || 2000;
    ctx.font = '9px monospace';
    ctx.textAlign = 'center';
    const drawTick = pos => {
      const col = colOf[read.rawOrderReversed ? read.bases.length - pos : pos - 1];
      const px = (col - view.col) / view.colsPerPx;
      if (px < 0 || px > w) return;
      const halfLabel = ctx.measureText(String(pos)).width / 2;
      if (px < halfLabel || px > w - halfLabel) return;
      ctx.fillStyle = '#4b5563';
      ctx.fillRect(px - 0.5, 0, 1, 4);
      ctx.fillText(String(pos), px, 11);
    };
    if (step > 1 && (step - 1) * spacing >= 28) drawTick(1);
    for (let pos = step; pos <= read.bases.length; pos += step) drawTick(pos);

    // 4. Quality strip: colored bar per base, Q number when zoomed in, plus
    //    amber secondary-peak diamond markers above the bar.
    if (read.qual) {
      const showQNums = spacing >= MIN_QUALITY_SPACING_PX;
      if (showQNums) ctx.font = '600 11px monospace';
      for (let i = 0; i < read.bases.length; i++) {
        const col = colOf[i];
        const px = (col - view.col) / view.colsPerPx;
        if (px < -4 || px > w + 4) continue;
        const c = qualColor(read.qual[i]);
        ctx.fillStyle = c;
        ctx.fillRect(px - 1.5, posH + 13, 3, 7);
        if (showQNums) {
          const label = String(read.qual[i]);
          const halfLabel = ctx.measureText(label).width / 2;
          if (px < halfLabel || px > w - halfLabel) continue;
          ctx.fillStyle = '#26374a';
          ctx.fillText(label, px, posH + 10);
        }
      }
    }

    if (read.secPeakByIdx && read.secPeakByIdx.size > 0) {
      for (const [idx, sp] of read.secPeakByIdx.entries()) {
        const col = colOf[idx];
        const px = (col - view.col) / view.colsPerPx;
        if (px < 4 || px > w - 4) continue;
        const dy = posH + (read.qual ? 30 : 14);
        ctx.fillStyle = '#d97706';
        ctx.beginPath();
        ctx.moveTo(px, dy - 3.5);
        ctx.lineTo(px + 3.5, dy);
        ctx.lineTo(px, dy + 3.5);
        ctx.lineTo(px - 3.5, dy);
        ctx.closePath();
        ctx.fill();
      }
    }

    // 5. Traces
    // Estimate a common linear scale from called bases in this view; report
    // tall peaks that exceed it so their full height can still be inspected.
    const sampleStart = colToSample(view.col);
    const sampleEnd = colToSample(view.col + w * view.colsPerPx);
    const from = Math.max(0, Math.floor(Math.min(sampleStart, sampleEnd)));
    const to = Math.min(sampleCount - 1, Math.ceil(Math.max(sampleStart, sampleEnd)));
    let visibleMax = 0;
    for (const values of Object.values(read.channels)) {
      if (!values?.length) continue;
      for (let i = from; i <= to && i < values.length; i++) visibleMax = Math.max(visibleMax, values[i]);
    }
    const heights = [];
    const lastCol = view.col + w * view.colsPerPx;
    for (let i = 0; i < read.bases.length; i++) {
      if (colOf[i] < view.col || colOf[i] > lastCol) continue;
      const height = baseHeights[i];
      if (height > 0) heights.push(height);
    }
    const { scale: displayScale, clipped } = calculateTraceScale(heights, visibleMax, scaleMax, amp, scaleMode);
    const overflow = new Uint8Array(w + 1);
    ctx.save();
    ctx.beginPath();
    ctx.rect(0, padTop, w, plotH + 1);
    ctx.clip();
    ctx.lineWidth = 1.4;
    for (const [base, values] of Object.entries(read.channels)) {
      if (!values || !values.length) continue;
      ctx.strokeStyle = CHANNEL_COLORS[base] || '#888';
      ctx.beginPath();
      let started = false;
      for (let px = 0; px <= w; px++) {
        const col = view.col + px * view.colsPerPx;
        const s = sampleAt(col);
        if (s === null) { started = false; continue; }
        const s0 = Math.floor(s), s1 = Math.min(s0 + 1, sampleCount - 1);
        const v = values[s0] + (values[s1] - values[s0]) * (s - s0);
        if (v > displayScale) overflow[px] = 1;
        const y = baseline - (v / displayScale) * plotH;
        if (!started) { ctx.moveTo(px, y); started = true; } else { ctx.lineTo(px, y); }
      }
      ctx.stroke();
    }
    ctx.restore();
    if (clipped) {
      ctx.font = '700 10px sans-serif';
      ctx.textAlign = 'center';
      ctx.fillStyle = '#a15c07';
      let start = -1;
      for (let px = 0; px <= w + 1; px++) {
        if (overflow[px] && start < 0) start = px;
        if (!overflow[px] && start >= 0) {
          const center = (start + px - 1) / 2;
          if (center >= 5 && center <= w - 5) ctx.fillText('▲', center, padTop + 9);
          start = -1;
        }
      }
    }

    // 6. Base labels, muted outside the retained read window
    if (spacing >= 9) {
      ctx.font = '700 11px monospace';
      ctx.textAlign = 'center';
      const [tStart, tEnd] = trimWin || [0, read.bases.length];
      for (let i = 0; i < read.bases.length; i++) {
        const col = colOf[i];
        const px = (col - view.col) / view.colsPerPx;
        const halfLabel = ctx.measureText(read.bases[i]).width / 2;
        if (px < halfLabel || px > w - halfLabel) continue;
        const trimmed = i < tStart || i >= tEnd;
        ctx.globalAlpha = trimmed ? 0.42 : 1;
        ctx.fillStyle = CHANNEL_COLORS[read.bases[i]] || '#888';
        ctx.fillText(read.bases[i], px, h - 20);
        const secondary = read.secPeakByIdx?.get(i);
        if (secondary) {
          ctx.globalAlpha = 1;
          ctx.fillStyle = CHANNEL_COLORS[secondary.secondaryBase] || '#92400e';
          ctx.fillText(secondary.secondaryBase, px, h - 5);
        }
      }
      ctx.globalAlpha = 1;
    }
    if (Number.isInteger(read.selectedIndex)) {
      const px = (colOf[read.selectedIndex] - view.col) / view.colsPerPx;
      const bandWidth = Math.max(10, Math.min(spacing, 24));
      ctx.fillStyle = 'rgba(7, 91, 189, 0.08)';
      ctx.fillRect(px - bandWidth / 2, 0, bandWidth, h);
      ctx.strokeStyle = '#075bbd';
      ctx.lineWidth = 1.5;
      ctx.strokeRect(px - bandWidth / 2, 1, bandWidth, h - 2);
    }
    return { clipped };
  }

  function peakAt(x, y, view) {
    if (!read?.secPeakByIdx || Math.abs(y - (12 + (read.qual ? 30 : 14))) > 7) return null;
    let nearest = null;
    let distance = Math.min(9, Math.max(4, 0.5 / view.colsPerPx));
    for (const [index, peak] of read.secPeakByIdx) {
      const px = (colOf[index] - view.col) / view.colsPerPx;
      const candidate = Math.abs(px - x);
      if (candidate <= distance) { nearest = peak; distance = candidate; }
    }
    return nearest;
  }

  function baseAtColumn(column) {
    if (!colOf?.length) return null;
    // Each base owns the columns closer to it than to its neighbors.
    let lo = 0, hi = colOf.length - 1;
    while (lo < hi) {
      const mid = (lo + hi) >> 1;
      if (column < (colOf[mid] + colOf[mid + 1]) / 2) hi = mid;
      else lo = mid + 1;
    }
    return lo;
  }

  return { draw, paint, peakAt, baseAtColumn, trimEdges, trimBoundary, setAmplitude, setScaleMode, setRead };
}

function cloneRawRead(r) {
  if (!r) return null;
  return {
    bases: r.bases,
    channels: { ...r.channels },
    ploc: [...r.ploc],
    qual: r.qual ? [...r.qual] : null,
    fwo: r.fwo,
    positionsKnown: r.positionsKnown,
  };
}

export function attachTraceViewer({
  canvasF,
  canvasR,
  metaEl,
  zoomInBtn,
  zoomOutBtn,
  resetBtn,
  ampSlider,
  scrollBar,
  scaleSelect,
  scaleNote,
  onPeaksChanged,
  onPeakSelected,
  onTrimResized,
}) {
  let rawReads = { F: null, R: null };
  let peakCandidates = { F: [], R: [] };
  let reads = { F: null, R: null };
  let orientation = 'single';
  let revComplemented = false;
  let placedWindows = ''; // analysis windows behind the current placement
  let mottCutoff = 0.1;
  let trimWindows = {};
  let secPeakThreshold = 33;
  let totalCols = 0;
  const PX_PER_COL = 20;
  const EDGE_PADDING_COLS = 1;
  const view = { col: 0, colsPerPx: 1, padding: EDGE_PADDING_COLS };
  let focusOffsets = { F: 0, R: 0 };
  let trimDrag = null;

  const renderers = {
    F: createReadRenderer(canvasF),
    R: createReadRenderer(canvasR),
  };

  function activeWidth() {
    const wf = reads.F && canvasF ? canvasF.clientWidth : 0;
    const wr = reads.R && canvasR ? canvasR.clientWidth : 0;
    return Math.max(wf || wr || 600, 100);
  }

  function syncScrollBar() {
    if (!scrollBar) return;
    const spacer = scrollBar.firstElementChild;
    const { padding } = view;
    const minCol = -padding;
    const maxCol = Math.max(minCol, totalCols + padding - activeWidth() * view.colsPerPx);
    if (spacer) {
      spacer.style.width = `${Math.ceil(scrollBar.clientWidth + (maxCol - minCol) * PX_PER_COL)}px`;
    }
    const target = Math.round((view.col - minCol) * PX_PER_COL);
    if (Math.abs(scrollBar.scrollLeft - target) > 1) {
      scrollBar.scrollLeft = target;
    }
  }

  function fitView() {
    const width = activeWidth();
    const readableCols = Math.max(1, Math.floor(width / MIN_QUALITY_SPACING_PX));
    // In the trimming overview, leave room to reach the handles at either end.
    const insetPx = 12;
    const padding = view.trimOpen
      ? Math.max(EDGE_PADDING_COLS, totalCols * insetPx / (width - 2 * insetPx))
      : EDGE_PADDING_COLS;
    const span = Math.max(totalCols + padding * 2, 1);
    const initialCols = view.trimOpen ? span : Math.min(40, readableCols, span);
    view.padding = padding;
    view.colsPerPx = initialCols / width;
    view.col = -padding;
    if (!view.trimOpen && reads.F?.colOf && reads.R?.colOf) {
      const windows = [reads.F, reads.R].map(({ colOf, trimWindow: [start, end] }) => [colOf[start], colOf[end - 1]]);
      const overlapStart = Math.max(...windows.map(([start]) => start));
      const overlapEnd = Math.min(...windows.map(([, end]) => end));
      // If a narrow window would contain only one readable trace, start near their
      // shared region; the scrollbar still reaches the earlier read end.
      if (overlapStart <= overlapEnd && overlapStart >= initialCols - 2) {
        view.col = Math.max(-EDGE_PADDING_COLS, overlapStart - 2);
      }
    }
    clampView();
  }

  function clampView() {
    const w = activeWidth();
    const { padding } = view;
    const minColsPerPx = 0.02; // max ~50 px per base zoom-in
    const maxColsPerPx = Math.max((totalCols + padding * 2) / w, minColsPerPx);
    view.colsPerPx = Math.min(Math.max(view.colsPerPx, minColsPerPx), maxColsPerPx);
    const visible = w * view.colsPerPx;
    const minCol = -padding;
    const maxCol = Math.max(minCol, totalCols + padding - visible);
    view.col = Math.max(minCol, Math.min(view.col, maxCol));
  }

  function draw() {
    for (const key of ['F', 'R']) {
      renderers[key].draw({
        ...view, col: view.col + focusOffsets[key],
        trimPreview: trimDrag?.key === key ? trimDrag.window : null,
        activeTrimEdge: trimDrag?.key === key ? trimDrag.side : null,
      });
    }
    syncScrollBar();
  }

  function clearFocus() {
    focusOffsets = { F: 0, R: 0 };
    for (const [key, canvas] of [['F', canvasF], ['R', canvasR]]) {
      if (reads[key]) delete reads[key].selectedIndex;
      canvas?.setAttribute?.('aria-label', `${key === 'F' ? 'Forward' : 'Reverse'} chromatogram`);
    }
    draw();
  }

  function focusPositions(positions, reportReverseComplemented) {
    const resolved = {};
    for (const [direction, key] of [['forward', 'F'], ['reverse', 'R']]) {
      const position = positions[direction];
      if (position === null || position === undefined) continue; // A gap has no trace base.
      if (!rawReads[key] || !reads[key]) return null;
      const resolvedPosition = resolveTracePosition(position, rawReads[key].bases.length,
        key === 'R' ? reportReverseComplemented : false, key === 'R' ? revComplemented : false);
      if (!resolvedPosition) return null;
      if (!isMeasuredPosition(rawReads[key], resolvedPosition.originalPosition - 1)) continue;
      resolved[key] = resolvedPosition;
    }
    if (!Object.keys(resolved).length) return null;
    clearFocus();
    const columns = {};
    for (const [key, selected] of Object.entries(resolved)) {
      reads[key].selectedIndex = selected.displayIndex;
      columns[key] = reads[key].colOf?.[selected.displayIndex] ?? selected.displayIndex;
      const canvas = key === 'F' ? canvasF : canvasR;
      canvas?.setAttribute?.('aria-label', `${key === 'F' ? 'Forward' : 'Reverse'} chromatogram, selected original read base ${selected.originalPosition}`);
    }
    const center = columns.F ?? columns.R;
    // Anchor both exact report bases together even when the browser's initial
    // full-read alignment differs from the API's quality-trimmed alignment.
    for (const key of ['F', 'R']) focusOffsets[key] = columns[key] === undefined ? 0 : columns[key] - center;
    view.colsPerPx = Math.min(24, Math.max(totalCols, 1)) / activeWidth();
    view.col = center - activeWidth() * view.colsPerPx / 2;
    clampView();
    draw();
    return { forward: resolved.F?.originalPosition ?? null, reverse: resolved.R?.originalPosition ?? null };
  }

  function analysisWindow(key) {
    const { bases, qual } = rawReads[key];
    return trimWindows[key] ?? (qual ? computeMottTrimWindow(qual, mottCutoff) : [0, bases.length]);
  }

  function recomputeAnnotations() {
    const strongestAtEachBase = (peaks, index) => {
      const map = new Map();
      for (const peak of peaks) {
        const key = index(peak);
        if (!map.has(key) || peak.percentage > map.get(key).percentage) map.set(key, peak);
      }
      return map;
    };
    for (const [key, raw] of Object.entries(rawReads)) {
      if (!raw) continue;
      const length = raw.bases.length;
      const reversed = key === 'R' && revComplemented;
      const rawWindow = analysisWindow(key);
      const [start, end] = rawWindow;
      const display = reads[key];
      display.trimWindow = reversed ? [length - end, length - start] : rawWindow;
      const peaks = filterSecondaryPeaks(raw, peakCandidates[key], secPeakThreshold, reversed, rawWindow);
      display.secondaryPeaks = peaks;
      display.secPeakByIdx = strongestAtEachBase(peaks, p => reversed ? length - 1 - p.rawIndex : p.rawIndex);
    }
    const peaks = [];
    for (const [key, direction] of [['F', 'Forward'], ['R', 'Reverse']]) {
      const items = [...(reads[key]?.secondaryPeaks || [])].sort((a, b) => key === 'R' && revComplemented ? b.rawIndex - a.rawIndex : a.rawIndex - b.rawIndex);
      for (const peak of items) peaks.push({ ...peak, direction, key: `${key}:${peak.rawIndex}:${peak.secondaryBase}` });
    }
    onPeaksChanged?.(peaks);
  }

  function zoom(factor, centerRatio = 0.5) {
    const w = activeWidth();
    const ratio = Number.isFinite(centerRatio) ? Math.min(Math.max(centerRatio, 0), 1) : 0.5;
    const visibleBefore = w * view.colsPerPx;
    const center = view.col + ratio * visibleBefore;
    view.colsPerPx /= factor;
    clampView();
    const visibleAfter = w * view.colsPerPx;
    view.col = center - ratio * visibleAfter;
    clampView();
    draw();
  }

  function setData(fwdInput, revInput, nameF, nameR, windows = {}) {
    trimWindows = windows;
    clearTrimDrag();
    peakCandidates = { F: [], R: [] };
    focusOffsets = { F: 0, R: 0 };
    rawReads = { F: cloneRawRead(fwdInput), R: cloneRawRead(revInput) };
    arrangeReads();

    // Update DOM display BEFORE fitView() so activeWidth() reads real layout width
    if (canvasF) {
      canvasF.style.display = reads.F ? '' : 'none';
      if (canvasF.parentElement?.parentElement) {
        canvasF.parentElement.parentElement.style.display = reads.F ? '' : 'none';
      }
    }
    if (canvasR) {
      canvasR.style.display = reads.R ? '' : 'none';
      if (canvasR.parentElement?.parentElement) {
        canvasR.parentElement.parentElement.style.display = reads.R ? '' : 'none';
      }
    }
    if (metaEl) metaEl.textContent = '';

    fitView();
    draw();
    return { orientation, revComplemented };
  }

  // Put the reads on shared columns and in the orientation in which they are shown.
  function arrangeReads(analyzed) {
    const fwd = cloneRawRead(rawReads.F), rev = cloneRawRead(rawReads.R);
    reads = { F: fwd, R: rev };
    orientation = 'single';
    revComplemented = false;
    totalCols = Math.max(fwd?.bases.length ?? 0, rev?.bases.length ?? 0);
    if (fwd && rev) {
      const windows = [analysisWindow('F'), analysisWindow('R')];
      placedWindows = windows.join();
      const placed = analyzed ? followAnalysis(fwd.bases, rev.bases, analyzed) : placeReads(fwd.bases, rev.bases, ...windows);
      ({ orientation } = placed);
      if (placed.columns) {
        fwd.colOf = placed.columns.F;
        rev.colOf = placed.columns.R;
        totalCols = placed.totalCols;
      }
      if (orientation === 'revcomp') {
        const swapped = {};
        for (const b of Object.keys(rev.channels)) swapped[b] = rev.channels[COMPLEMENT[b]] || rev.channels[b];
        rev.channels = swapped;
        rev.bases = revcomp(rev.bases);
        rev.rawOrderReversed = true;
        rev.ploc = [...rev.ploc].reverse();
        if (rev.qual) rev.qual = [...rev.qual].reverse();
        revComplemented = true;
      }
    }

    recomputeAnnotations();
    const fHasOutliers = renderers.F.setRead(fwd);
    const rHasOutliers = renderers.R.setRead(rev);
    if (scaleNote) scaleNote.hidden = !(fHasOutliers || rHasOutliers);
  }

  // Place a pair again when its analysis windows changed, or as in the result `analyzed`. The
  // zoom and the forward bases in view stay.
  function alignReads(analyzed = null) {
    const paired = rawReads.F && rawReads.R;
    if (paired && (analyzed || placedWindows !== [analysisWindow('F'), analysisWindow('R')].join())) {
      const center = renderers.F.baseAtColumn(view.col + activeWidth() * view.colsPerPx / 2);
      const column = () => reads.F.colOf?.[center] ?? center;
      const before = column();
      arrangeReads(analyzed);
      view.col += column() - before;
      clampView();
      draw();
    }
    return { orientation, revComplemented };
  }

  zoomInBtn?.addEventListener('click', () => zoom(1.4, 0.5));
  zoomOutBtn?.addEventListener('click', () => zoom(0.72, 0.5));
  resetBtn?.addEventListener('click', () => {
    clearFocus();
    if (ampSlider) ampSlider.value = '1';
    renderers.F.setAmplitude(1);
    renderers.R.setAmplitude(1);
    if (scaleSelect) scaleSelect.value = 'balanced';
    renderers.F.setScaleMode('balanced');
    renderers.R.setScaleMode('balanced');
    fitView();
    draw();
  });
  ampSlider?.addEventListener('input', () => {
    const amp = parseFloat(ampSlider.value);
    renderers.F.setAmplitude(amp);
    renderers.R.setAmplitude(amp);
    draw();
  });
  scaleSelect?.addEventListener('change', () => {
    renderers.F.setScaleMode(scaleSelect.value);
    renderers.R.setScaleMode(scaleSelect.value);
    draw();
  });

  scrollBar?.addEventListener('scroll', () => {
    if (!reads.F && !reads.R) return;
    view.col = scrollBar.scrollLeft / PX_PER_COL - view.padding;
    clampView();
    draw();
  });

  function clearTrimDrag() {
    const drag = trimDrag;
    trimDrag = null;
    drag?.edge.parentElement.classList.remove('is-resizing-trim');
    return drag;
  }

  function bindCanvas(canvas, key) {
    if (!canvas) return;
    const renderer = renderers[key];
    const pointers = new Map();
    let pinchDist = 0;
    let tapStart = null;

    function pointerColumn(e) {
      const rect = canvas.getBoundingClientRect();
      const x = (e.clientX - rect.left) * canvas.clientWidth / rect.width;
      return view.col + focusOffsets[key] + x * view.colsPerPx;
    }

    function resizedWindow(e, drag) {
      const startEdge = drag.side === 'start';
      const base = renderer.baseAtColumn(pointerColumn(e) - drag.offset + (startEdge ? 0.5 : -0.5));
      const [start, end] = drag.original;
      if (base === null) return drag.original;
      return startEdge ? [Math.min(base, end - 1), end] : [start, Math.max(start + 1, base + 1)];
    }

    for (const edge of renderer.trimEdges) {
      const side = edge.dataset.trimEdge;
      const ownsDrag = event => trimDrag?.edge === edge && trimDrag.id === event.pointerId;
      edge.addEventListener('pointerdown', e => {
        if (!view.trimEditable || trimDrag || pointers.size || e.button > 0) return;
        const original = reads[key]?.trimWindow;
        if (!original) return;
        const offset = pointerColumn(e) - renderer.trimBoundary(original, side);
        trimDrag = { key, id: e.pointerId, side, edge, offset, original, window: null };
        edge.setPointerCapture(e.pointerId);
        edge.parentElement.classList.add('is-resizing-trim');
      });
      edge.addEventListener('pointermove', e => {
        if (!ownsDrag(e)) return;
        const next = resizedWindow(e, trimDrag);
        const current = trimDrag.window ?? trimDrag.original;
        if (next[0] === current[0] && next[1] === current[1]) return;
        trimDrag.window = next;
        draw();
      });
      const release = e => {
        if (!ownsDrag(e)) return;
        const drag = clearTrimDrag();
        const [start, end] = e.type === 'pointerup' ? resizedWindow(e, drag) : drag.original;
        if (onTrimResized && (start !== drag.original[0] || end !== drag.original[1])) {
          const read = reads[key];
          const length = read.bases.length;
          if (read.rawOrderReversed) onTrimResized(key, length - end + 1, length - start);
          else onTrimResized(key, start + 1, end);
        } else {
          draw();
        }
      };
      edge.addEventListener('pointerup', release);
      edge.addEventListener('pointercancel', release);
      edge.addEventListener('lostpointercapture', release);
    }

    canvas.addEventListener('pointerdown', (e) => {
      if (e.button > 0 || trimDrag) return;
      pointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
      canvas.setPointerCapture?.(e.pointerId);
      if (pointers.size === 1) tapStart = { id: e.pointerId, x: e.clientX, y: e.clientY };
      if (pointers.size === 2) {
        tapStart = null;
        const [p1, p2] = [...pointers.values()];
        pinchDist = Math.hypot(p1.x - p2.x, p1.y - p2.y);
      }
    });

    canvas.addEventListener('pointermove', (e) => {
      if (!pointers.has(e.pointerId)) return;
      const prev = pointers.get(e.pointerId);
      const curr = { x: e.clientX, y: e.clientY };
      if (tapStart && Math.hypot(curr.x - tapStart.x, curr.y - tapStart.y) > 5) tapStart = null;

      if (pointers.size === 1) {
        const dx = curr.x - prev.x;
        pointers.set(e.pointerId, curr);
        view.col -= dx * view.colsPerPx;
        clampView();
        draw();
      } else if (pointers.size === 2) {
        pointers.set(e.pointerId, curr);
        const [p1, p2] = [...pointers.values()];
        const d = Math.hypot(p1.x - p2.x, p1.y - p2.y);
        if (pinchDist > 4 && d > 4) {
          const rect = canvas.getBoundingClientRect();
          const midX = (p1.x + p2.x) / 2;
          const ratio = rect.width > 0 ? (midX - rect.left) / rect.width : 0.5;
          zoom(d / pinchDist, ratio);
        }
        pinchDist = d;
      }
    });

    const releasePointer = (e) => {
      if (e.type === 'pointerup' && tapStart?.id === e.pointerId && pointers.size === 1) {
        const rect = canvas.getBoundingClientRect();
        const x = (e.clientX - rect.left) * canvas.clientWidth / rect.width;
        const y = (e.clientY - rect.top) * canvas.clientHeight / rect.height;
        const peak = renderers[key].peakAt(x, y, { ...view, col: view.col + focusOffsets[key] });
        if (peak) onPeakSelected?.(`${key}:${peak.rawIndex}:${peak.secondaryBase}`);
      }
      if (tapStart?.id === e.pointerId) tapStart = null;
      pointers.delete(e.pointerId);
      if (pointers.size < 2) pinchDist = 0;
    };
    canvas.addEventListener('pointerup', releasePointer);
    canvas.addEventListener('pointercancel', releasePointer);
    canvas.addEventListener('lostpointercapture', releasePointer);

    const wheelTarget = canvas.parentElement?.addEventListener ? canvas.parentElement : canvas;
    wheelTarget.addEventListener('wheel', (e) => {
      e.preventDefault();
      const rect = canvas.getBoundingClientRect();
      const ratio = rect.width > 0 ? (e.clientX - rect.left) / rect.width : 0.5;
      zoom(e.deltaY < 0 ? 1.25 : 0.8, ratio);
    }, { passive: false });
  }

  bindCanvas(canvasF, 'F');
  bindCanvas(canvasR, 'R');
  if (typeof window !== 'undefined') {
    window.addEventListener('resize', () => { clampView(); draw(); });
  }

  // The visible traces on one white canvas, with enough pixels for print.
  function toImage(labels, scale = 4) {
    const shown = [['F', canvasF], ['R', canvasR]].filter(([key]) => reads[key]);
    const width = activeWidth(), margin = 16, labelHeight = 20, gap = 12;
    const heights = shown.map(([, canvas]) => canvas.clientHeight + labelHeight + gap);
    const image = document.createElement('canvas');
    image.width = (width + 2 * margin) * scale;
    image.height = (heights.reduce((sum, height) => sum + height, 2 * margin - gap)) * scale;
    const ctx = image.getContext('2d');
    ctx.scale(scale, scale);
    ctx.fillStyle = '#fff';
    ctx.fillRect(0, 0, image.width, image.height);
    ctx.translate(margin, margin);
    for (const [i, [key, canvas]] of shown.entries()) {
      ctx.font = '600 12px sans-serif';
      ctx.textAlign = 'left';
      ctx.fillStyle = '#26374a';
      ctx.fillText(labels[key], 0, 12);
      // Base letters disappear when zoomed out, so the colors need their own key.
      for (const [j, base] of [...'ACGT'].entries()) {
        ctx.fillStyle = CHANNEL_COLORS[base];
        ctx.fillText(base, width - 56 + 14 * j, 12);
      }
      ctx.save();
      ctx.translate(0, labelHeight);
      ctx.beginPath();
      ctx.rect(0, 0, width, canvas.clientHeight);
      ctx.clip();
      renderers[key].paint(ctx, width, canvas.clientHeight, { ...view, col: view.col + focusOffsets[key] });
      ctx.restore();
      ctx.translate(0, heights[i]);
    }
    return image;
  }

  return {
    setData,
    alignReads,
    toImage,
    setPeakCandidates(candidates) {
      peakCandidates = candidates?.schema_version === 1
        ? { F: candidates.forward || [], R: candidates.reverse || [] } : { F: [], R: [] };
      recomputeAnnotations();
      draw();
    },
    focusPositions,
    clearFocus,
    setTrimMode(open, editable) {
      if (Boolean(view.trimOpen) === open && Boolean(view.trimEditable) === editable) return;
      view.trimOpen = open;
      view.trimEditable = editable;
      if (!editable) clearTrimDrag();
      draw();
    },
    setTrimWindows(windows) {
      trimWindows = windows;
      recomputeAnnotations();
      draw();
    },
    setMottCutoff(val) {
      const num = parseFloat(val);
      if (!Number.isFinite(num) || num <= 0 || num === mottCutoff) return;
      mottCutoff = num;
      if (reads.F || reads.R) {
        recomputeAnnotations();
        draw();
      }
    },
    setSecPeakThreshold(val) {
      const num = parseFloat(val);
      if (!Number.isFinite(num) || num <= 0) return;
      secPeakThreshold = num;
      if (reads.F || reads.R) {
        recomputeAnnotations();
        draw();
      }
    },
    clear() {
      clearTrimDrag();
      peakCandidates = { F: [], R: [] };
      focusOffsets = { F: 0, R: 0 };
      rawReads = { F: null, R: null };
      reads = { F: null, R: null };
      renderers.F.setRead(null);
      renderers.R.setRead(null);
      for (const c of [canvasF, canvasR]) {
        if (!c) continue;
        const ctx = c.getContext('2d');
        ctx.clearRect(0, 0, c.width, c.height);
      }
      if (metaEl) metaEl.textContent = '';
      onPeaksChanged?.([]);
      if (scaleNote) scaleNote.hidden = true;
    },
  };
}
