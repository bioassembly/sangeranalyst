// Align a finished sequence to a user-supplied reference. DOM-free and free
// of page state, so it can run once per tab, once per sample, or in a test.

export const MAX_REFERENCE_BASES = 1_000_000;
const MIN_REFERENCE_BASES = 20;

// One bit per possible base, so two codes agree when they share a bit.
const BASE_BITS = {
  A: 1, C: 2, G: 4, T: 8, M: 3, R: 5, S: 6, V: 7, W: 9, Y: 10, H: 11, K: 12, D: 13, B: 14, N: 15,
};
const COMPLEMENT = {
  A: 'T', C: 'G', G: 'C', T: 'A', M: 'K', R: 'Y', S: 'S', V: 'B', W: 'W', Y: 'R', H: 'D', K: 'M', D: 'H', B: 'V', N: 'N',
};
const BITS = new Uint8Array(128);
for (const [code, bits] of Object.entries(BASE_BITS)) BITS[code.charCodeAt(0)] = bits;
const isSingleBase = bits => (bits & (bits - 1)) === 0;

// Scores follow nucleotide BLAST (+2, -3, gaps 5 + 2 per base). A long gap costs
// at most 30, so a large deletion or insertion stays one event instead of cutting
// the alignment short. Leaving out an unmatched end costs 10. N scores nothing.
const MATCH = 2, COMPATIBLE = 1, MISMATCH = -3;
const GAP_OPEN = 5, GAP_EXTEND = 2, LONG_GAP = 30, CLIP = 10;
const BITS_PER_POINT = 0.9; // What one point of this score is worth as evidence.
const gapCost = length => Math.min(GAP_OPEN + GAP_EXTEND * length, LONG_GAP);
const SCORES = new Int8Array(256);
for (let a = 1; a < 16; a++) {
  for (let b = 1; b < 16; b++) {
    SCORES[(a << 4) | b] = a === 15 || b === 15 ? 0 : (a & b) === 0 ? MISMATCH : a === b && isSingleBase(a) ? MATCH : COMPATIBLE;
  }
}

const SEED = 11; // Exact matches of this length locate the sequence in the reference.
const MAX_SEED_COPIES = 8; // Simple repeats cannot place a sequence, so skip matches this common in the sequence
const MAX_SEED_HITS = 1000; // or in the reference.
const MAX_SEGMENTS = 2000;
const BAND = 60; // Unlocated insertions and deletions can be this long.
const JUMP_ROWS = 10; // Bases around a large gap that may lie on either side of it.
const MAX_JUMP_CELLS = 5_000_000;
const FULL_SEARCH_CELLS = 500_000;
const MAX_CHANCE_MATCHES = 1e-6; // Chance matches as good as an accepted one, expected in the whole search.
const MIN_DIFFERENT_WORDS = 10; // Different four-base words that a real match must contain.

/** Read one FASTA record, a GenBank flat file, or plain DNA. Throws a message for the user. */
export function parseReference(text, fallbackName = 'Reference') {
  if (text.includes('\0')) throw new Error('This file is not plain text. Save the reference as FASTA or GenBank.');
  const lines = text.replace(/^\uFEFF/, '').split(/\r\n|\r|\n/);
  const first = lines.findIndex(line => line.trim());
  if (first < 0) throw new Error('Paste a reference sequence or choose a file.');

  let name = fallbackName, circular = false, body = lines.slice(first);
  if (/^LOCUS\s/.test(body[0])) {
    if (body.filter(line => /^LOCUS\s/.test(line)).length > 1) throw new Error('Use a file with one GenBank record.');
    const locus = body[0].trim().split(/\s+/);
    if (locus[1] && locus[1] !== 'Exported') name = locus[1]; // SnapGene names every exported map "Exported".
    circular = locus.includes('circular');
    const origin = body.findIndex(line => /^ORIGIN\b/.test(line));
    body = origin < 0 ? [] : body.slice(origin + 1);
    const end = body.findIndex(line => line.startsWith('//'));
    if (end >= 0) body = body.slice(0, end);
    if (!body.some(line => line.trim())) throw new Error('This GenBank file has no sequence. Download the full record.');
  } else {
    const isHeader = line => line.trimStart().startsWith('>');
    const headers = body.filter(isHeader).length;
    if (headers > 1 || (headers === 1 && !isHeader(body[0]))) throw new Error('Use exactly one FASTA record.');
    if (headers) name = body.shift().trim().slice(1).replace(/\s+/g, ' ').trim() || fallbackName;
  }

  // GenBank lines, and sequence copied from a GenBank page, start with a position number.
  const sequence = body.map(line => line.replace(/^\s*\d+\s+/, '')).join('').replace(/\s+/g, '').toUpperCase().replace(/U/g, 'T');
  const invalid = [...new Set(sequence.replace(/[ACGTRYSWKMBDHVN]+/g, ''))];
  if (invalid.length) {
    const shown = invalid.slice(0, 5).map(character => `“${character}”`).join(', ');
    throw new Error(`Use DNA letters only (A, C, G, T and IUPAC codes). Found ${shown}${invalid.length > 5 ? ' and more' : ''}.`);
  }
  if (sequence.length < MIN_REFERENCE_BASES) throw new Error(`The reference needs at least ${MIN_REFERENCE_BASES} bases.`);
  if (sequence.length > MAX_REFERENCE_BASES) {
    throw new Error(`The reference has ${sequence.length.toLocaleString('en-US')} bases. The limit is ${MAX_REFERENCE_BASES.toLocaleString('en-US')}.`);
  }
  return { name, sequence, circular };
}

export function reverseComplement(sequence) {
  let result = '';
  for (let i = sequence.length - 1; i >= 0; i--) result += COMPLEMENT[sequence[i]];
  return result;
}

function toBits(sequence) {
  const bits = new Uint8Array(sequence.length);
  for (let i = 0; i < bits.length; i++) bits[i] = BITS[sequence.charCodeAt(i)];
  return bits;
}

// Visit every run of SEED called bases with a compact number for its sequence.
function eachSeed(bits, visit) {
  const mask = (1 << (2 * SEED)) - 1;
  let code = 0, called = 0;
  for (let i = 0; i < bits.length; i++) {
    const base = bits[i];
    if (!isSingleBase(base)) { called = 0; continue; }
    code = ((code << 2) | (base > 2 ? (base >> 2) + 1 : base - 1)) & mask;
    if (++called >= SEED) visit(code, i - SEED + 1);
  }
}

// Exact matches between each strand and the reference, joined along their diagonals.
function findSegments(strands, target) {
  const present = new Uint8Array(1 << (2 * SEED - 3));
  const indexes = strands.map(({ bits }) => {
    const index = new Map();
    eachSeed(bits, (code, at) => {
      if (index.has(code)) index.get(code).starts.push(at);
      else index.set(code, { starts: [at], hits: 0 });
      present[code >> 3] |= 1 << (code & 7);
    });
    return { index, open: new Map(), segments: [] };
  });
  eachSeed(target, (code, at) => {
    if (!(present[code >> 3] & (1 << (code & 7)))) return;
    for (const { index, open, segments } of indexes) {
      const seed = index.get(code);
      if (!seed || seed.starts.length > MAX_SEED_COPIES || ++seed.hits > MAX_SEED_HITS) continue;
      for (const start of seed.starts) {
        const segment = open.get(at - start);
        if (segment && segment.target + segment.length === at + SEED - 1) { segment.length++; continue; }
        const next = { query: start, target: at, length: SEED };
        open.set(at - start, next);
        segments.push(next);
      }
    }
  });
  return indexes.map(({ segments }) => {
    if (segments.length <= MAX_SEGMENTS) return segments;
    const longest = new Set([...segments].sort((a, b) => b.length - a.length).slice(0, MAX_SEGMENTS));
    return segments.filter(segment => longest.has(segment));
  });
}

// Join segments that keep the same order in both sequences, best chain first. A
// chain covers the reference at most once, also where a circular one is read twice.
function chainSegments(segments, length) {
  const chains = [];
  for (const segment of segments) {
    const chain = { segment, previous: null, start: segment.target, score: MATCH * segment.length, cells: 0 };
    for (let i = 0; i < chains.length; i++) {
      const earlier = chains[i], before = earlier.segment;
      if (before.query >= segment.query || before.target >= segment.target) continue;
      if (segment.target + segment.length - earlier.start > length) continue;
      const queryGap = segment.query - before.query - before.length;
      const targetGap = segment.target - before.target - before.length;
      const added = segment.length - Math.max(0, -queryGap, -targetGap);
      if (added <= 0) continue;
      const shift = Math.abs(targetGap - queryGap);
      const score = earlier.score + MATCH * added - (shift && gapCost(shift));
      if (score <= chain.score) continue;
      const cells = earlier.cells + shift * (Math.max(0, queryGap) + 2 * JUMP_ROWS);
      if (cells > MAX_JUMP_CELLS) continue;
      Object.assign(chain, { previous: earlier, start: earlier.start, score, cells });
    }
    chains.push(chain);
  }
  return chains.sort((a, b) => b.score - a.score || a.start - b.start);
}

// Reference columns to consider for every sequence base: BAND bases on both sides
// of the chain, and everything between two segments where the chain jumps.
function bandAround(chain, rows, columns) {
  const path = [];
  for (let link = chain; link; link = link.previous) path.unshift(link.segment);
  const from = new Int32Array(rows + 1).fill(columns), to = new Int32Array(rows + 1).fill(1);
  path.forEach((segment, i) => {
    const before = path[i - 1], after = path[i + 1], diagonal = segment.target - segment.query;
    const top = before ? Math.max(1, Math.min(segment.query, before.query + before.length) - JUMP_ROWS) : 1;
    const bottom = after ? Math.min(rows, Math.max(segment.query + segment.length, after.query) + JUMP_ROWS) : rows;
    for (let row = top; row <= bottom; row++) {
      from[row] = Math.min(from[row], Math.max(1, row + diagonal - BAND));
      to[row] = Math.max(to[row], Math.min(columns, row + diagonal + BAND));
    }
  });
  // Neither edge may move back, so a row never reads a column left over from an older row.
  for (let row = 2; row <= rows; row++) to[row] = Math.max(to[row], to[row - 1]);
  for (let row = rows - 1; row > 0; row--) from[row] = Math.min(from[row], from[row + 1]);
  return { from, to };
}

// Best affine-gap alignment of the sequence inside the band. Rows are sequence
// bases and columns reference bases, both counted from 1. Reference bases outside
// the match are free, and so are sequence bases beyond the end of a linear reference.
function alignBand(query, target, { from, to }, linear) {
  const rows = query.length, columns = target.length, low = -1e9;
  const origin = from[1] - 1, width = to[rows] - origin + 1;
  const best = new Int32Array(width).fill(low);
  const insertion = new Int32Array(width).fill(low), longInsertion = new Int32Array(width).fill(low);
  best.fill(0, 0, to[1] - origin + 1);
  const offsets = new Int32Array(rows + 2);
  for (let row = 1; row <= rows; row++) offsets[row + 1] = offsets[row] + to[row] - from[row] + 1;
  // Bits 0-2 hold the best move, bits 3-6 mark gaps that continue.
  const trace = new Uint8Array(offsets[rows + 1]);

  let end = { score: low, row: 0, column: 0 };
  let inside = low, insideRow = 0, insideColumn = 0;
  for (let row = 1; row <= rows; row++) {
    const start = from[row], stop = to[row], scores = query[row - 1] << 4, offset = offsets[row] - start;
    let diagonal = row === 1 || start === 1 || start > from[row - 1] ? best[start - 1 - origin] : low;
    let left = low;
    if (start === 1) left = best[0] = linear ? 0 : -CLIP;
    let deletion = low, longDeletion = low;
    for (let column = start; column <= stop; column++) {
      const at = column - origin, up = best[at];
      let flags = 0;
      deletion -= GAP_EXTEND;
      if (left - GAP_OPEN - GAP_EXTEND >= deletion) deletion = left - GAP_OPEN - GAP_EXTEND; else flags = 8;
      if (left - LONG_GAP >= longDeletion) longDeletion = left - LONG_GAP; else flags |= 16;
      let added = insertion[at] - GAP_EXTEND, longAdded = longInsertion[at];
      if (up - GAP_OPEN - GAP_EXTEND >= added) added = up - GAP_OPEN - GAP_EXTEND; else flags |= 32;
      if (up - LONG_GAP >= longAdded) longAdded = up - LONG_GAP; else flags |= 64;
      insertion[at] = added;
      longInsertion[at] = longAdded;
      let score = diagonal + SCORES[scores | target[column - 1]], move = 1;
      if (deletion > score) { score = deletion; move = 2; }
      if (longDeletion > score) { score = longDeletion; move = 3; }
      if (added > score) { score = added; move = 4; }
      if (longAdded > score) { score = longAdded; move = 5; }
      if (score < -CLIP) { score = -CLIP; move = 0; }
      trace[offset + column] = flags | move;
      diagonal = up;
      best[at] = left = score;
      if (score > inside) { inside = score; insideRow = row; insideColumn = column; }
    }
    if (linear && stop === columns && left > end.score) end = { score: left, row, column: columns };
  }
  for (let column = from[rows]; column <= to[rows]; column++) {
    const score = best[column - origin];
    if (score > end.score || (score === end.score && end.row < rows)) end = { score, row: rows, column };
  }
  let charged = 0;
  if (inside - CLIP > end.score) { end = { score: inside - CLIP, row: insideRow, column: insideColumn }; charged = CLIP; }

  const steps = [];
  let { row, column } = end, state = 0;
  while (row > 0 && column >= from[row]) {
    const cell = trace[offsets[row] + column - from[row]];
    if (state === 0) {
      state = cell & 7;
      if (state === 0) break;
      if (state === 1) { steps.push('match'); row--; column--; state = 0; }
    } else if (state < 4) {
      steps.push('deletion');
      if (!(cell & (state === 2 ? 8 : 16))) state = 0;
      column--;
    } else {
      steps.push('insertion');
      if (!(cell & (state === 4 ? 32 : 64))) state = 0;
      row--;
    }
  }
  if (row > 0 && !(linear && column === 0)) charged += CLIP;
  // The aligned part alone scores more than the total, which includes the charges for its ends.
  return { score: end.score, alignedScore: end.score + charged, steps: steps.reverse(), query: [row, end.row], target: [column, end.column] };
}

// HGVS 3' rule: move each gap as far towards the end of the reference as the
// matching bases allow, so equivalent insertions and deletions are named alike.
function moveGapsRight(reference, sequence) {
  for (let last = reference.length - 1; last >= 0; last--) {
    const gapped = reference[last] === '-' ? reference : sequence[last] === '-' ? sequence : null;
    if (!gapped) continue;
    const other = gapped === reference ? sequence : reference;
    let start = last, end = last + 1;
    while (gapped[start - 1] === '-') start--;
    last = start;
    while (end < gapped.length) {
      if (gapped[end] === '-') end++; // Reached the next gap in this row, so move on as one.
      else if (gapped[end] === other[end] && other[start] === other[end]) {
        gapped[start++] = gapped[end];
        gapped[end++] = '-';
      } else break;
    }
  }
}

// Two unrelated sequences can share a simple repeat such as CACACA. Its few
// different four-base words are no evidence, however long the repeat is.
function hasVariedMatch({ reference, sequence }) {
  const words = new Set();
  for (let i = 0, run = 0; i < sequence.length; i++) {
    run = sequence[i] === reference[i] && sequence[i] !== 'N' ? run + 1 : 0;
    if (run >= 4) words.add(sequence.slice(i - 3, i + 1).join(''));
    if (words.size >= MIN_DIFFERENT_WORDS) return true;
  }
  return false;
}

// Evidence that the aligned bases share an origin, in bits. A match counts by how
// rare its base is in the aligned part, so AT-rich stretches prove less than others.
function evidenceBits({ reference, sequence }) {
  const seen = { A: 0, C: 0, G: 0, T: 0 }, matched = { A: 0, C: 0, G: 0, T: 0 };
  let compared = 0, matches = 0;
  for (let i = 0; i < reference.length; i++) {
    const wanted = reference[i], observed = sequence[i];
    if (!(wanted in seen) || !(observed in seen)) continue; // Gaps and uncertain bases.
    compared++;
    seen[wanted]++;
    seen[observed]++;
    if (wanted === observed) { matches++; matched[wanted]++; }
  }
  const identity = matches / compared;
  let bits = 0, chance = 0;
  for (const base of Object.keys(seen)) {
    const share = seen[base] / (2 * compared);
    chance += share ** 2;
    if (matched[base]) bits += matched[base] * Math.log2(identity / share);
  }
  if (!(identity > chance)) return 0; // Bases that agree less often than chance prove nothing, however rare that is.
  if (matches < compared) bits += (compared - matches) * Math.log2((1 - identity) / (1 - chance));
  for (const row of [reference, sequence]) {
    for (const [gap] of row.join('').matchAll(/-+/g)) bits -= BITS_PER_POINT * gapCost(gap.length);
  }
  return bits;
}

/** Do the aligned rows share more than unrelated sequences would, given the cells that were searched? */
export function beatsChance(rows, searched) {
  return hasVariedMatch(rows) && evidenceBits(rows) >= Math.log2(searched / MAX_CHANCE_MATCHES);
}

// Find the strand and place where the sequence aligns best. The match may still be chance.
function locate(strands, target, length, linear, neededBits) {
  const size = strands[0].bits.length;
  findSegments(strands, target).forEach((segments, i) => { strands[i].chains = chainSegments(segments, length); });
  const chainScore = strand => strand.chains[0]?.score ?? 0;
  const strongest = Math.max(...strands.map(chainScore));
  // Short sequences, and those with many Ns, can lack exact matches. Search a small reference completely for them.
  const searchAll = strongest * BITS_PER_POINT < neededBits && size * target.length <= FULL_SEARCH_CELLS;

  let match = null;
  for (const strand of strands) {
    let [chain] = strand.chains;
    if (!searchAll && (!chain || chain.score * 2 < strongest)) continue;
    // Use the second copy of a circular reference if the sequence can start before the first.
    if (!linear && chain && chain.start < size + BAND) {
      chain = strand.chains.find(other => other.start === chain.start + length && other.score === chain.score) ?? chain;
    }
    const band = searchAll ? { from: new Int32Array(size + 1).fill(1), to: new Int32Array(size + 1).fill(target.length) }
      : bandAround(chain, size, target.length);
    const aligned = alignBand(strand.bits, target, band, linear);
    if (!match || aligned.score > match.score) match = { ...aligned, strand };
  }
  return match;
}

/**
 * Align a finished sequence to a reference from parseReference().
 *
 * Returns null when the sequence does not match the reference. Spans are zero-based
 * and half-open. A span across the origin of a circular reference ends after its
 * length. Differences use one-based positions. Rows and differences are written in
 * the direction of the reference; sequenceSpan, sequenceStart and sequenceEnd count
 * in the sequence as given. For a deletion, sequenceStart and sequenceEnd are the
 * bases beside it. For an insertion, referenceStart and referenceEnd are.
 */
export function compareToReference(sequence, reference) {
  const forward = sequence.toUpperCase();
  const size = forward.length, length = reference.sequence.length, linear = !reference.circular;
  if (!size) return null;
  // Read a circular reference twice, so a sequence can cross its origin.
  const text = linear ? reference.sequence : reference.sequence.repeat(2);
  const strands = [forward, reverseComplement(forward)].map((bases, i) => ({ bases, bits: toBits(bases), reversed: i === 1 }));
  const searched = 2 * size * length;
  const match = locate(strands, toBits(text), length, linear, Math.log2(searched / MAX_CHANCE_MATCHES));
  if (!match) return null;

  const { strand, steps } = match, { reversed } = strand;
  const rows = { reference: [], sequence: [] };
  let queryAt = match.query[0], targetAt = match.target[0];
  for (const step of steps) {
    rows.reference.push(step === 'insertion' ? '-' : text[targetAt++]);
    rows.sequence.push(step === 'deletion' ? '-' : strand.bases[queryAt++]);
  }
  if (!beatsChance(rows, searched)) return null;
  moveGapsRight(rows.reference, rows.sequence);

  const span = (start, end) => reversed ? [size - end, size - start] : [start, end];
  const referenceStart = match.target[0] % length;
  const referenceSpan = [referenceStart, referenceStart + match.target[1] - match.target[0]];
  return {
    reversed, referenceSpan, sequenceSpan: span(...match.query),
    ...findDifferences(rows, {
      referenceAt: index => (referenceStart + index) % length + 1,
      sequenceAt: (start, end) => {
        const [from, to] = span(match.query[0] + start, match.query[0] + end);
        return [from + 1, to];
      },
    }),
    rows: { reference: rows.reference.join(''), sequence: rows.sequence.join('') },
    repeated: strands.some(other => other.chains.some(chain => chain.score >= 0.95 * match.alignedScore
      && (other !== strand || isElsewhere(chain, referenceSpan, length)))),
  };
}

// A circular reference is read twice, so allow for the same place in the other copy.
function isElsewhere(chain, [start, end], length) {
  const chainEnd = chain.segment.target + chain.segment.length;
  return [-length, 0, length].every(shift => chainEnd + shift <= start || chain.start + shift >= end);
}

/** What one aligned column says about the reference base. */
export function columnType(wanted, observed) {
  if (wanted === '-') return 'insertion';
  if (observed === '-') return 'deletion';
  if (observed === 'N') return 'uncalled';
  if (wanted === 'N') return 'unknown';
  const possible = BASE_BITS[observed];
  if (!(possible & BASE_BITS[wanted])) return 'substitution';
  return isSingleBase(possible) || observed === wanted ? 'match' : 'mixed';
}

const CHANGES = new Set(['substitution', 'insertion', 'deletion']);

// Changes side by side are one variant, as in HGVS: an 'mnv' if the length stays the same,
// otherwise an 'indel'. Its `parts` keep the single changes.
function findDifferences({ reference, sequence }, { referenceAt, sequenceAt }) {
  const differences = [], identity = { matches: 0, compared: 0, gaps: 0 };
  const describe = (type, { column, referenceIndex, sequenceIndex }, end) => {
    const bases = row => row.slice(column, end).filter(base => base !== '-').join('');
    const referenceBases = bases(reference), observed = bases(sequence);
    const [sequenceStart, sequenceEnd] = observed
      ? sequenceAt(sequenceIndex, sequenceIndex + observed.length) : sequenceAt(sequenceIndex - 1, sequenceIndex + 1);
    return {
      type, reference: referenceBases, observed, sequenceStart, sequenceEnd,
      referenceStart: referenceAt(referenceBases ? referenceIndex : referenceIndex - 1),
      referenceEnd: referenceAt(referenceBases ? referenceIndex + referenceBases.length - 1 : referenceIndex),
    };
  };
  let referenceIndex = 0, sequenceIndex = 0, group = null;
  for (let column = 0; column < reference.length;) {
    const type = columnType(reference[column], sequence[column]), from = { column, referenceIndex, sequenceIndex };
    let end = column + 1;
    if (['insertion', 'deletion', 'uncalled'].includes(type)) {
      while (end < reference.length && columnType(reference[end], sequence[end]) === type) end++;
    }
    if (type === 'match' || type === 'substitution') { identity.compared++; identity.matches += Number(type === 'match'); }
    if (type !== 'match' && type !== 'unknown') {
      const difference = describe(type, from, end);
      if (type === 'insertion' && /^N+$/.test(difference.observed)) difference.type = 'uncalled';
      else if (type === 'insertion' || type === 'deletion') identity.gaps += end - column;
      if (CHANGES.has(difference.type)) {
        if (group?.end !== column) group = { from, parts: [] };
        group.end = end;
        group.parts.push(difference);
      }
      if (group?.end === end && group.parts.length > 1) {
        const joined = describe('indel', group.from, end);
        if (joined.reference.length === joined.observed.length) joined.type = 'mnv';
        differences[differences.length - 1] = { ...joined, parts: group.parts };
      } else differences.push(difference);
    }
    if (type !== 'insertion') referenceIndex += end - column;
    if (type !== 'deletion') sequenceIndex += end - column;
    column = end;
  }
  return { differences, identity };
}
