// What each read shows at a base of an output, so that a difference from a reference
// can be judged before its trace is opened. Kept DOM-free, like results.js.
import { OUTPUT_KEYS, READ_DIRECTIONS } from './outputs.js';
import { columnType, reverseComplement } from './reference.js';
import { assemblyReadCalls } from './results.js';

/** [start, end, length] of a read FASTA within its original read, or null. */
export function readFastaWindow(result, id) {
  const window = result.readWindows?.[id === 'readTrim' ? 'primerTrim' : READ_DIRECTIONS[id]];
  if (!Array.isArray(window) || window.length !== 3 || !window.every(Number.isSafeInteger)) return null;
  const [start, end, length] = window;
  return start >= 0 && start < end && end <= length ? window : null;
}

/**
 * Calls of each read for every base of an output, as { forward, reverse }. A read tab has only
 * its own read. A call is { base, phred }. Its base is '-' at a gap, and the call is null where
 * the read does not reach.
 */
export function readCalls(result, target) {
  const id = target.replace(/Mixed$/, ''), direction = READ_DIRECTIONS[id];
  const phredAt = (read, position) => result.baseCalls?.[read]?.qual?.[position - 1] ?? null;
  if (direction) {
    const window = readFastaWindow(result, id), letters = result.baseCalls?.[direction]?.bases;
    if (!window || letters?.length !== window[2]) return null;
    // A file can contain any letter. The analysis reads unknown ones as N.
    const bases = letters.slice(window[0], window[1]).replace(/[^ACGTRYKMSWBDHV]/g, 'N');
    return { [direction]: [...bases].map((base, i) => ({ base, phred: phredAt(direction, window[0] + i + 1) })) };
  }
  const rows = result.alignment && assemblyReadCalls(result.alignment, OUTPUT_KEYS[id]);
  return rows && Object.fromEntries(Object.entries(rows).map(([read, calls]) =>
    [read, calls.map(call => call && { base: call.base, phred: call.position ? phredAt(read, call.position) : null })]));
}

const isBase = call => call && call.base !== '-';
const lettersOf = calls => calls.map(({ base }) => base).join('');
function lowestPhred(calls) {
  const lowest = Math.min(...calls.map(({ phred }) => phred ?? Infinity));
  return Number.isFinite(lowest) ? lowest : null;
}

// [FASTA base, reference base] by FASTA column, in the direction of the FASTA.
function pairedBases({ rows, reversed, sequenceSpan: [first] }) {
  const pairs = [...rows.sequence].map((base, i) => [base, rows.reference[i]]).filter(([base]) => base !== '-');
  if (reversed) pairs.reverse();
  return column => (pairs[column - first] ?? []).map(base => reversed && base !== '-' ? reverseComplement(base) : base);
}

// What `own` has besides the `shared` bases, or null if they do not fit. The extra bases can
// have several places in a repeat. The search starts at `site`, where the change is listed.
function extraBases(own, shared, site) {
  const extra = own.length - shared.length;
  if (extra <= 0) return '';
  const places = Array.from({ length: shared.length + 1 }, (_, place) => place).sort((a, b) => Math.abs(a - site) - Math.abs(b - site));
  const place = places.find(at => own.startsWith(shared.slice(0, at)) && own.endsWith(shared.slice(at)));
  return place === undefined ? null : own.slice(place, place + extra);
}

/**
 * What each read shows at one difference, as { forward: { bases, phred, partly, differs }, reverse: null }.
 * `bases` has the direction of the reference, and `phred` is their lowest score. Without a base,
 * the score belongs to the bases beside the place. `partly` marks a read that ends inside the
 * place, and `differs` one that does not have what the FASTA has. A read that does not reach
 * the place is null.
 */
export function differenceEvidence({ reference, observed, sequenceStart, sequenceEnd }, calls, comparison) {
  const orient = bases => comparison.reversed ? reverseComplement(bases) : bases;
  // The place in the FASTA as zero-based columns. A deletion lies before column `start`.
  const start = observed ? sequenceStart - 1 : sequenceStart, end = observed ? sequenceEnd : start;
  const listed = orient(observed || reference);
  let from = start, to = end, shared = '';
  if (!observed || !reference) {
    // If the reads agree, they show what an inserted N, ambiguity code, or edited base stands for.
    const calledAt = column => [...new Set(Object.values(calls).map(list => list[column]).filter(isBase).map(call => call.base))];
    const unit = [...listed].map((base, i) => {
      const called = observed ? calledAt(start + i) : [];
      return called.length === 1 ? called[0] : base;
    });
    // In a repeat, the gap of a read can be anywhere, so look at the whole repeat.
    const expected = column => unit.at((column - start) % unit.length), pairAt = pairedBases(comparison);
    // An N or an ambiguity code does not end a repeat that goes on in the reference.
    const repeats = column => {
      const [base, wanted] = pairAt(column);
      return base === expected(column) || (wanted === expected(column) && columnType(wanted, base) !== 'substitution');
    };
    while (repeats(from - 1)) from--;
    while (repeats(to)) to++;
    shared = Array.from({ length: start - from + to - end }, (_, i) => expected(from + i)).join('');
  }
  const fits = (base, i) => columnType(base, listed[i]) !== 'substitution';

  return Object.fromEntries(Object.entries(calls).map(([read, list]) => {
    const region = list.slice(from, to), covered = region.filter(Boolean), found = region.filter(isBase);
    const columns = list.slice(start, end), spans = (!from || list[from - 1]) && (to === list.length || list[to]);
    // Only a read that spans a repeat, or both sides of a deletion, shows how many bases it has there.
    if (covered.length < region.length || !(spans || (observed && (!shared || found.length === region.length)))) {
      const part = columns.filter(isBase);
      return [read, covered.length ? {
        bases: orient(lettersOf(part)), phred: lowestPhred(part), partly: true,
        differs: columns.some((call, i) => isBase(call) && !fits(call.base, i)),
      } : null];
    }
    const own = lettersOf(found);
    const bases = extraBases(own, shared, start - from) ?? (own.length === region.length ? lettersOf(columns) : own.slice(shared.length));
    const beside = [list.slice(0, from).findLast(isBase), list.slice(to).find(isBase)].filter(Boolean);
    return [read, {
      bases: orient(bases), phred: lowestPhred(bases ? found : [...found, ...beside]), partly: false,
      differs: bases.length !== observed.length || ![...bases].every(fits),
    }];
  }));
}
