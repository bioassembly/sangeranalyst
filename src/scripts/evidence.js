// What each read shows at a base of an output, so that a difference from a reference
// can be judged before its trace is opened. Kept DOM-free, like results.js.
import { DELETED, OUTPUT_KEYS, READ_DIRECTIONS, deletedPositions } from './outputs.js';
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
 * the read does not reach. With manual edits, the calls follow the edited FASTA, and `deleted`
 * holds what the read has at the deleted bases before this one.
 */
export function readCalls(result, target, edits) {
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
    [read, skipDeleted(calls.map(call => call && { base: call.base, phred: call.position ? phredAt(read, call.position) : null }), edits)]));
}

const isBase = call => call && call.base !== '-';

function skipDeleted(calls, edits) {
  if (!deletedPositions(edits).length) return calls;
  const kept = [];
  let deleted = [];
  for (const [i, call] of calls.entries()) {
    if (edits.get(i + 1) === DELETED) {
      if (isBase(call)) deleted.push(call);
      continue;
    }
    kept.push(call && deleted.length ? { ...call, deleted } : call);
    deleted = [];
  }
  return kept;
}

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

// Where a read shows a difference, as zero-based FASTA columns from `start` to `end`. A deletion
// lies before column `start`. In a repeat, the gap of a read can be anywhere, so `from` and `to`
// hold the whole repeat, and `expected` gives its base at any column.
function siteOf({ reference, observed, sequenceStart, sequenceEnd }, calls, comparison, orient) {
  const start = observed ? sequenceStart - 1 : sequenceStart, end = observed ? sequenceEnd : start;
  // If the reads agree, they show what an inserted N, ambiguity code, or edited base stands for.
  const calledAt = column => [...new Set(Object.values(calls).map(list => list[column]).filter(isBase).map(call => call.base))];
  const unit = [...orient(observed || reference)].map((base, i) => {
    const called = observed ? calledAt(start + i) : [];
    return called.length === 1 ? called[0] : base;
  });
  const expected = column => unit.at((column - start) % unit.length);
  let from = start, to = end;
  if (!observed || !reference) {
    // An N or an ambiguity code does not end a repeat that goes on in the reference.
    const pairAt = pairedBases(comparison), repeats = column => {
      const [base, wanted] = pairAt(column);
      return base === expected(column) || (wanted === expected(column) && columnType(wanted, base) !== 'substitution');
    };
    while (repeats(from - 1)) from--;
    while (repeats(to)) to++;
  }
  return { start, end, from, to, expected };
}

// The same for several changes side by side. If they change the length, a part of either side can
// repeat in the FASTA next to them, and a gap of a read or a deleted base can be anywhere in it.
function joinedSite({ reference, observed, sequenceStart, sequenceEnd }, comparison, orient) {
  const start = sequenceStart - 1, end = sequenceEnd, pairAt = pairedBases(comparison);
  // Bases by their distance from the start of one side, and on into the FASTA around it.
  const around = side => offset => offset < 0 ? pairAt(start + offset)[0] : side[offset] ?? pairAt(end + offset - side.length)[0];
  let from = start, to = end;
  for (const side of observed.length === reference.length ? [] : [observed, reference].map(orient)) {
    const baseAt = around(side);
    for (let period = 1; period <= side.length; period++) {
      let left = 0, right = side.length;
      while (baseAt(left - 1) && baseAt(left - 1) === baseAt(left - 1 + period)) left--;
      while (baseAt(right) && baseAt(right) === baseAt(right - period)) right++;
      from = Math.min(from, start + left);
      to = Math.max(to, end + right - side.length);
    }
  }
  // A base deleted beyond the repeat has to continue it.
  const added = Math.abs(observed.length - reference.length);
  const expected = column => pairAt(column < from ? column + added : column >= to ? column - added : column)[0];
  return { start, end, from, to, expected };
}

/**
 * What each read shows at one difference, as { forward: { bases, phred, partly, differs }, reverse: null }.
 * `bases` has the direction of the reference, and `phred` is their lowest score. Without a base,
 * the score belongs to the bases beside the place. `partly` marks a read that ends inside the
 * place, and `differs` one that does not have what the FASTA has. A read that does not reach
 * the place is null.
 */
export function differenceEvidence(difference, calls, comparison) {
  const { reference, observed, parts } = difference;
  const orient = bases => comparison.reversed ? reverseComplement(bases) : bases;
  const { start, end, from, to, expected } = parts ? joinedSite(difference, comparison, orient) : siteOf(difference, calls, comparison, orient);
  const listed = orient(observed || reference), sameLength = Boolean(!parts && observed && reference);
  const shared = Array.from({ length: start - from + to - end }, (_, i) => expected(from + i < start ? from + i : from + i - start + end)).join('');
  // Deleted bases before a column. At the far ends of a repeat, they have to continue it.
  const deletedAt = (list, column) => {
    const bases = list[column]?.deleted ?? [];
    const first = column === from && from < start ? from - bases.length : column === to && to > end ? to : null;
    return first === null || bases.every(({ base }, i) => base === expected(first + i)) ? bases : [];
  };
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
    const present = sameLength ? found
      : [...region.flatMap((call, i) => [...deletedAt(list, from + i), ...(isBase(call) ? [call] : [])]), ...deletedAt(list, to)];
    const own = lettersOf(present), likeFasta = found.length === region.length && present.length === region.length;
    const bases = extraBases(own, shared, start - from) ?? (likeFasta ? lettersOf(columns) : own.slice(shared.length));
    const beside = [list.slice(0, from).findLast(isBase), list.slice(to).find(isBase)].filter(Boolean);
    return [read, {
      bases: orient(bases), phred: lowestPhred(bases ? present : [...present, ...beside]), partly: false,
      differs: bases.length !== observed.length || ![...bases].every(fits),
    }];
  }));
}
