import { DELETED } from './outputs.js';
import { baseCodes, extractCleanFasta } from './sequtils.js';

const READ_ROW = /^(forward|reverse(?:_rc)?)(\s+\d+\s+)([ACGTNRYKMSWBDHV-]+)(\s+\d+\s*)$/i;
const escapeHtml = text => String(text).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
const EMPTY_ALIGNMENT = { text: '', identity: '', gaps: '' };

function spanBounds(span, length) {
  return Array.isArray(span) && span.length === 2 && span.every(Number.isSafeInteger)
    && span[0] >= 0 && span[0] < span[1] && span[1] <= length ? { start: span[0], end: span[1] } : null;
}

// Walk the gapped alignment in order using the server's original-read trim span.
function originalReadPosition(row, trim, reversed = false) {
  if (!Array.isArray(trim) || trim.length !== 3 || !trim.every(Number.isSafeInteger)) return () => null;
  const [start, end, length] = trim;
  if (start < 0 || end > length || end - start !== row.replace(/-/g, '').length) return () => null;
  let next = reversed ? end : start + 1;
  return base => {
    if (base === '-') return null;
    const position = next;
    next += reversed ? -1 : 1;
    return position;
  };
}

function tracePositionReaders(forward, reverse, summary) {
  const reverseOrder = ['reverse', 'revcomp'].includes(summary.orientation);
  const knownOrientation = reverseOrder || ['raw', 'complement'].includes(summary.orientation);
  return [
    originalReadPosition(forward, summary.trim_f),
    originalReadPosition(reverse, knownOrientation ? summary.trim_r : null, reverseOrder),
  ];
}

function uncalledTraceSites(sequence, forward, reverse, summary) {
  if (!sequence.includes('N')) return [];
  const [forwardPositionAt, reversePositionAt] = tracePositionReaders(forward, reverse, summary);
  const sites = [];
  for (let column = 0; column < sequence.length; column++) {
    const forwardPosition = forwardPositionAt(forward[column]);
    const reversePosition = reversePositionAt(reverse[column]);
    if (sequence[column] === 'N' && (forwardPosition !== null || reversePosition !== null)) {
      sites.push({ column, forwardPosition, reversePosition, reverseComplemented: false });
    }
  }
  return sites;
}

export function readAssemblyAlignment(summary, outputs) {
  const alignment = summary?.alignment;
  if (alignment?.schema_version !== 1) return null;
  const { forward, reverse } = alignment;
  const full = extractCleanFasta(outputs.consensus_full).seq;
  const length = full.length;
  const row = value => typeof value === 'string' && value.length === length && /^[ACGTNRYKMSWBDHV-]*$/.test(value);
  if (!row(forward) || !row(reverse)) return null;

  const bounds = span => spanBounds(span, length);
  const views = {};
  for (const key of ['consensus_full', 'consensus_strict', 'primer_trim']) {
    const view = alignment.outputs?.[key];
    const sequence = extractCleanFasta(outputs[key]).seq;
    const span = bounds(view?.span);
    if (sequence && (!span || full.slice(span.start, span.end) !== sequence)) return null;
    views[key] = { bounds: sequence ? span : null, sequence,
      notes: Array.isArray(view?.notes) ? view.notes.filter(note => typeof note === 'string') : [] };
  }
  const overlap = bounds(alignment.overlap_span);
  const conflicts = (Array.isArray(alignment.conflicts) ? alignment.conflicts : []).filter(site =>
    overlap && Number.isSafeInteger(site?.column) && site.column >= overlap.start && site.column < overlap.end);
  const uncalled = uncalledTraceSites(full, forward, reverse, summary);
  return { forward, reverse, full, views, conflicts, uncalled, orientation: summary.orientation,
    trim_f: summary.trim_f, trim_r: summary.trim_r,
    overlapPassed: summary.overlap_passed,
    primerSites: { forward: bounds(alignment.primer_sites?.forward), reverse: bounds(alignment.primer_sites?.reverse) } };
}

export function assemblyTraceSite(model, key, position) {
  const bounds = model?.views[key]?.bounds;
  if (!bounds || !Number.isSafeInteger(position) || position < 1 || position > bounds.end - bounds.start) return null;
  const column = bounds.start + position - 1;
  const [forwardPositionAt, reversePositionAt] = tracePositionReaders(model.forward, model.reverse, model);
  let forwardPosition, reversePosition;
  for (let index = 0; index <= column; index++) {
    forwardPosition = forwardPositionAt(model.forward[index]);
    reversePosition = reversePositionAt(model.reverse[index]);
  }
  return { position, forwardPosition, reversePosition, reverseComplemented: false,
    forwardBase: model.forward[column], reverseBase: model.reverse[column] };
}

/** Both reads at every column of an output: { base, position } with a gap as '-', or null beyond the ends of the read. */
export function assemblyReadCalls(model, key) {
  const bounds = model.views[key]?.bounds;
  if (!bounds) return null;
  const readers = tracePositionReaders(model.forward, model.reverse, model);
  const calls = ['forward', 'reverse'].map((read, i) => {
    const row = model[read], first = row.search(/[^-]/), end = row.replace(/-+$/, '').length;
    return [read, [...row].map((base, column) => {
      const position = readers[i](base); // Every column counts, also outside this output.
      return column >= first && column < end ? { base, position } : null;
    }).slice(bounds.start, bounds.end)];
  });
  return Object.fromEntries(calls);
}

/**
 * Where the analysis placed a pair, so the traces can follow it: the orientation, and the .ab1
 * base numbers of both reads for every column. Null without a validated overlap.
 */
export function tracePlacement({ overlapPassed, alignment }) {
  const calls = overlapPassed && alignment && assemblyReadCalls(alignment, 'consensus_full');
  if (!calls) return null;
  const columns = calls.forward.map((call, column) => [call?.position ?? null, calls.reverse[column]?.position ?? null]);
  return [0, 1].every(side => columns.some(positions => positions[side])) ? { orientation: alignment.orientation, columns } : null;
}

export function assemblyOutputView(model, key) {
  const { bounds, sequence } = model.views[key];
  if (!bounds) return { alignment: EMPTY_ALIGNMENT, conflicts: { available: false, rows: [] }, uncalled: [] };
  const { start, end } = bounds;
  const rawPosition = value => Number.isSafeInteger(value) && value > 0 ? value : null;
  const phred = value => Number.isSafeInteger(value) && value >= 0 ? value : null;
  const rows = model.conflicts.filter(site => start <= site.column && site.column < end).map(site => {
    const position = site.column - start + 1;
    return { position, alignmentPosition: position, reverseComplemented: false,
      forwardPosition: rawPosition(site.forward_position), reversePosition: rawPosition(site.reverse_position),
      forwardPhred: phred(site.forward_phred), reversePhred: phred(site.reverse_phred),
      forwardBase: model.forward[site.column], reverseBase: model.reverse[site.column], consensusBase: sequence[position - 1] };
  });
  const uncalled = model.uncalled.filter(site => start <= site.column && site.column < end).map(site => ({
    ...site, position: site.column - start + 1,
  }));
  return { alignment: formatReadSlice(model.forward, model.reverse, bounds, 1, 1,
    ['forward', model.orientation === 'revcomp' ? 'reverse_rc' : 'reverse']), conflicts: { available: true, rows }, uncalled };
}

export function displayAnalysisWarnings(warnings) {
  return warnings.map(warning => /^\s*(?:WARNING:\s*)?(?:Overlap validation failed|No statistically significant overlap found between Forward and Reverse reads)\b/i.test(warning)
    ? 'WARNING: Overlap validation failed.'
    : warning);
}

// Parts of the reads where double peaks continue, in original .ab1 positions.
export function mixedSignals(reads) {
  return Object.entries(reads ?? {}).flatMap(([direction, { mixed_signal: mixed }]) => mixed
    ? [{ direction, first: mixed.first_base, last: mixed.last_base, indelSize: mixed.indel_size }] : []);
}

// Find the part that a warning describes, so the page can open it in the chromatogram.
export function mixedSignalOf(warning, reads) {
  const reader = Object.keys(reads ?? {}).length > 1 ? direction => `${direction} read` : () => 'read';
  return mixedSignals(reads).find(({ direction, first, last }) =>
    warning.includes(`.ab1 bases ${first}–${last} of the ${reader(direction)}`));
}

// Preserve the server's labels, positions, gaps, spacing and match markers.
// Secondary-peak tables, primer matches and report commentary are excluded.
export function extractReadAlignment(report) {
  const lines = String(report || '').split(/\r?\n/);
  const blocks = [];
  for (let i = 0; i < lines.length - 2; i++) {
    const forward = lines[i].match(READ_ROW);
    const reverse = lines[i + 2].match(READ_ROW);
    if (forward?.[1].toLowerCase() !== 'forward' || !reverse || !/^reverse/i.test(reverse[1])) continue;
    if (forward[3].length !== reverse[3].length || !/^[\s|.:]*$/.test(lines[i + 1])) continue;
    blocks.push(lines.slice(i, i + 3).join('\n'));
    i += 2;
  }
  const text = blocks.join('\n\n');
  const metric = label => text ? lines.find(line => line.startsWith(`# ${label}:`))?.replace(/^# [^:]+:\s*/, '').trim() || '' : '';
  return { text, identity: metric('Identity'), gaps: metric('Gaps') };
}

function primerTrimBounds(report, fullReport) {
  const full = extractCleanFasta(fullReport).seq;
  const trimmed = extractCleanFasta(report).seq;
  if (!trimmed) return null;
  const forward = String(report || '').match(/# Forward primer anchored span \[\d+ - (\d+)\]/);
  const reverse = String(report || '').match(/# Reverse primer anchored span \[(\d+) - \d+\]/);
  let start = forward ? Number(forward[1]) : reverse ? Number(reverse[1]) - 1 - trimmed.length : -1;
  let end = reverse ? Number(reverse[1]) - 1 : start + trimmed.length;
  if (start < 0 || end - start !== trimmed.length || full.slice(start, end) !== trimmed) {
    start = full.indexOf(trimmed);
    end = start + trimmed.length;
    if (start < 0 || full.indexOf(trimmed, start + 1) !== -1) return null;
  }
  return { start, end };
}

// Slice existing server alignment columns, retaining oriented-read coordinates.
export function extractPrimerReadAlignment(report, fullReport) {
  const bounds = primerTrimBounds(report, fullReport);
  const alignment = extractReadAlignment(fullReport);
  if (!bounds || !alignment.text) return EMPTY_ALIGNMENT;
  const blocks = alignment.text.split('\n\n');
  const width = blocks.reduce((sum, block) => sum + block.split('\n')[0].match(READ_ROW)[3].length, 0);
  if (width !== extractCleanFasta(fullReport).seq.length) return EMPTY_ALIGNMENT;
  const forwardRows = blocks.map(block => block.split('\n')[0].match(READ_ROW));
  const reverseRows = blocks.map(block => block.split('\n')[2].match(READ_ROW));
  const forward = forwardRows.map(row => row[3]).join('');
  const reverse = reverseRows.map(row => row[3]).join('');
  return formatReadSlice(forward, reverse, bounds, Number(forwardRows[0][2]), Number(reverseRows[0][2]),
    [forwardRows[0][1], reverseRows[0][1]]);
}

function formatReadSlice(forward, reverse, bounds, forwardStart, reverseStart, [forwardLabel, reverseLabel]) {
  let forwardPosition = forwardStart + forward.slice(0, bounds.start).replace(/-/g, '').length;
  let reversePosition = reverseStart + reverse.slice(0, bounds.start).replace(/-/g, '').length;
  let identity = 0, gaps = 0;
  const cropped = [];
  for (let start = bounds.start; start < bounds.end; start += 60) {
    const end = Math.min(bounds.end, start + 60);
    const f = forward.slice(start, end), r = reverse.slice(start, end);
    const markers = [...f].map((base, column) => {
      if (base === '-' || r[column] === '-') { gaps++; return ' '; }
      if (base === r[column]) { identity++; return '|'; }
      return '.';
    }).join('');
    const row = (label, position, bases) => {
      const last = position + bases.replace(/-/g, '').length - 1;
      return `${label.padEnd(12)} ${String(position).padStart(7)} ${bases} ${Math.max(position, last)}`;
    };
    cropped.push([row(forwardLabel, forwardPosition, f), ' '.repeat(21) + markers, row(reverseLabel, reversePosition, r)].join('\n'));
    forwardPosition += f.replace(/-/g, '').length;
    reversePosition += r.replace(/-/g, '').length;
  }
  const length = bounds.end - bounds.start;
  const metric = count => `${count}/${length} (${(100 * count / length).toFixed(1)}%)`;
  return { text: cropped.join('\n\n'), identity: metric(identity), gaps: metric(gaps) };
}

export function renderAlignmentHtml(text, sites = []) {
  const lines = String(text || '').split('\n');
  const byColumn = new Map(sites.map((site, index) => [site.alignmentPosition, { site, index }]));
  let offset = 0;
  const columnClass = (base, opposite) => base === '-' || opposite === '-' ? 'aln-gap'
    : base === 'N' || opposite === 'N' ? 'uncalled' : base !== opposite ? 'aln-mismatch'
    : /[RYKMSWBDHV]/i.test(base) ? 'amb' : '';
  return lines.map((line, i) => {
    const row = line.match(READ_ROW);
    if (!row) {
      const forward = lines[i - 1]?.match(READ_ROW);
      const reverse = lines[i + 1]?.match(READ_ROW);
      if (forward?.[1].toLowerCase() !== 'forward' || !reverse || !/^reverse/i.test(reverse[1])) return escapeHtml(line);
      const start = forward[1].length + forward[2].length;
      return [...line].map((marker, index) => {
        const column = index - start;
        if (column < 0 || column >= forward[3].length) return escapeHtml(marker);
        const className = columnClass(forward[3][column], reverse[3][column]);
        const conflict = byColumn.get(offset + column + 1);
        return className ? `<span class="${className}${conflict ? ' alignment-marker' : ''}"${conflict ? ` data-conflict-index="${conflict.index}"` : ''}>${escapeHtml(marker)}</span>` : escapeHtml(marker);
      }).join('');
    }
    const other = lines[i + (row[1].toLowerCase() === 'forward' ? 2 : -2)]?.match(READ_ROW);
    if (!other || row[3].length !== other[3].length) return escapeHtml(line);
    const bases = [...row[3]].map((base, column) => {
      const opposite = other[3][column];
      const className = columnClass(base, opposite);
      const markup = className ? `<span class="${className}">${base}</span>` : base;
      const conflict = byColumn.get(offset + column + 1);
      return conflict ? conflictButton(markup, conflict.site, conflict.index) : markup;
    }).join('');
    if (/^reverse/i.test(row[1])) offset += row[3].length;
    return escapeHtml(row[1] + row[2]) + bases + escapeHtml(row[4]);
  }).join('\n');
}

export function renderAlignmentStats(alignment) {
  return [['Identity', alignment.identity], ['Gaps', alignment.gaps]].filter(([, value]) => value).map(([label, value]) => {
    const metric = value.match(/^(\d+)\/(\d+)\s+\((\d+(?:\.\d+)?%)\)$/);
    const body = metric
      ? `<strong>${metric[3]}</strong><span>${metric[1]} / ${metric[2]} alignment columns</span>`
      : `<span>${escapeHtml(value)}</span>`;
    return `<div class="alignment-stat"><dt>${label}</dt><dd>${body}</dd></div>`;
  }).join('');
}

function reportReadRows(report) {
  const rows = extractReadAlignment(report).text.split('\n').map(line => line.match(READ_ROW)).filter(Boolean);
  return {
    forward: rows.filter(row => /^forward$/i.test(row[1])).map(row => row[3]).join(''),
    reverse: rows.filter(row => /^reverse/i.test(row[1])).map(row => row[3]).join(''),
  };
}

function mapAnnotations(forward, reverse, sequence) {
  const marks = { forward: [], reverse: [], consensus: [] };
  if (forward.length !== sequence.length || reverse.length !== sequence.length) return marks;
  const sharedStart = Math.max(forward.search(/[^-]/), reverse.search(/[^-]/));
  const sharedEnd = Math.min(forward.replace(/-+$/, '').length, reverse.replace(/-+$/, '').length);
  for (let i = 0; i < sequence.length; i++) {
    const mixed = /[RYKMSWBDHV]/.test(sequence[i]);
    const common = mixed ? 'mixed' : sequence[i] === 'N' || forward[i] === 'N' || reverse[i] === 'N' ? 'uncalled'
      : i < sharedStart || i >= sharedEnd || forward[i] === '-' || reverse[i] === '-' ? ''
      : forward[i] !== reverse[i] ? 'mismatch' : '';
    for (const [read, base] of [['forward', forward[i]], ['reverse', reverse[i]], ['consensus', sequence[i]]]) {
      const type = base === '-' ? i >= sharedStart && i < sharedEnd ? 'gap' : '' : common;
      if (!type) continue;
      const last = marks[read].at(-1);
      if (last?.type === type && last.end === i) last.end++;
      else marks[read].push({ start: i, end: i + 1, type });
    }
  }
  return marks;
}

function renderSequenceMap(rows, length, label, selection = null, { coordinates = 'Full merge', keptLabel = 'Used for consensus' } = {}) {
  const style = (start, end) => `left:${100 * start / length}%;width:${100 * (end - start) / length}%`;
  const hasRetained = rows.some(row => row.className === 'primer-retained');
  const excluded = selection ? [[0, selection.start], [selection.end, length]] : [[0, length]];
  const shading = excluded.filter(([start, end]) => end > start).map(([start, end]) => `<span class="map-excluded" style="${style(start, end)}"></span>`).join('');
  const boundaries = hasRetained ? `<div class="map-boundaries" aria-hidden="true">${shading}${selection ? `<span class="map-selected" style="${style(selection.start, selection.end)}"></span>` : ''}</div>` : '';
  const tracks = rows.map(row => {
    const marks = (row.marks || []).filter(mark => mark.start === mark.end
      ? mark.start >= row.start && mark.start <= row.end
      : mark.start < row.end && mark.end > row.start).map(mark => {
      const start = Math.max(row.start, mark.start), end = Math.min(row.end, mark.end);
      const name = mark.type === 'mixed' ? 'Mixed base' : mark.type === 'uncalled' ? 'Uncalled base' : mark.type === 'gap' ? 'Gap' : 'Mismatch';
      const location = start === end ? `between ${start} and ${start + 1}` : `${start + 1}${end > start + 1 ? '–' + end : ''}`;
      const boundary = start === end ? ' map-boundary-gap' : '';
      return `<span class="map-site map-${mark.type}${boundary}" style="${style(start, end)}" title="${name}: ${coordinates} ${location}"></span>`;
    }).join('');
    const range = row.end > row.start ? `${row.start + 1}–${row.end}` : 'None';
    const track = row.end > row.start ? `<span class="primer-map-segment ${row.className}" style="${style(row.start, row.end)}"></span>${marks}` : '';
    return `<div class="primer-map-row"><span>${row.label}</span><span class="primer-map-track">${track}</span><span>${range}</span></div>`;
  }).join('');
  const primerKey = rows.some(row => row.className === 'primer-binding') ? '<span><i class="primer-binding"></i>Primer</span>' : '';
  const trimKey = hasRetained ? `<span><i class="map-used"></i>${keptLabel}</span><span><i class="map-not-used"></i>Not used</span>` : '';
  const legend = `<div class="map-key" aria-label="Coverage map legend">${trimKey}${primerKey}<span><i class="map-mismatch"></i>Mismatch</span><span><i class="map-mixed"></i>Mixed base</span><span><i class="map-gap"></i>Gap</span><span aria-label="Uncalled bases"><i class="map-uncalled"></i><code class="map-n-key">NNNN</code></span></div>`;
  return `<div class="primer-map" role="group" aria-label="${label}"><div class="sequence-map-body">${tracks}${boundaries}</div><div class="primer-map-axis"><span>${length} bp</span></div>${legend}</div>`;
}

function coverageNotices(model, key, overlapPassed) {
  const notes = [];
  if (overlapPassed === false) notes.push('Overlap validation failed. The map shows the candidate alignment.');
  const label = { consensus_full: 'Full Merge', consensus_strict: 'High Confidence', primer_trim: 'Primer-Trimmed' }[key];
  for (const note of model?.views[key].notes || []) notes.push(`${label} ${note}`);
  return notes.map(note => `<p class="small coverage-note">${escapeHtml(note)}</p>`).join('');
}

export function renderReadCoverageHtml(report, strictReport, model, overlapPassed = model?.overlapPassed) {
  const { forward, reverse } = model || reportReadRows(report);
  const sequence = model?.full ?? extractCleanFasta(report).seq;
  const length = sequence.length;
  if (!length || forward.length !== length || reverse.length !== length) return '';
  const coverage = [];
  const marks = mapAnnotations(forward, reverse, sequence);
  for (const [sequence, label, className, read] of [[forward, 'Forward →', 'read-forward', 'forward'], [reverse, 'Reverse ←', 'read-reverse', 'reverse']]) {
    const start = sequence.search(/[^-]/);
    if (start < 0) continue;
    coverage.push({ label, start, end: sequence.replace(/-+$/, '').length, className, marks: marks[read] });
  }
  const shared = [...forward].flatMap((base, index) => base !== '-' && reverse[index] !== '-' ? [index] : []);
  const strict = extractCleanFasta(strictReport).seq;
  const overlap = shared.length ? { start: shared[0], end: shared.at(-1) + 1 } : null;
  const key = strictReport === undefined ? 'consensus_full' : 'consensus_strict';
  const bounds = model ? model.views[key].bounds : strictReport === undefined ? { start: 0, end: length } : strict && overlap && overlap.end - overlap.start === strict.length
    && extractCleanFasta(report).seq.slice(overlap.start, overlap.end) === strict ? overlap : null;
  const rejected = overlapPassed === false;
  coverage.push({ label: 'Consensus', start: bounds?.start ?? 0, end: bounds?.end ?? 0, className: 'primer-retained', marks: marks.consensus });
  const note = strictReport === undefined || bounds ? '' : `<p class="small coverage-note">${strict ? 'The high-confidence region could not be located reliably on Full merge.' : 'No high-confidence region was retained.'}</p>`;
  return renderSequenceMap(coverage, length, 'Read coverage on Full merge', rejected ? null : bounds) + note + coverageNotices(model, key, overlapPassed);
}

function primerSiteRow(direction, bounds, reverseComplemented) {
  return { direction, ...bounds, reverseComplemented, className: 'primer-binding',
    label: `Primer ${direction[0]} ${reverseComplemented ? '←' : '→'}` };
}

function primerSiteDetails(site, lines, referenceId, referenceLabel) {
  const primerId = `primer_${site.direction[0].toLowerCase()}${site.reverseComplemented ? '_rc' : ''}`;
  const primerLabel = `Primer ${site.direction[0]}${site.reverseComplemented ? ' RC' : ''}`;
  const classes = { gap: 'aln-gap', mismatch: 'aln-mismatch', uncalled: 'uncalled', mixed: 'amb' };
  const blocks = [];
  const marks = [];
  for (let i = 0; i < lines.length - 2; i++) {
    const reference = lines[i].match(/^(consensus|read)\s+(\d+)\s+([ACGTNRYKMSWBDHV-]+)\s+(\d+)\s*$/i);
    const primer = lines[i + 2].match(/^(primer_[fr](?:_rc)?)\s+(\d+)\s+([ACGTNRYKMSWBDHV-]+)\s+(\d+)\s*$/i);
    if (reference?.[1].toLowerCase() !== referenceId || primer?.[1] !== primerId
      || reference[3].length !== primer[3].length || !/^[\s|.:]*$/.test(lines[i + 1])) continue;
    const baseOffset = lines[i].indexOf(reference[3]);
    const markers = lines[i + 1].slice(baseOffset).padEnd(reference[3].length, ' ');
    const types = [...reference[3]].map((base, column) => {
      const opposite = primer[3][column];
      return base === '-' || opposite === '-' ? 'gap' : base === 'N' ? 'uncalled' : markers[column] !== '|' ? 'mismatch'
        : /[RYKMSWBDHV]/.test(base) ? 'mixed' : '';
    });
    const referenceStart = site.start + Number(reference[2]);
    let position = referenceStart - 1;
    for (const [column, type] of types.entries()) {
      const end = position + Number(reference[3][column] !== '-');
      const last = marks.at(-1);
      if (type && (last?.start !== position || last.end !== end)) marks.push({ start: position, end, type });
      position = end;
    }
    const decorate = sequence => [...sequence].map((base, column) => {
      const className = classes[types[column]];
      return className ? `<span class="${className}">${escapeHtml(base)}</span>` : escapeHtml(base);
    }).join('');
    const row = (label, start, bases, end) => `${label.padEnd(12)} ${String(start).padStart(7)} ${bases} ${end}`;
    blocks.push([
      row(referenceLabel, referenceStart, decorate(reference[3]), site.start + Number(reference[4])),
      ' '.repeat(21) + escapeHtml(markers),
      row(primerLabel, primer[2], decorate(primer[3]), primer[4]),
    ].join('\n'));
    i += 2;
  }
  const alignment = blocks.length
    ? `<pre class="alignment-output" tabindex="0" aria-label="${site.direction} primer alignment">${blocks.join('\n\n')}</pre>`
    : '<p class="small">The server did not include a base alignment for this site.</p>';
  return { marks, html: `<div class="primer-site"><h5>${site.direction} primer <span>${site.start + 1}–${site.end}</span></h5>${alignment}</div>` };
}

// Use server anchors and gapped alignments; never re-align primers in the browser.
export function renderPrimerAlignmentHtml(report, fullReport, model, overlapPassed = model?.overlapPassed) {
  const source = String(report || '');
  const full = extractCleanFasta(fullReport).seq;
  const sites = ['Forward', 'Reverse'].flatMap(direction => {
    if (model) {
      const site = model.primerSites[direction.toLowerCase()];
      return site ? [{ direction, start: site.start + 1, end: site.end }] : [];
    }
    const match = source.match(new RegExp(`# ${direction} primer anchored span \\[(\\d+) - (\\d+)\\]`));
    if (!match) return [];
    const start = Number(match[1]), end = Number(match[2]);
    if (start < 1 || end < start || end > full.length) return [];
    return [{ direction, start, end }];
  });
  const primerRows = sites.map(({ direction, start, end }) => primerSiteRow(direction, { start: start - 1, end }, direction === 'Reverse'));
  const span = model ? model.views.primer_trim.bounds : primerTrimBounds(report, fullReport);
  const bounds = span?.start === 0 && span.end === full.length ? null : span;
  if (!primerRows.length && !bounds) return '<p class="small primer-map-note">No primer binding sites to display.</p>';
  const readRows = model || reportReadRows(fullReport);
  const annotations = mapAnnotations(readRows.forward, readRows.reverse, full);
  const reads = [];
  for (const [read, label, className] of [['forward', 'Forward →', 'read-forward'], ['reverse', 'Reverse ←', 'read-reverse']]) {
    const sequence = readRows[read];
    const start = sequence.search(/[^-]/);
    if (sequence.length === full.length && start >= 0) reads.push({ label, read, sequence, start, end: sequence.replace(/-+$/, '').length, className, marks: annotations[read] });
  }
  const rejected = overlapPassed === false;
  const details = primerRows.map(site => {
    const heading = site.direction === 'Forward' ? '# Primer Forward Alignment' : '# Primer Reverse Alignment';
    const section = source.slice(source.indexOf(heading) + heading.length).split(/# Primer (?:Forward|Reverse) Alignment|# No significant secondary|# ==== Significant secondary/)[0];
    const lines = source.includes(heading) ? section.split(/\r?\n/) : [];
    const { marks, html } = primerSiteDetails(site, lines, 'consensus', 'Full merge');
    site.marks = marks;
    return html;
  }).join('');
  // Place primers beside the read covering the binding site. If both cover it
  // equally, use the opposite template strand (F primer on reverse, R on forward).
  const grouped = new Map(reads.map(read => [read, []]));
  const unassigned = [];
  for (const site of primerRows) {
    const preferred = site.direction === 'Forward' ? 'reverse' : 'forward';
    const candidates = reads.map(read => ({ read, covered: read.sequence.slice(site.start, site.end).replace(/-/g, '').length }))
      .filter(candidate => candidate.covered > 0)
      .sort((a, b) => b.covered - a.covered || Number(b.read.read === preferred) - Number(a.read.read === preferred));
    (candidates.length ? grouped.get(candidates[0].read) : unassigned).push(site);
  }
  const orderedRows = [...reads.flatMap(read => [read, ...grouped.get(read)]), ...unassigned];
  if (bounds) orderedRows.push({ label: 'Consensus', ...bounds, className: 'primer-retained', marks: annotations.consensus });
  const map = renderSequenceMap(orderedRows, full.length, `Primer binding sites on the ${full.length}-base full merge`, rejected ? null : bounds);
  const reverseNote = primerRows.some(row => row.direction === 'Reverse') ? ' The reverse primer is reverse-complemented for comparison.' : '';
  return `<p class="small primer-map-note">Binding positions are shown on the Full merge sequence.${reverseNote}</p>`
    + map + coverageNotices(model, 'primer_trim', overlapPassed) + details;
}

export function renderReadPrimerAlignmentHtml(report, readWindow, keptWindow, primerSites) {
  if (!Array.isArray(readWindow) || readWindow.length !== 3 || !Array.isArray(keptWindow) || keptWindow.length !== 3) return '';
  const length = readWindow[2];
  if (!Number.isSafeInteger(length) || keptWindow[2] !== length) return '';
  const read = spanBounds(readWindow.slice(0, 2), length);
  const kept = spanBounds(keptWindow.slice(0, 2), length);
  if (!read || !kept || kept.start < read.start || kept.end > read.end) return '';

  const primers = ['Forward', 'Reverse'].flatMap(direction => {
    const site = primerSites?.[direction.toLowerCase()];
    const bounds = spanBounds(site?.span, length);
    if (!bounds || bounds.start < read.start || bounds.end > read.end) return [];
    const reverseComplemented = site.reverse_complemented;
    const matchesTrim = reverseComplemented === true ? bounds.start === kept.end
      : reverseComplemented === false && bounds.end === kept.start;
    return matchesTrim ? [primerSiteRow(direction, bounds, reverseComplemented)] : [];
  }).sort((a, b) => a.start - b.start);
  if (!primers.length) return '';

  const lines = String(report || '').split(/\r?\n/);
  const details = primers.map(site => {
    const { marks, html } = primerSiteDetails(site, lines, 'read', 'Read');
    site.marks = marks;
    return html;
  }).join('');
  const rows = [{ label: 'Read', ...read, className: 'read-forward' }, ...primers,
    { label: 'Trimmed', ...kept, className: 'primer-retained' }];
  const map = renderSequenceMap(rows, length, 'Primer binding sites on the original chromatogram', kept,
    { coordinates: 'Read', keptLabel: 'Kept bases' });
  const reverseNote = primers.some(site => site.reverseComplemented) ? ' RC means reverse complement.' : '';
  return `<p class="small primer-map-note">Positions refer to the original chromatogram.${reverseNote}</p>` + map + details;
}

function conflictButton(markup, site, index) {
  return `<button type="button" class="conflict-base" data-conflict-index="${index}" title="Inspect consensus base ${site.position} in chromatograms" aria-label="Inspect consensus base ${site.position}: forward ${site.forwardBase}, reverse ${site.reverseBase}">${markup}</button>`;
}

// Add trace navigation without changing sequence text or the clean FASTA export. Positions count the
// bases of the `automatic` sequence. A deleted base is a button without text whose letter comes from
// the stylesheet, so a manual selection copies the same sequence as the export.
export function renderConsensusHtml(fasta, sites = [], uncalled = [], { read = false, mixed = false, edits, automatic = '' } = {}) {
  const byPosition = new Map(sites.map((site, index) => [site.position, { site, index }]));
  const uncalledIndices = new Map(uncalled.map((site, index) => [site.position, index]));
  let position = 0;
  const renderDeleted = () => {
    let markup = '';
    while (edits?.get(position + 1) === DELETED) {
      const action = `Review deleted base ${++position}`;
      markup += `<button type="button" class="trace-base deleted-base" data-consensus-position="${position}"
        data-base="${automatic[position - 1]}" title="${action}" aria-label="${action}"></button>`;
    }
    return markup;
  };
  const renderBase = base => {
    const conflict = byPosition.get(++position);
    const edited = edits?.has(position);
    const className = edited ? 'manual-base' : base === 'N' ? 'uncalled' : /[RYKMSWBDHV]/.test(base) ? 'amb' : '';
    const markup = className ? `<span class="${className}">${base}</span>`
      : conflict ? `<span class="aln-mismatch">${base}</span>` : base;
    if (read && className) return `<button type="button" class="trace-base" data-read-position="${position}"
        title="View ${base} at FASTA base ${position} in the chromatogram" aria-label="View ${base} at FASTA base ${position}">${markup}</button>`;
    if (conflict) return conflictButton(markup, conflict.site, conflict.index);
    const index = uncalledIndices.get(position);
    if (edited || (mixed && className === 'amb')) {
      const action = edited ? `Review edited base ${position}` : `Inspect mixed base ${base} at consensus base ${position}`;
      return `<button type="button" class="trace-base" data-consensus-position="${position}"
        title="${action}" aria-label="${action}">${markup}</button>`;
    }
    return index === undefined ? markup : `<button type="button" class="uncalled-base" data-uncalled-index="${index}"
        title="Inspect uncalled base ${position} in chromatograms" aria-label="Inspect uncalled consensus base ${position}">${markup}</button>`;
  };
  return String(fasta || '').split('\n').map(line => {
    if (!/^[ACGTNRYKMSWBDHV]+$/i.test(line)) return escapeHtml(line);
    return [...line].map(base => renderDeleted() + renderBase(base)).join('') + renderDeleted();
  }).join('\n');
}

export function renderReadFastaLegend(sequence) {
  const shown = new Set(sequence);
  return baseCodes.filter(([code]) => shown.has(code)).map(([code, bases]) =>
    `<li><span class="${code === 'N' ? 'uncalled' : 'amb'}">${code}</span> = ${code === 'N' ? 'Unknown base' : bases}</li>`).join('');
}

// "Position" in a conflict table is one-based in that report's consensus.
// The read positions are already adjusted for Mott trimming by the API.
export function extractConflictSites(report) {
  const source = String(report || '');
  const alignment = extractReadAlignment(source).text;
  const readRows = alignment.split('\n').map(line => line.match(READ_ROW)).filter(Boolean);
  const forward = readRows.filter(row => /^forward$/i.test(row[1])).map(row => row[3]).join('');
  const reverse = readRows.filter(row => /^reverse/i.test(row[1])).map(row => row[3]).join('');
  const shared = [...forward].flatMap((base, index) => base !== '-' && reverse[index] && reverse[index] !== '-' ? [index + 1] : []);
  const reverseComplemented = /R\.ab1_pos (?:refers to the Reverse Complement|counts from the last base)/i.test(source) || /reverse_rc\s+\d/i.test(alignment)
    ? true : /reverse\s+\d/i.test(alignment) ? false : null;
  const rows = [];
  let active = false;
  let available = /#\s*No conflicts\b/i.test(source);
  for (const line of source.split(/\r?\n/)) {
    if (/^#\s*==== Conflicts:/i.test(line)) { active = true; available = true; continue; }
    if (!active) continue;
    if (!line.startsWith('#') || /^#\s*={3,}/.test(line)) { active = false; continue; }
    const row = line.match(/^#\s+(\d+|inbetween\s+\d+-\d+)\s+(\d+|inbetween\s+\d+-\d+)\s+(\d+)\s+([ACGTNRYKMSWBDHV-])\s+(\d+|-)\s+([ACGTNRYKMSWBDHV-])\s+(\d+|-)\s+'?([ACGTNRYKMSWBDHV])'?\s*$/i);
    if (!row) continue;
    const position = Number(row[3]);
    // Single-read overhangs remain shaded as gaps but aren't conflicts to review.
    if (shared.length && (position < shared[0] || position > shared.at(-1))) continue;
    if (row[4] === row[6]) continue;
    rows.push({ position, alignmentPosition: position,
      forwardPosition: /^\d+$/.test(row[1]) ? Number(row[1]) : null,
      reversePosition: /^\d+$/.test(row[2]) ? Number(row[2]) : null,
      forwardBase: row[4], reverseBase: row[6], consensusBase: row[8], reverseComplemented });
  }
  return { available, rows };
}

export function outputConflictSites(report, fullReport, primerTrimmed = false) {
  if (!primerTrimmed) return extractConflictSites(report);
  const source = extractConflictSites(fullReport);
  const bounds = primerTrimBounds(report, fullReport);
  if (!source.available || !bounds) return { available: false, rows: [] };
  return { available: true, rows: source.rows.filter(row => row.position > bounds.start && row.position <= bounds.end)
    .map(row => ({ ...row, position: row.position - bounds.start, alignmentPosition: row.alignmentPosition - bounds.start })) };
}

export function primerTrimRepeatsFullMerge(outputs) {
  const trimmed = extractCleanFasta(outputs.primer_trim).seq;
  return trimmed.length > 0 && trimmed === extractCleanFasta(outputs.consensus_full).seq;
}

export function primerTrimNotice(result, repeatsFullMerge = primerTrimRepeatsFullMerge(result.outputs)) {
  const report = result.outputs.primer_trim;
  if (!report) return '';
  if (repeatsFullMerge) return 'No primer trim was applied. See Full merge for the sequence.';
  if (!extractCleanFasta(report).seq) return 'No primer could be used to trim this result.';
  const used = ['forward', 'reverse'].filter(direction => {
    if (result.alignment) return Boolean(result.alignment.primerSites[direction]);
    const status = result.analysis?.primer_outcomes?.[direction]?.status;
    return status ? status === 'matched' : new RegExp(`^# ${direction} primer anchored span`, 'im').test(report);
  });
  if (used.length === 2) return '';
  if (!used.length) {
    const reason = result.overlapPassed ? 'This sequence keeps the part covered by both reads.' : 'See the map for the bases kept.';
    return `No primer was used for trimming. ${reason}`;
  }
  const other = used[0] === 'forward' ? 'reverse' : 'forward';
  const reason = result.request.primers[other] ? ` The ${other} primer had no single usable match.` : '';
  const boundary = result.overlapPassed ? ' The other end follows the read overlap.' : '';
  return `Only the ${used[0]} primer was used.${reason}${boundary}`;
}

// Read each output's own report: primer-trimmed peak positions are already
// remapped by the API and must not be borrowed from the full-merge summary.
export function extractSecondaryPeaks(report) {
  const results = {
    forward: { status: 'unavailable', rows: [], note: '' },
    reverse: { status: 'unavailable', rows: [], note: '' },
  };
  let active = null;
  for (const line of String(report || '').split(/\r?\n/)) {
    const heading = line.match(/^#\s*==== Significant secondary peaks in (Forward|Reverse) Chromatogram:/i);
    const empty = line.match(/^#\s*No significant secondary peak in "(Forward|Reverse) Chromatogram"/i);
    const unscreened = line.match(/^#\s*Secondary-peak screening unavailable for "(Forward|Reverse) Chromatogram"/i);
    const partial = line.match(/^#\s*Secondary-peak screening partial for "(Forward|Reverse) Chromatogram": (\d+) of (\d+) read bases screened\.( No significant secondary peaks in the screened bases\.)?$/i);
    if (partial) {
      results[partial[1].toLowerCase()].coverage = { screened: partial[2], total: partial[3], noPeaks: Boolean(partial[4]) };
      active = null;
      continue;
    }
    if (unscreened) {
      results[unscreened[1].toLowerCase()].status = 'unscreened';
      active = null;
      continue;
    }
    if (heading || empty) {
      active = (heading || empty)[1].toLowerCase();
      results[active].status = heading ? 'detected' : 'none';
      if (empty) active = null;
      continue;
    }
    if (!active) continue;
    if (/^#\s*(?:={3,}|====)/.test(line) || !line.startsWith('#')) {
      active = null;
      continue;
    }
    if (/^#\s*Note:/.test(line)) {
      results[active].note = line.replace(/^#\s*Note:\s*/, '');
      continue;
    }
    const row = line.match(/^#\s+(\d+)\s+(\d+)\s+([ACGTNRYKMSWBDHV])\s+([ACGTNRYKMSWBDHV])\s+(\d+(?:\.\d+)?)\s*$/i);
    if (row) results[active].rows.push({ tracePosition: row[1], position: row[2], primary: row[3], secondary: row[4], percentage: row[5] });
  }
  for (const section of Object.values(results)) {
    if (section.coverage) section.status = 'partial';
    else if (section.status === 'detected' && section.rows.length === 0) section.status = 'unavailable';
  }
  return results;
}

export function renderSecondaryPeaksHtml(report, readDirection, readLabel) {
  const sections = Object.entries(extractSecondaryPeaks(report)).filter(([direction]) => !readDirection || direction === readDirection);
  const label = direction => readLabel || (direction === 'forward' ? 'Forward' : 'Reverse');
  const rows = sections.flatMap(([direction, section]) => section.rows.map(row =>
    `<tr><th scope="row">${label(direction)}</th><td>${row.tracePosition}</td><td>${row.position}</td><td>${row.primary}</td><td class="peak-base">${row.secondary}</td><td>${row.percentage}%</td></tr>`));
  const positionLabel = readDirection ? 'Read position' : 'Consensus position';
  const table = rows.length ? `<div class="peak-table-wrap" tabindex="0" aria-label="Secondary peak results"><table class="peak-table"><caption>Detected secondary peaks</caption><thead><tr><th scope="col">Read</th><th scope="col">Trace position</th><th scope="col">${positionLabel}</th><th scope="col">Primary base</th><th scope="col">Secondary base</th><th scope="col">Peak ratio</th></tr></thead><tbody>${rows.join('')}</tbody></table></div>` : '';
  const messages = {
    none: 'no significant secondary peaks detected.',
    unscreened: 'secondary peaks could not be screened in this output.',
    unavailable: 'secondary-peak results were not included in this report.',
  };
  const notices = sections.filter(([, section]) => section.status !== 'detected').map(([direction, section]) => {
    const { coverage } = section;
    const noPeaks = coverage?.noPeaks && !section.rows.length ? ' No significant secondary peaks in the screened bases.' : '';
    const message = coverage
      ? `screened ${coverage.screened} of ${coverage.total} read bases in this output.${noPeaks}`
      : messages[section.status];
    return `<p class="small peak-status">${label(direction)}: ${message}</p>`;
  }).join('');
  const note = sections.filter(([, section]) => section.note).map(([, section]) =>
    `<p class="small peak-status">${escapeHtml(section.note)}</p>`).join('');
  const hint = rows.length ? '<p class="small peak-scroll-hint">Scroll the table sideways for bases and peak ratios →</p>' : '';
  return table + hint + notices + note;
}
