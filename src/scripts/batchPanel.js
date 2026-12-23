// Batch mode controls: the sample list, the run, and the ZIP download.
// The trace and result views stay in app.js, which passes in the functions used here.
import {
  MAX_SAMPLES, arrangeSamples, batchFiles, clearResult, compareSample, createSample, editCount, filesFromEntries,
  orderReads, pairName, repeatedNames, runSamples, sampleFacts,
} from './batch.js';
import { describeVerdict } from './referenceReport.js';
import { sha256 } from './runstate.js';
import { isChromatogramName, withoutExtension } from './sequtils.js';
import { createZip } from './zip.js';

const MAX_FILE_BYTES = 5_000_000;
const MAX_LISTED_REJECTIONS = 10;
const MAX_REPORTED_REQUESTS = 5;

const count = (n, one, many = `${one}s`) => `${n.toLocaleString('en-US')} ${n === 1 ? one : many}`;
const stem = file => withoutExtension(file.name);
const fileKey = ({ name, size, lastModified }) => `${size}/${lastModified}/${name}`;
const defaultName = ({ reads }) => (reads.length > 1 ? pairName(...reads) : stem(reads[0]));

function make(tag, { data = {}, label, ...properties } = {}, ...children) {
  const node = Object.assign(document.createElement(tag), properties);
  Object.assign(node.dataset, data);
  if (label) node.setAttribute('aria-label', label);
  node.append(...children);
  return node;
}

async function chromatogramProblem(file) {
  if (!isChromatogramName(file.name)) return 'Not an .ab1 or .abi file.';
  if (file.size > MAX_FILE_BYTES) return 'Larger than 5 MB.';
  try {
    if (await file.slice(0, 4).text() !== 'ABIF') return 'Missing ABIF signature.';
  } catch {
    return 'The file could not be read.';
  }
  return null;
}

export function attachBatchPanel({
  analyze, applyInputs, download, errorMessage, focusInvalidInput, inputKey, markStale,
  readInputs, readRange, restoreResult, setBusy, setStatus, showReference, showSample,
}) {
  const byId = id => document.getElementById(id);
  const panel = byId('batchPanel'), list = byId('batchList'), fileInput = byId('batchFiles');
  const tableWrap = byId('batchTableWrap'), table = byId('batchTable'), rejectedBox = byId('batchRejected');
  const heading = byId('batchHeading'), status = byId('batchStatus'), progress = byId('batchProgress');
  const analyzeButton = byId('batchAnalyzeBtn'), stopButton = byId('batchStopBtn');
  const downloadButton = byId('batchDownloadBtn'), clearButton = byId('batchClearBtn');
  const referenceButton = byId('batchReferenceBtn');
  const sampleBar = byId('batchSampleBar'), runOpenButton = byId('batchRunOpenBtn');
  const format = byId('batchFormat'), demoButton = byId('loadDemoBtn');
  const previousButton = byId('batchPreviousBtn'), nextButton = byId('batchNextBtn');

  let samples = [];
  let opened = null; // sample selected for the trace and result views
  let shown = null; // sample whose result is visible there
  let pairing = null; // one-file sample choosing its mate
  let active = false;
  let busy = false;
  let controller = null; // present while samples are being analyzed
  let notice = '';
  let reference = null; // compared with every sample
  const hashes = new WeakMap();
  const measured = new WeakMap();
  const compared = new WeakMap();
  const drawn = new WeakMap();
  // Narrow screens show rows as cards, which can drop the native table roles.
  for (const [selector, role] of [['thead, tbody', 'rowgroup'], ['tr', 'row'], ['thead th', 'columnheader']]) {
    for (const node of table.querySelectorAll(selector)) node.setAttribute('role', role);
  }
  table.setAttribute('role', 'table');

  // ---- Which results match the current inputs ----
  function sampleKey(sample, shared = inputKey()) {
    const ranges = sample.reads.map(file => {
      try { return readRange(file); } catch { return 'incomplete'; }
    });
    return JSON.stringify([shared, ranges]);
  }
  const isCurrent = (sample, shared) => sample.state === 'done' && sample.inputs === sampleKey(sample, shared);

  // ---- Table ----
  const BUTTONS = {
    open: { text: 'Open', title: 'Show the chromatograms and results', label: name => `Open ${name}` },
    swap: { text: '⇅', title: 'Swap forward and reverse', label: name => `Swap the forward and reverse reads of ${name}` },
    split: { text: 'Split', title: 'Make two separate samples', label: name => `Split ${name} into two samples` },
    pair: { text: 'Pair', title: 'Pair with another read', label: name => `Pair ${name} with another read` },
    join: { text: 'Pair', title: 'Pair with the chosen read', label: name => `Pair ${name} with the chosen read` },
    cancel: { text: 'Cancel', title: 'Keep as a single read', label: name => `Cancel pairing ${name}` },
    remove: { text: '✕', title: 'Remove from the list', label: name => `Remove ${name}` },
  };

  function buildRow(sample) {
    const { id, name, reads } = sample;
    const paired = reads.length > 1;
    const singles = samples.filter(other => other !== sample && other.reads.length === 1);
    const button = action => make('button', {
      type: 'button', className: 'result-btn', textContent: BUTTONS[action].text, title: BUTTONS[action].title,
      label: BUTTONS[action].label(name), data: { action },
    });
    const actions = make('div', { className: 'batch-actions' });
    if (pairing === sample) {
      const select = make('select', { label: `Other read for ${name}`, data: { action: 'mate' } });
      for (const other of singles) select.add(new Option(other.reads[0].name, other.id));
      actions.append(select, button('join'), button('cancel'));
    } else {
      actions.append(button('open'), ...(paired ? [button('split')] : singles.length ? [button('pair')] : []), button('remove'));
    }

    const files = reads.map((file, index) => make('div', { className: 'batch-file' },
      make('span', { className: 'batch-direction', textContent: paired ? ['F', 'R'][index] : 'Read', title: paired ? ['Forward read', 'Reverse read'][index] : 'Runs as a single read' }),
      make('span', { textContent: file.name })));
    const readList = make('div', { className: 'batch-files' }, make('div', {}, ...files), ...(paired ? [button('swap')] : []));
    const cell = (tag, column, ...children) => {
      const node = make(tag, { className: `batch-${column}` }, ...children);
      node.setAttribute('role', tag === 'th' ? 'rowheader' : 'cell');
      return node;
    };
    const row = make('tr', { data: { sample: id } },
      cell('th', 'name', make('input', { type: 'text', value: name, maxLength: 80, autocomplete: 'off', spellcheck: false, label: 'Sample name', data: { action: 'rename' } })),
      cell('td', 'reads', readList, make('div', { className: 'batch-notes' })),
      cell('td', 'result'),
      cell('td', 'controls', actions));
    row.querySelector('th').scope = 'row';
    row.setAttribute('role', 'row');
    return row;
  }

  function factsOf(sample) {
    const known = measured.get(sample);
    if (known?.result === sample.result && known.edits === sample.edits) return known.facts;
    const facts = sampleFacts(sample);
    measured.set(sample, { result: sample.result, edits: sample.edits, facts });
    return facts;
  }

  // A long reference takes a moment to compare, so drawing a row never starts that work.
  function comparisonOf(sample, compute = false) {
    const { result, edits } = sample;
    if (!reference || !result) return null;
    const known = compared.get(sample);
    if (known?.reference === reference && known.result === result && known.edits === edits) return known;
    if (!compute) return null;
    compared.set(sample, { reference, result, edits, ...compareSample(sample, reference) });
    return compared.get(sample);
  }

  // Compare one sample at a time and let the page respond in between.
  async function setReference(next) {
    reference = next;
    refresh();
    for (const sample of [...samples]) {
      if (!next || reference !== next) return;
      if (!sample.result || comparisonOf(sample)) continue;
      comparisonOf(sample, true);
      updateRow(sample);
      await new Promise(resolve => { setTimeout(resolve); });
    }
  }

  function referenceLine(sample) {
    const known = comparisonOf(sample);
    if (!known) return '';
    const { id, comparison, unaligned } = known;
    if (!comparison) return id ? 'Reference: no match' : 'Reference: skipped';
    const line = `Reference: ${describeVerdict(comparison)}${unaligned ? `, ${count(unaligned, 'base')} not aligned` : ''}`;
    return line.replace(/([^,:]) /g, '$1\u00a0'); // The narrow column breaks between the parts, not inside "1 variant".
  }

  const rowOf = sample => table.tBodies[0].querySelector(`tr[data-sample="${sample.id}"]`);

  // Facts that every row needs, collected once per update of the list.
  function listContext() {
    const copies = new Map(), first = new Map();
    for (const file of samples.flatMap(sample => sample.reads)) {
      const hash = hashes.get(file);
      if (!hash) continue;
      if (!first.has(hash)) first.set(hash, file);
      else {
        copies.set(file, first.get(hash));
        if (!copies.has(first.get(hash))) copies.set(first.get(hash), file);
      }
    }
    return { inputs: inputKey(), repeated: repeatedNames(samples), copies };
  }

  function notesFor(sample, { repeated, copies }) {
    return [
      sample.note,
      repeated.has(sample) && 'Another sample has the same name.',
      ...sample.reads.map(file => copies.has(file) && `${file.name} has the same contents as ${copies.get(file).name}.`),
    ].filter(Boolean);
  }

  function resultLines(sample, { inputs }) {
    if (sample.state === 'analyzing') return ['active', 'Analyzing…'];
    if (sample.state === 'failed') return ['failed', 'Failed', sample.message];
    if (!sample.result) return ['', 'Waiting'];
    if (!isCurrent(sample, inputs)) return ['review', 'Out of date'];
    const facts = factsOf(sample);
    const size = (label, sequence) => (sequence ? [`${label}: ${sequence.bases.toLocaleString('en-US')} bp, ${sequence.uncalled} N`] : []);
    const extra = [
      facts.conflicts ? count(facts.conflicts, 'conflict') : '',
      facts.mixed ? count(facts.mixed, 'mixed base') : '',
      facts.warnings.length ? count(facts.warnings.length, 'warning') : '',
      facts.edits ? count(facts.edits, 'edit') : '',
    ].filter(Boolean).join(', ');
    const lines = facts.status === 'single read' ? [...size('Primary calls', facts.read), ...size('Primer trimmed', facts.primerTrimmed)]
      : facts.status === 'assembled' ? [...size('High confidence', facts.strict), ...size('Full merge', facts.full), ...size('Primer trimmed', facts.primerTrimmed)]
      : size('Candidate merge', facts.candidate);
    const title = { 'single read': 'Single read', assembled: 'Assembled' }[facts.status] || 'Overlap not validated';
    const mixed = facts.mixedSignals.map(({ direction, first }) =>
      `Double peaks continue from base ${first}${facts.status === 'single read' ? '' : ` of the ${direction} read`}`);
    return [facts.status === 'overlap not validated' || mixed.length ? 'review' : 'done', title, ...lines, extra, ...mixed, referenceLine(sample)];
  }

  function updateRow(sample, context = listContext()) {
    const row = rowOf(sample);
    if (!row) return;
    const [tone, title, ...lines] = resultLines(sample, context);
    const notes = notesFor(sample, context);
    const content = JSON.stringify([tone, title, lines, notes, sample === opened]);
    if (drawn.get(row) === content) return;
    drawn.set(row, content);
    row.querySelector('.batch-result').replaceChildren(
      make('strong', { textContent: title, className: 'batch-state', data: { tone } }),
      ...lines.filter(Boolean).map(textContent => make('div', { textContent })));
    row.querySelector('.batch-notes').replaceChildren(...notes.map(textContent => make('div', { textContent })));
    if (sample === opened) row.setAttribute('aria-current', 'true');
    else row.removeAttribute('aria-current');
  }

  function renderRows() {
    const isSingle = sample => sample.reads.length === 1;
    if (!samples.includes(pairing) || samples.filter(isSingle).length < 2) pairing = null;
    table.tBodies[0].replaceChildren(...samples.map(buildRow));
    refresh();
  }

  function focusRow(sample, action = 'open') {
    const row = sample && rowOf(sample);
    (row?.querySelector(`[data-action="${action}"]`) ?? row?.querySelector('[data-action="open"]') ?? heading).focus({ preventScroll: true });
  }

  // ---- Everything that depends on the current state ----
  function refresh() {
    const pairs = samples.filter(sample => sample.reads.length > 1).length;
    const singles = samples.length - pairs;
    const parts = [pairs && count(pairs, 'read pair'), singles && count(singles, 'single read')].filter(Boolean);
    // The naming help and the demo are for an empty list. The help can be opened again.
    if (list.hidden === Boolean(samples.length)) format.open = !samples.length;
    demoButton.hidden = active && samples.length > 0;
    list.hidden = !samples.length;
    heading.textContent = count(samples.length, 'sample');
    byId('batchCount').textContent = parts.join(' and ');
    const context = listContext();
    for (const sample of samples) updateRow(sample, context);

    const outdated = samples.filter(sample => sample.result && !isCurrent(sample, context.inputs)).length;
    const missing = samples.filter(sample => !sample.result).length;
    const failed = samples.filter(sample => sample.state === 'failed').length;
    const left = outdated + missing;
    const locked = busy || Boolean(controller);
    analyzeButton.disabled = locked || !left;
    analyzeButton.textContent = !samples.length ? 'Analyze samples' : !left ? 'All samples analyzed'
      : left === failed ? `Retry ${count(left, 'failed sample')}`
      : `Analyze ${count(left, left === samples.length ? 'sample' : 'remaining sample')}`;
    stopButton.hidden = !controller;
    stopButton.disabled = !controller || controller.signal.aborted;
    downloadButton.disabled = locked || outdated > 0 || missing === samples.length;
    referenceButton.disabled = locked || missing === samples.length;
    referenceButton.textContent = reference ? 'Show the reference' : 'Align to a reference';
    clearButton.disabled = locked;
    fileInput.disabled = locked;
    progress.hidden = !controller;

    if (!controller) {
      const hints = [notice, reference && missing < samples.length && `${pairs ? 'Full merge aligned' : 'Aligned'} to ${reference.name}.`];
      if (outdated) hints.push(`Inputs changed after ${count(outdated, 'sample was', 'samples were')} analyzed. Analyze again before downloading.`);
      else if (missing && missing < samples.length) hints.push(`The ZIP covers the finished samples and lists ${missing} without a result.`);
      status.textContent = hints.filter(Boolean).join(' ');
    }

    const position = samples.indexOf(opened);
    sampleBar.hidden = !active || position < 0;
    if (position >= 0) {
      byId('batchSampleTitle').textContent = `${opened.name} (sample ${position + 1} of ${samples.length})`;
      runOpenButton.hidden = isCurrent(opened, context.inputs);
      runOpenButton.disabled = locked;
      runOpenButton.textContent = opened.state === 'analyzing' ? 'Analyzing…' : 'Analyze this sample';
      previousButton.disabled = locked || position === 0;
      nextButton.disabled = locked || position === samples.length - 1;
    }
  }

  // ---- Files ----
  function showRejected(rejected) {
    rejectedBox.hidden = !rejected.length;
    if (!rejected.length) { rejectedBox.replaceChildren(); return; }
    const items = rejected.slice(0, MAX_LISTED_REJECTIONS).map(([name, reason]) => make('li', {}, make('strong', { textContent: name }), ` ${reason}`));
    if (rejected.length > items.length) items.push(make('li', { textContent: `${rejected.length - items.length} more` }));
    rejectedBox.replaceChildren(make('p', { textContent: `${count(rejected.length, 'file was', 'files were')} not added.` }), make('ul', {}, ...items));
  }

  async function addFiles(source) {
    if (busy) return;
    setBusy(true);
    const accepted = [], rejected = [];
    try {
      const known = new Set(samples.flatMap(sample => sample.reads).map(fileKey));
      let repeated = 0;
      for (const file of await source) {
        const problem = await chromatogramProblem(file);
        if (problem) rejected.push([file.name, problem]);
        else if (known.has(fileKey(file))) repeated++;
        else {
          known.add(fileKey(file));
          accepted.push(file);
        }
      }
      const openReads = opened?.reads, listed = new Set(samples);
      samples = arrangeSamples(samples, accepted);
      // New samples come last. Those already in the list stay, even if splitting pairs made it longer.
      const listedNow = samples.filter(sample => listed.has(sample)).length;
      const excess = samples.splice(Math.max(MAX_SAMPLES, listedNow)).flatMap(sample => sample.reads);
      for (const file of excess) rejected.push([file.name, `The list holds up to ${MAX_SAMPLES} samples.`]);
      const added = accepted.length - excess.length;
      notice = [added && `Added ${count(added, 'file')}.`, repeated && `${count(repeated, 'file is', 'files are')} already in the list.`].filter(Boolean).join(' ');
      pairing = null;
      renderRows();
      showRejected(rejected);
      // A mate that arrived for the open sample changes what the views below should show.
      if (opened && (!samples.includes(opened) || opened.reads !== openReads)) open(samples.includes(opened) ? opened : null, false);
    } catch {
      setStatus('The dropped files could not be read. Try selecting them instead.', true);
    } finally {
      setBusy(false);
    }
    // Compare contents after the list is usable, one file at a time to limit memory.
    for (const file of accepted) {
      if (!hashes.has(file)) hashes.set(file, await file.arrayBuffer().then(sha256).catch(() => null));
    }
    refresh();
  }

  fileInput.addEventListener('click', () => { fileInput.value = ''; }); // allow selecting a removed file again
  fileInput.addEventListener('change', () => addFiles([...fileInput.files]));

  function drop(event) {
    const { items = [], files = [] } = event.dataTransfer || {};
    const entries = [...items].map(item => item.webkitGetAsEntry?.()).filter(Boolean);
    if (!files.length && !entries.length) return; // text dragged into a field
    const relevant = entries.some(entry => entry.isDirectory) || [...files].some(file => isChromatogramName(file.name));
    // Let the browser put a FASTA file into the primer field under the pointer.
    if (!relevant && event.target.closest?.('input[type="file"]') && !panel.contains(event.target)) return;
    event.preventDefault();
    addFiles(entries.length ? filesFromEntries(entries) : [...files]);
  }

  // ---- Opening a sample ----
  async function open(sample, focus = true) {
    opened = sample;
    shown = null;
    refresh();
    if (focus && sample) {
      sampleBar.focus({ preventScroll: true });
      sampleBar.scrollIntoView({ block: 'start', behavior: 'instant' });
    }
    if (!await showSample(sample) || opened !== sample) return;
    shown = sample;
    if (!isCurrent(sample)) markStale();
  }

  previousButton.addEventListener('click', () => open(samples[samples.indexOf(opened) - 1]));
  nextButton.addEventListener('click', () => open(samples[samples.indexOf(opened) + 1]));
  runOpenButton.addEventListener('click', () => run([opened], sampleBar));
  byId('batchBackBtn').addEventListener('click', () => {
    list.scrollIntoView({ block: 'start', behavior: 'instant' });
    keepRowVisible(opened);
    focusRow(opened);
  });

  referenceButton.addEventListener('click', async () => {
    const sample = opened?.result ? opened : samples.find(({ result }) => result);
    if (sample !== shown) await open(sample, false);
    if (sample === shown) showReference();
  });

  // ---- Editing the list ----
  // A result can be computed again. Manual edits cannot, so ask before discarding them.
  function mayDiscardEdits(targets) {
    const edited = targets.filter(sample => editCount(sample.edits)).length;
    return !edited || confirm(`This removes your manual edits in ${count(edited, 'sample')}. Continue?`);
  }

  function replaceSample(sample, ...next) {
    samples.splice(samples.indexOf(sample), 1, ...next);
  }

  const actions = {
    open: sample => open(sample),
    swap(sample) {
      sample.reads = [...sample.reads].reverse();
      clearResult(sample);
      renderRows();
      focusRow(sample, 'swap');
      if (sample === opened) open(sample, false);
    },
    split(sample) {
      const [first, second] = sample.reads.map(file => createSample([file], stem(file), true));
      replaceSample(sample, first, second);
      renderRows();
      focusRow(first);
      if (sample === opened) open(null);
    },
    pair(sample) {
      pairing = sample;
      renderRows();
      focusRow(sample, 'mate');
    },
    join(sample) {
      const id = rowOf(sample).querySelector('select').value;
      pairSamples(sample, samples.find(other => String(other.id) === id));
    },
    cancel(sample) {
      pairing = null;
      renderRows();
      focusRow(sample, 'pair');
    },
    remove(sample) {
      const next = samples[samples.indexOf(sample) + 1] ?? samples[samples.indexOf(sample) - 1];
      replaceSample(sample);
      if (!samples.length) notice = '';
      renderRows();
      if (next) focusRow(next, 'remove');
      else fileInput.focus();
      if (sample === opened) open(null);
    },
  };

  function pairSamples(sample, mate) {
    const reads = orderReads(sample.reads[0], mate.reads[0]);
    const renamed = [sample, mate].find(item => item.renamed);
    clearResult(sample);
    Object.assign(sample, { reads, note: '', locked: true, renamed: Boolean(renamed), name: renamed?.name ?? pairName(...reads) });
    samples = samples.filter(other => other !== mate);
    pairing = null;
    renderRows();
    focusRow(sample);
    if (opened === sample) open(sample, false);
    else if (opened === mate) open(null);
  }

  const sampleAt = node => samples.find(sample => String(sample.id) === node.closest('tr')?.dataset.sample);

  table.addEventListener('click', event => {
    const button = event.target.closest('button[data-action]');
    const sample = button && !busy && sampleAt(button);
    if (!sample) return;
    const { action } = button.dataset;
    if (['swap', 'split', 'remove'].includes(action) && !mayDiscardEdits([sample])) return;
    if (action !== 'open') notice = '';
    actions[action](sample);
  });
  table.addEventListener('keydown', event => {
    if (event.key === 'Escape' && pairing && sampleAt(event.target) === pairing) actions.cancel(pairing);
  });
  table.addEventListener('change', event => {
    const sample = !busy && event.target.matches('input') && sampleAt(event.target);
    if (!sample) return;
    const name = event.target.value.replace(/\s+/g, ' ').trim();
    Object.assign(sample, { name: name || defaultName(sample), renamed: Boolean(name) });
    // Update in place: rebuilding the row here would lose the click or Tab that ended the edit.
    event.target.value = sample.name;
    for (const button of rowOf(sample).querySelectorAll('button')) {
      button.setAttribute('aria-label', BUTTONS[button.dataset.action].label(sample.name));
    }
    refresh();
  });
  // Changes to the list are not changes to the primers or settings of an open result.
  for (const type of ['input', 'change']) panel.addEventListener(type, event => event.stopPropagation());

  clearButton.addEventListener('click', () => {
    if (samples.some(sample => sample.result) && !confirm('Remove all samples and their results?')) return;
    samples = [];
    notice = '';
    pairing = null;
    showRejected([]);
    renderRows();
    open(null);
    fileInput.focus();
  });

  // ---- Running ----
  const warnBeforeLeaving = event => {
    event.preventDefault();
    event.returnValue = '';
  };

  function keepRowVisible(sample) {
    const row = rowOf(sample);
    if (!row) return;
    const top = row.offsetTop - table.tHead.offsetHeight, bottom = row.offsetTop + row.offsetHeight;
    if (top < tableWrap.scrollTop) tableWrap.scrollTop = top;
    else if (bottom > tableWrap.scrollTop + tableWrap.clientHeight) tableWrap.scrollTop = bottom - tableWrap.clientHeight;
  }

  async function run(targets, returnFocus = heading) {
    if (busy || controller || !targets.length || !mayDiscardEdits(targets)) return;
    setStatus('');
    if (pairing) { pairing = null; renderRows(); }
    showRejected([]);
    setBusy(true);
    let shared;
    try {
      shared = await readInputs();
      applyInputs(shared.settings);
    } catch (error) {
      setStatus(errorMessage(error), true);
      setBusy(false);
      focusInvalidInput();
      return;
    }

    controller = new AbortController();
    const { signal } = controller;
    window.addEventListener('beforeunload', warnBeforeLeaving);
    progress.max = targets.length;
    progress.value = 0;
    refresh();
    if (returnFocus === heading) {
      list.scrollIntoView({ block: 'start', behavior: 'instant' });
      stopButton.focus({ preventScroll: true });
    }

    const { outcome, message } = await runSamples(targets, {
      signal,
      errorMessage,
      send: async sample => {
        const [forward, reverse] = sample.reads;
        const settings = { ...shared.settings };
        for (const [index, file] of sample.reads.entries()) {
          const range = readRange(file);
          if (range) settings[index ? 'trimR' : 'trimF'] = range;
        }
        const inputs = sampleKey(sample);
        const request = {
          files: { forward, ...(reverse && { reverse }) },
          filenames: { forward: forward.name, reverse: reverse?.name },
          primers: shared.primers,
          settings,
        };
        return { inputs, result: await analyze(request, signal) };
      },
      onChange(sample, index) {
        if (sample.state === 'done') comparisonOf(sample, true);
        updateRow(sample);
        keepRowVisible(sample);
        if (sample === opened) refresh();
        if (sample.state === 'analyzing') status.textContent = `Analyzing ${index + 1} of ${targets.length}: ${sample.name}`;
        else progress.value = index + 1;
      },
    });

    window.removeEventListener('beforeunload', warnBeforeLeaving);
    controller = null;
    const failed = targets.filter(sample => sample.state === 'failed').length;
    const finished = targets.filter(sample => isCurrent(sample)).length;
    const tally = `${finished} of ${count(targets.length, 'sample')} analyzed${failed ? `, ${failed} failed` : ''}.`;
    notice = outcome === 'paused' ? `Paused: ${message} ${tally}` : outcome === 'stopped' ? `Stopped. ${tally}` : tally;
    const focusWasOnStop = document.activeElement === stopButton || document.activeElement === document.body;
    setBusy(false);
    if (outcome === 'finished') tableWrap.scrollTop = 0;
    if (focusWasOnStop) returnFocus.focus({ preventScroll: true });
    if (targets.includes(opened)) open(opened, false);
  }

  analyzeButton.addEventListener('click', () => {
    // Samples that got no answer last time go last, so one of them cannot hold up the others.
    const left = samples.filter(sample => !isCurrent(sample));
    run([...left.filter(sample => !sample.unanswered), ...left.filter(sample => sample.unanswered)]);
  });
  stopButton.addEventListener('click', () => {
    controller?.abort();
    refresh();
  });

  downloadButton.addEventListener('click', () => {
    if (busy) return;
    const { settings: { trimF, trimR, ...settings }, primers } = samples.find(sample => sample.result).result.request;
    const now = new Date();
    const date = [now.getFullYear(), now.getMonth() + 1, now.getDate()].map(part => String(part).padStart(2, '0')).join('-');
    try {
      const files = batchFiles(samples, { created: now, settings, primers, reference, compare: sample => comparisonOf(sample, true) });
      download(createZip(files, now), `SangerAnalyst-batch-${date}.zip`, 'application/zip');
    } catch (error) {
      setStatus(error.message, true);
    }
  });

  return {
    addFiles,
    drop,
    setActive(next) {
      active = next;
      panel.hidden = !next;
      analyzeButton.hidden = !next;
      refresh();
      if (next) open(opened, false);
    },
    setBusy(next) {
      busy = next;
      refresh();
    },
    // Primers, settings, or a read range changed. Going back to the earlier values makes results valid again.
    inputsChanged() {
      if (busy) return;
      notice = '';
      refresh();
      if (shown && shown === opened && isCurrent(shown)) restoreResult();
    },
    saveEdits(edits) {
      if (!shown || shown !== opened) return;
      shown.edits = new Map([...edits].map(([id, changes]) => [id, new Map(changes)]));
      comparisonOf(shown, true);
      updateRow(shown);
    },
    setReference,
    // Analyses that a problem report may be about: the open sample and the failed ones.
    requestIds() {
      const ids = [opened, ...samples].map((sample, i) => sample?.requestId || (i === 0 && sample?.result?.analysis?.request_id));
      return [...new Set(ids.filter(Boolean))].slice(0, MAX_REPORTED_REQUESTS);
    },
  };
}
