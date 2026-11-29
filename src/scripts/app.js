// --- CONFIG ---
// Local dev (page served from localhost/127.0.0.1) targets a local backend on :8000;
// anything else (including GitHub Pages) uses the production PythonAnywhere API.
const BACKEND_URL = ['localhost', '127.0.0.1'].includes(window.location.hostname)
  ? 'http://127.0.0.1:8000/process'
  : 'https://shiddharta.pythonanywhere.com/process';

import { attachTraceViewer, parseABIF } from './traceviewer.js';
import {
  extractCleanFasta,
  classifyAb1Pair,
  normalizePrimer,
} from './sequtils.js';
import { createRunState, sampleSlug } from './runstate.js';
import { readAssemblyAlignment, assemblyOutputView, extractReadAlignment, extractPrimerReadAlignment, renderAlignmentHtml, renderAlignmentStats, renderConsensusHtml, outputConflictSites, renderSecondaryPeaksHtml, renderPrimerAlignmentHtml, renderReadPrimerAlignmentHtml, renderReadCoverageHtml, primerTrimRepeatsFullMerge, primerTrimNotice, displayAnalysisWarnings } from './results.js';

const runState = createRunState();
let busy = false;

const FORMSPREE_ENDPOINT = 'https://formspree.io/f/mldawblv';
const BASE = document.documentElement.dataset.base || '/';
const AB1_RE = /\.ab1$/i;
const MAX_INPUT_BYTES = 5_000_000;

// ==================== SETTINGS PERSISTENCE ===================
const SETTINGS_KEY = 'sangeranalyst-settings';
const mottInput = document.getElementById('mottCutoff');
const qPhredInput = document.getElementById('qPhred');
const secPeakInput = document.getElementById('secPeak');
const settingInputs = [mottInput, qPhredInput, secPeakInput];

function clampNumericInput(input, fallback) {
  const min = parseFloat(input.min);
  const max = parseFloat(input.max);
  const v = parseFloat(input.value);
  if (!Number.isFinite(v)) return fallback;
  return Math.min(Math.max(v, min), max);
}

function loadSettings() {
  try {
    const saved = JSON.parse(localStorage.getItem(SETTINGS_KEY) || '{}');
    for (const input of settingInputs) {
      const v = saved[input.id];
      if (typeof v !== 'number' || Number.isNaN(v)) continue;
      input.value = Math.min(Math.max(v, parseFloat(input.min)), parseFloat(input.max));
    }
  } catch { /* corrupted or unavailable storage — keep defaults */ }
}

function saveSettings() {
  try {
    const data = {};
    for (const input of settingInputs) {
      const val = parseFloat(input.value);
      if (Number.isFinite(val)) data[input.id] = val;
    }
    localStorage.setItem(SETTINGS_KEY, JSON.stringify(data));
  } catch { /* storage unavailable */ }
}

loadSettings();
settingInputs.forEach(input => input.addEventListener('change', saveSettings));

// ==================== TOGGLE UPLOAD / PASTE PRIMER MODE ===================
function setPrimerMode(target, mode) {
  const fileInput = document.getElementById(`primer${target}-file`);
  const textInput = document.getElementById(`primer${target}-text`);
  const label = document.getElementById(`primer${target}-label`);
  const btn = document.querySelector(`.toggle-btn[data-target="${target}"]`);
  if (!fileInput || !textInput) return;
  invalidateResults();

  if (mode === 'text') {
    fileInput.style.display = 'none';
    textInput.style.display = 'block';
    fileInput.value = '';
    if (label) label.htmlFor = `primer${target}-text`;
    if (btn) btn.textContent = '📁';
  } else {
    fileInput.style.display = 'block';
    textInput.style.display = 'none';
    textInput.value = '';
    if (label) label.htmlFor = `primer${target}-file`;
    if (btn) btn.textContent = '✍';
  }
}

function isPrimerFileMode(target) {
  const fileInput = document.getElementById(`primer${target}-file`);
  return Boolean(fileInput && fileInput.style.display !== 'none');
}

document.querySelectorAll('.toggle-btn').forEach(btn => {
  btn.addEventListener('click', () => {
    const target = btn.dataset.target;
    setPrimerMode(target, isPrimerFileMode(target) ? 'text' : 'file');
  });
});

document.querySelectorAll('.reset-btn').forEach(btn => {
  btn.addEventListener('click', () => {
    const target = btn.dataset.target;
    invalidateResults();
    document.getElementById(`primer${target}-file`).value = '';
    document.getElementById(`primer${target}-text`).value = '';
  });
});

// ==================== STATUS HELPERS ===================
const statusEl = document.getElementById('status');

function setStatus(msg, isError = false) {
  statusEl.textContent = msg;
  statusEl.style.color = isError ? '#b91c1c' : '';
  statusEl.style.fontWeight = isError ? '600' : '';
}

// ==================== TOOLTIP HANDLER (TOGGLE) ===================
const tooltipPairs = [
  [document.getElementById('mottInfoBtn'), document.getElementById('m_tooltip')],
  [document.getElementById('qPhredInfoBtn'), document.getElementById('q_tooltip')],
  [document.getElementById('secPeakInfoBtn'), document.getElementById('sec_tooltip')],
  [document.getElementById('iupacInfoBtn'), document.getElementById('iupac_tooltip')],
];

function hideTooltips() {
  for (const [btn, tip] of tooltipPairs) {
    tip.style.display = 'none';
    tip.setAttribute('aria-hidden', 'true');
    btn.setAttribute('aria-expanded', 'false');
  }
}

function toggleTooltip(btn, tip) {
  const isVisible = tip.style.display === 'block';
  hideTooltips();
  if (!isVisible) {
    const rect = btn.getBoundingClientRect();
    tip.style.display = 'block';
    tip.setAttribute('aria-hidden', 'false');
    btn.setAttribute('aria-expanded', 'true');
    const tooltipWidth = tip.offsetWidth || tip.clientWidth || 220;
    const rawLeft = rect.left + rect.width / 2 - tooltipWidth / 2;
    const clampedLeft = Math.max(8, Math.min(rawLeft, window.innerWidth - tooltipWidth - 8));
    const top = rect.bottom + 8 + tip.offsetHeight > window.innerHeight - 8
      ? Math.max(8, rect.top - tip.offsetHeight - 8) : rect.bottom + 8;
    tip.style.left = `${clampedLeft + window.scrollX}px`;
    tip.style.top = `${top + window.scrollY}px`;
  }
}

for (const [btn, tip] of tooltipPairs) {
  btn.addEventListener('click', (ev) => {
    ev.stopPropagation();
    toggleTooltip(btn, tip);
  });
  tip.addEventListener('click', (ev) => ev.stopPropagation());
}

document.addEventListener('click', hideTooltips);
window.addEventListener('scroll', hideTooltips, { passive: true });
document.addEventListener('keydown', (e) => { if (e.key === 'Escape') hideTooltips(); });

// ==================== SEQUENCE VALIDATION ====================
// ==================== CHROMATOGRAM TRACE VIEWER ===================
const traceSection = document.getElementById('traceSection');
const traceMeta = document.getElementById('traceMeta');
const tracePeakSelect = document.getElementById('tracePeakSelect');
const singleReadMode = document.getElementById('singleReadMode');
const inputF = document.getElementById('fileF');
const inputR = document.getElementById('fileR');
const inputSingle = document.getElementById('fileSingle');
let tracePeaks = new Map();

function activeReadInputs() {
  return singleReadMode.checked ? [inputSingle] : [inputF, inputR];
}

function updateTracePeakDetail(key, focus = false) {
  const peak = tracePeaks.get(key);
  const detail = document.getElementById('tracePeakDetail');
  const prompt = document.getElementById('tracePeakPrompt');
  detail.hidden = !peak;
  prompt.hidden = Boolean(peak);
  if (!peak) return;
  tracePeakSelect.value = key;
  const label = singleReadMode.checked ? 'Read' : `${peak.direction} read`;
  document.getElementById('tracePeakPosition').textContent = `${label}, base ${peak.position}`;
  document.getElementById('tracePrimaryBase').textContent = peak.primaryBase;
  document.getElementById('tracePrimaryBase').dataset.base = peak.primaryBase;
  document.getElementById('traceSecondaryBase').textContent = peak.secondaryBase;
  document.getElementById('traceSecondaryBase').dataset.base = peak.secondaryBase;
  document.getElementById('tracePeakRatio').textContent = `Secondary height: ${peak.percentage}%`;
  if (focus) {
    const position = peak.direction === 'Forward' ? { forward: peak.position } : { reverse: peak.position };
    traceViewer.focusPositions(position, false);
    document.getElementById('traceReview').hidden = true;
    traceReturnTarget = null;
  }
}

function updateTracePeaks(peaks) {
  const selected = tracePeakSelect.value;
  tracePeaks = new Map(peaks.map(peak => [peak.key, peak]));
  tracePeakSelect.replaceChildren(new Option('Choose a peak', ''));
  for (const peak of peaks) {
    const label = singleReadMode.checked ? 'Read' : `${peak.direction} read`;
    tracePeakSelect.add(new Option(`${label} ${peak.position}: ${peak.primaryBase} / ${peak.secondaryBase}`, peak.key));
  }
  document.getElementById('tracePeakInspector').hidden = peaks.length === 0;
  updateTracePeakDetail(tracePeaks.has(selected) ? selected : '');
}

tracePeakSelect.addEventListener('change', () => updateTracePeakDetail(tracePeakSelect.value, true));

const traceViewer = attachTraceViewer({
  canvasF: document.getElementById('traceCanvasF'),
  canvasR: document.getElementById('traceCanvasR'),
  metaEl: traceMeta,
  zoomInBtn: document.getElementById('traceZoomIn'),
  zoomOutBtn: document.getElementById('traceZoomOut'),
  resetBtn: document.getElementById('traceReset'),
  ampSlider: document.getElementById('traceAmp'),
  scrollBar: document.getElementById('traceScrollBar'),
  scaleSelect: document.getElementById('traceScale'),
  scaleNote: document.getElementById('traceScaleNote'),
  onPeaksChanged: updateTracePeaks,
  onPeakSelected: key => updateTracePeakDetail(key, true),
});

// Sync initial and live Mott / Secondary-peak parameters with input chromatograms
traceViewer.setMottCutoff(clampNumericInput(mottInput, 0.1));
traceViewer.setSecPeakThreshold(clampNumericInput(secPeakInput, 33));

mottInput.addEventListener('input', () => {
  const v = parseFloat(mottInput.value);
  if (Number.isFinite(v) && v >= 0.001 && v <= 1) traceViewer.setMottCutoff(v);
});
secPeakInput.addEventListener('input', () => {
  const v = parseFloat(secPeakInput.value);
  if (Number.isFinite(v) && v >= 1 && v <= 100) traceViewer.setSecPeakThreshold(v);
});

const traceFiles = new Map();
let traceRefreshGen = 0;

function setInlineError(inputId, msg) {
  let el = document.getElementById(inputId + 'Err');
  if (!msg) {
    if (el) el.remove();
    return;
  }
  if (!el) {
    el = document.createElement('div');
    el.id = inputId + 'Err';
    el.className = 'file-err';
    el.setAttribute('role', 'alert');
    document.getElementById(inputId).after(el);
  }
  el.textContent = msg;
}

async function refreshTraces() {
  const myGen = ++traceRefreshGen;
  const [first, second] = activeReadInputs();
  const f = traceFiles.get(first), r = traceFiles.get(second);
  if (!f && !r) {
    traceViewer.clear();
    traceSection.style.display = 'none';
    return;
  }

  let fwd = null, rev = null;
  const notes = [];
  if (f) {
    try { fwd = parseABIF(await f.arrayBuffer()); }
    catch { notes.push(`"${f.name}" is not a valid ABIF chromatogram`); }
  }
  if (r) {
    try { rev = parseABIF(await r.arrayBuffer()); }
    catch { notes.push(`"${r.name}" is not a valid ABIF chromatogram`); }
  }
  if (myGen !== traceRefreshGen) return;
  const firstLabel = second ? 'Forward' : 'Read';
  for (const [label, read] of [[firstLabel, fwd], ['Reverse', rev]]) {
    if (read?.positionsKnown === false) notes.push(`${label} trace uses estimated base positions. Exact trace links are unavailable`);
  }

  traceSection.style.display = 'block';
  tracePeakSelect.value = '';
  document.getElementById('tracePeakStatus').hidden = false;
  const overlapStats = traceViewer.setData(fwd, rev, f?.name ?? '', r?.name ?? '');

  document.getElementById('traceLabelF').textContent = firstLabel;
  const labelR = document.getElementById('traceLabelR');
  if (rev && overlapStats?.revComplemented) {
    labelR.textContent = 'Reverse (reverse-complemented)';
  } else if (rev && overlapStats?.orientation === 'raw') {
    labelR.textContent = 'Reverse (already in forward orientation)';
  } else {
    labelR.textContent = 'Reverse';
  }

  const warn = document.getElementById('traceWarn');
  if (overlapStats && typeof overlapStats.identity === 'number' && overlapStats.identity < 0.7) {
    warn.textContent = 'Low identity — these reads may not be from the same template.';
    warn.style.display = 'block';
  } else {
    warn.style.display = 'none';
  }
  if (notes.length) {
    traceMeta.textContent = (traceMeta.textContent ? traceMeta.textContent + '. ' : '') + notes.join('. ');
  }
}

async function validateAb1Field(input, triggerRefresh = true) {
  updateAnalyzeButton();
  invalidateResults();
  traceViewer.setPeakCandidates(null);
  const file = input.files[0];
  let validFile = null;
  setInlineError(input.id, null);
  input.removeAttribute('aria-invalid');
  if (file) {
    if (file.size > MAX_INPUT_BYTES) {
      setInlineError(input.id, 'File is larger than 5 MB.');
    } else {
      const head = new Uint8Array(await file.slice(0, 4).arrayBuffer());
      if (input.files[0] !== file) return;
      if (String.fromCharCode(...head) !== 'ABIF') {
        setInlineError(input.id, 'This does not look like an ABIF chromatogram (missing ABIF signature).');
      } else {
        validFile = file;
      }
    }
  }
  traceFiles.set(input, validFile);
  if (triggerRefresh) await refreshTraces();
}

function setInputFile(input, file) {
  const dt = new DataTransfer();
  if (file) dt.items.add(file);
  input.files = dt.files;
}

for (const input of [inputF, inputR, inputSingle]) {
  input.addEventListener('change', () => validateAb1Field(input));
}

// ==================== SWAP READS & DRAG-AND-DROP PAIRING ===================
const swapReadsBtn = document.getElementById('swapReadsBtn');
swapReadsBtn?.addEventListener('click', async () => {
  if (busy) return;
  setBusyState(true);
  try {
    const curF = inputF.files[0] || null;
    const curR = inputR.files[0] || null;
    if (!curF && !curR) return;
    setInputFile(inputF, curR);
    setInputFile(inputR, curF);
    await validateAb1Field(inputF, false);
    await validateAb1Field(inputR, false);
    await refreshTraces();
    setStatus('Swapped Forward and Reverse reads.');
  } finally { setBusyState(false); setResultActions(runState.isFresh()); }
});

const uploadSection = document.getElementById('uploadSection');
let dragDepth = 0;

uploadSection?.addEventListener('dragenter', (e) => {
  if (!e.dataTransfer?.types?.includes('Files')) return;
  e.preventDefault();
  dragDepth++;
  uploadSection.classList.add('drag-active');
});
uploadSection?.addEventListener('dragover', (e) => {
  if (!e.dataTransfer?.types?.includes('Files')) return;
  e.preventDefault();
});
uploadSection?.addEventListener('dragleave', () => {
  dragDepth = Math.max(0, dragDepth - 1);
  if (dragDepth === 0) uploadSection.classList.remove('drag-active');
});
uploadSection?.addEventListener('drop', async (e) => {
  dragDepth = 0;
  uploadSection.classList.remove('drag-active');
  if (busy) { e.preventDefault(); return; }
  const dropped = [...(e.dataTransfer?.files || [])];
  if (!dropped.length) return;

  const ab1Files = dropped.filter(f => AB1_RE.test(f.name));
  if (!ab1Files.length) return; // allow native drop if not .ab1
  e.preventDefault();
  setBusyState(true);
  try {
    if (singleReadMode.checked) {
      if (ab1Files.length !== 1) {
        setStatus('Drop one .ab1 file for single-read analysis.', true);
        return;
      }
      const file = ab1Files[0];
      setInputFile(inputSingle, file);
      await validateAb1Field(inputSingle);
      setStatus(`Loaded "${file.name}".`);
      return;
    }

    const targetZoneR = e.target.closest?.('#dropZoneR');
    const targetZoneF = e.target.closest?.('#dropZoneF');

    if (ab1Files.length > 2) {
      setStatus('Use one read pair at a time. Select a Forward and Reverse file explicitly.', true);
      return;
    }
    if (ab1Files.length === 1) {
      const single = ab1Files[0];
      if (targetZoneR) {
        setInputFile(inputR, single);
      } else if (targetZoneF) {
        setInputFile(inputF, single);
      } else {
        const guessed = classifyAb1Pair(ab1Files);
        if (guessed.fileR && !inputR.files[0]) setInputFile(inputR, single);
        else if (!inputF.files[0]) setInputFile(inputF, single);
        else setInputFile(inputR, single);
      }
    } else {
      const { fileF, fileR, ambiguous } = classifyAb1Pair(ab1Files);
      if (ambiguous) {
        setStatus('Could not determine read directions. Drop each file into its Forward or Reverse slot.', true);
        return;
      }
      if (fileF) setInputFile(inputF, fileF);
      if (fileR) setInputFile(inputR, fileR);
    }

    await validateAb1Field(inputF, false);
    await validateAb1Field(inputR, false);
    await refreshTraces();
    setStatus(ab1Files.length >= 2
      ? `Paired "${inputF.files[0]?.name || ''}" (F) and "${inputR.files[0]?.name || ''}" (R).`
      : `Loaded "${ab1Files[0].name}".`);
  } finally { setBusyState(false); setResultActions(runState.isFresh()); }
});

// ==================== ANALYSIS STATE & OUTPUTS ===================
const analyzeBtn = document.getElementById('analyzeBtn');
const loadDemoBtn = document.getElementById('loadDemoBtn');
const resultsBox = document.getElementById('results');
const loading = document.getElementById('loading');
const RESULT_LABELS = {
  strict: 'high-confidence-consensus', full: 'full-merge', primerTrim: 'primer-trimmed-consensus',
  readF: 'forward-primary', readFMixed: 'forward-iupac', readR: 'reverse-primary', readRMixed: 'reverse-iupac',
  readTrim: 'primer-trimmed-read-primary', readTrimMixed: 'primer-trimmed-read-iupac',
};
const OUTPUT_KEYS = {
  strict: 'consensus_strict', full: 'consensus_full', primerTrim: 'primer_trim',
  readF: 'read_forward', readFMixed: 'read_forward_iupac', readR: 'read_reverse', readRMixed: 'read_reverse_iupac',
  readTrim: 'read_primer_trim', readTrimMixed: 'read_primer_trim_iupac',
};
const READ_DIRECTIONS = { readF: 'forward', readR: 'reverse', readTrim: 'forward' };
const resultTabs = [...resultsBox.querySelectorAll('[role="tab"]')];
const resultTraceViews = new Map();
const primerBindingResults = document.getElementById('primerBindingResults');
const primerTrimOutput = document.getElementById('primerTrimOutput');
const sharedPeakSection = document.getElementById('sharedPeakSection');
let traceReturnTarget = null;

function resultFasta(result, id) {
  const { fasta } = extractCleanFasta(result.outputs[OUTPUT_KEYS[id]]);
  if (result.request.files.reverse) return fasta;
  const header = { readF: 'Single_Read', readFMixed: 'Single_Read_IUPAC' }[id];
  return header ? fasta.replace(/^>[^\n]+/, `>${header}`) : fasta;
}

function selectResultTab(id, focus = false) {
  const chosen = resultTabs.find(tab => tab.dataset.output === id && !tab.hidden);
  if (!chosen) return;
  for (const tab of resultTabs) {
    const selected = tab === chosen;
    tab.setAttribute('aria-selected', String(selected));
    tab.tabIndex = selected ? 0 : -1;
    document.getElementById(tab.getAttribute('aria-controls')).hidden = !selected;
  }
  sharedPeakSection.hidden = id === 'primerTrim' && primerTrimOutput.hidden;
  if (runState.result && !sharedPeakSection.hidden) {
    const direction = READ_DIRECTIONS[id];
    const { request, outputs } = runState.result;
    const readLabel = request.files.reverse ? undefined : 'Read';
    document.getElementById('sharedPeaks').innerHTML = renderSecondaryPeaksHtml(outputs[OUTPUT_KEYS[id]], direction, readLabel);
    document.getElementById('peakCoordinateContext').textContent = direction
      ? 'Read positions refer to the trimmed FASTA.'
      : `Consensus positions refer to the ${chosen.textContent.toLowerCase()} sequence.`;
  }
  if (focus) chosen.focus();
}

for (const tab of resultTabs) {
  tab.addEventListener('click', () => selectResultTab(tab.dataset.output));
  tab.addEventListener('keydown', event => {
    const tabs = resultTabs.filter(item => !item.hidden);
    const index = tabs.indexOf(tab);
    const next = event.key === 'ArrowRight' ? (index + 1) % tabs.length
      : event.key === 'ArrowLeft' ? (index - 1 + tabs.length) % tabs.length
      : event.key === 'Home' ? 0 : event.key === 'End' ? tabs.length - 1 : null;
    if (next === null) return;
    event.preventDefault();
    selectResultTab(tabs[next].dataset.output, true);
  });
}


function clearResultTraceReview() {
  traceViewer.clearFocus();
  tracePeakSelect.value = '';
  updateTracePeakDetail('');
  document.getElementById('traceReview').hidden = true;
  traceReturnTarget = null;
}

function invalidateResults() {
  const hadResult = runState.result !== null;
  runState.invalidate();
  clearResultTraceReview();
  if (hadResult) {
    resultsBox.dataset.stale = 'true';
    document.getElementById('staleResultNotice').hidden = false;
    setResultActions(false);
  }
}

function setResultActions(enabled) {
  resultsBox.querySelectorAll('.result-controls button').forEach(button => {
    const id = button.dataset.target;
    const report = runState.result?.outputs?.[OUTPUT_KEYS[id]] || '';
    const hasSequence = extractCleanFasta(report).seq.length > 0;
    button.disabled = !enabled || (id ? (button.classList.contains('copy-btn') || button.classList.contains('download-btn') ? !report : !hasSequence) : false);
  });
  resultsBox.querySelectorAll('.conflict-base, .uncalled-base, [data-conflict-action]').forEach(button => {
    button.disabled = !enabled;
  });
}

function updateAnalyzeButton() {
  analyzeBtn.disabled = busy || !activeReadInputs().every(input => input.files.length > 0);
}

function updateReadMode() {
  const single = singleReadMode.checked;
  document.getElementById('singleReadUpload').hidden = !single;
  document.getElementById('pairedReads').hidden = single;
  updateAnalyzeButton();
  setStatus('');
  traceViewer.setPeakCandidates(null);
  traceSection.style.display = 'none';
  refreshTraces();
}
singleReadMode.addEventListener('change', updateReadMode);
updateReadMode();

function setBusyState(next) {
  busy = next;
  document.querySelectorAll('#uploadSection input, #uploadSection button').forEach(el => { el.disabled = next; });
  updateAnalyzeButton();
  uploadSection.setAttribute('aria-busy', String(next));
  if (next) setResultActions(false);
}

function fieldError(input, message) {
  setInlineError(input.id, message);
  input.setAttribute('aria-invalid', 'true');
  input.focus();
  setStatus(message, true);
  throw new Error(message);
}

async function readPrimer(target) {
  const input = document.getElementById(`primer${target}-${isPrimerFileMode(target) ? 'file' : 'text'}`);
  const file = isPrimerFileMode(target) ? input.files[0] : null;
  const raw = file ? await (async () => {
    if (file.size > MAX_INPUT_BYTES) fieldError(input, 'Primer files must be no larger than 5 MB.');
    try { return new TextDecoder('utf-8', { fatal: true }).decode(await file.arrayBuffer()); }
    catch { fieldError(input, 'Primer file must contain valid UTF-8 text.'); }
  })() : (isPrimerFileMode(target) ? '' : input.value);
  if (!raw.trim()) {
    if (file) fieldError(input, 'Primer file is empty.');
    return null;
  }
  if (new TextEncoder().encode(raw).byteLength > MAX_INPUT_BYTES) fieldError(input, 'Primer input must be no larger than 5 MB.');
  try { return normalizePrimer(raw); }
  catch (error) { fieldError(input, `${target === 'F' ? 'Forward' : 'Reverse'} primer: ${error.message}`); }
}

function renderOutput(id, result) {
  const key = OUTPUT_KEYS[id];
  const report = result.outputs[key];
  const fasta = extractCleanFasta(report || '');
  const view = result.alignment ? assemblyOutputView(result.alignment, key) : null;
  const conflicts = view?.conflicts ?? outputConflictSites(report, result.outputs.consensus_full, id === 'primerTrim');
  if (!view && result.orientation) {
    for (const site of conflicts.rows) site.reverseComplemented = ['revcomp', 'reverse'].includes(result.orientation);
  }
  const uncalled = view?.uncalled ?? [];
  resultTraceViews.set(id, { ...conflicts, uncalled, selected: 0 });
  const seqEl = document.getElementById(id);
  seqEl.innerHTML = fasta.seq ? renderConsensusHtml(fasta.fasta, conflicts.rows, uncalled) : '';
  if (id === 'strict' && !fasta.seq) seqEl.textContent = 'No high-confidence consensus sequence could be made.';
  seqEl.hidden = !fasta.seq && id !== 'strict';
  const empty = document.getElementById(`${id}Empty`);
  if (empty) empty.hidden = Boolean(fasta.seq);
  const alignment = view?.alignment ?? (id === 'primerTrim' ? extractPrimerReadAlignment(report, result.outputs.consensus_full) : extractReadAlignment(report));
  document.getElementById(`${id}Report`).innerHTML = alignment.text
    ? renderAlignmentHtml(alignment.text, conflicts.rows)
    : 'No read alignment was returned for this output. Review the downloadable report and analysis warnings.';
  document.getElementById(`${id}AlignmentStats`).innerHTML = renderAlignmentStats(alignment);
  renderConflictControls(id);
}

function renderConflictControls(id) {
  const view = resultTraceViews.get(id);
  const container = document.getElementById(`${id}Conflicts`);
  if (!view.rows.length) {
    container.innerHTML = `<p>${view.available ? 'No conflicting bases in the shared read overlap.' : 'Trace navigation is unavailable for this report.'}</p>`;
    return;
  }
  const site = view.rows[view.selected];
  const readQuality = (base, quality) => base === '-' ? 'gap' : quality === null ? 'unavailable' : `Q${quality}`;
  const quality = site.forwardPhred !== undefined
    ? `<br>Read quality: forward ${readQuality(site.forwardBase, site.forwardPhred)}, reverse ${readQuality(site.reverseBase, site.reversePhred)}` : '';
  container.innerHTML = `<div class="conflict-toolbar">
    <div class="conflict-description" role="status"><strong>Conflict ${view.selected + 1} of ${view.rows.length}</strong><br>Consensus base ${site.position}: ${site.forwardBase} / ${site.reverseBase} → ${site.consensusBase}${quality}</div>
    <div class="conflict-navigation" aria-label="Conflict navigation">
      <button type="button" class="result-btn" data-conflict-action="previous" aria-label="Previous conflict">← Previous</button>
      <button type="button" class="result-btn" data-conflict-action="next" aria-label="Next conflict">Next →</button>
      <button type="button" class="result-btn" data-conflict-action="inspect">View chromatograms ↑</button>
    </div>
  </div><p class="conflict-hint">Select a highlighted base to inspect its traces. Single-read ends are excluded from conflict review.</p>`;
  for (const el of resultsBox.querySelectorAll(`[data-output-panel="${id}"] .conflict-base, [data-output-panel="${id}"] .alignment-marker`)) {
    el.classList.toggle('is-selected', Number(el.dataset.conflictIndex) === view.selected);
  }
}

function inspectResultBase(id, site, source, conflictIndex) {
  if (!site) return;
  const uncalled = conflictIndex === undefined;
  const focused = traceViewer.focusPositions({ forward: site.forwardPosition, reverse: site.reversePosition }, site.reverseComplemented);
  if (!focused) {
    setStatus(uncalled ? 'The chromatogram position for this uncalled base is unavailable.'
      : 'Could not locate this conflict in the loaded chromatograms. Review its read positions in the downloaded report.', true);
    return;
  }
  tracePeakSelect.value = '';
  updateTracePeakDetail('');
  if (!uncalled) {
    resultTraceViews.get(id).selected = conflictIndex;
    renderConflictControls(id);
  }
  const label = resultTabs.find(tab => tab.dataset.output === id).textContent;
  const positions = [focused.forward && `Forward .ab1: base ${focused.forward}`, focused.reverse && `Reverse .ab1: base ${focused.reverse}`].filter(Boolean);
  document.getElementById('traceReviewLabel').textContent = [
    `${label}: consensus base ${site.position}${uncalled ? ' (N)' : ''}`,
    ...positions,
    'Blue outlines mark the selected bases.',
  ].join('\n');
  const panel = document.querySelector(`[data-output-panel="${id}"]`);
  traceReturnTarget = { id, element: source?.isConnected ? source : panel.querySelector('[data-conflict-action="inspect"]') };
  const review = document.getElementById('traceReview');
  review.hidden = false;
  review.focus({ preventScroll: true });
  traceSection.scrollIntoView({ block: 'start', behavior: 'instant' });
}

resultsBox.addEventListener('click', event => {
  const button = event.target.closest('.conflict-base, .uncalled-base, [data-conflict-action]');
  if (!button || busy || !runState.isFresh()) return;
  const id = button.closest('[data-output-panel]')?.dataset.outputPanel;
  const view = resultTraceViews.get(id);
  if (!view) return;
  if (button.dataset.uncalledIndex !== undefined) {
    inspectResultBase(id, view.uncalled[Number(button.dataset.uncalledIndex)], button);
    return;
  }
  if (!view.rows.length) return;
  if (button.dataset.conflictIndex !== undefined) {
    const index = Number(button.dataset.conflictIndex);
    inspectResultBase(id, view.rows[index], button, index);
  } else if (button.dataset.conflictAction === 'inspect') {
    inspectResultBase(id, view.rows[view.selected], button, view.selected);
  } else {
    const action = button.dataset.conflictAction;
    view.selected = (view.selected + (action === 'next' ? 1 : -1) + view.rows.length) % view.rows.length;
    renderConflictControls(id);
    document.getElementById(`${id}Conflicts`).querySelector(`[data-conflict-action="${action}"]`).focus();
    const base = document.querySelector(`[data-output-panel="${id}"] .alignment-output .conflict-base[data-conflict-index="${view.selected}"]`);
    base?.scrollIntoView({ block: 'nearest', inline: 'nearest', behavior: 'instant' });
  }
});

document.getElementById('returnToResult').addEventListener('click', () => {
  if (!traceReturnTarget || !runState.isFresh()) return;
  selectResultTab(traceReturnTarget.id);
  const target = traceReturnTarget.element;
  target?.focus({ preventScroll: true });
  target?.scrollIntoView({ block: 'center', inline: 'nearest', behavior: 'instant' });
});

document.getElementById('traceReset').addEventListener('click', () => {
  document.getElementById('traceReview').hidden = true;
  traceReturnTarget = null;
  tracePeakSelect.value = '';
  updateTracePeakDetail('');
});

function renderResults(result) {
  clearResultTraceReview();
  const { outputs, alignment, overlapPassed } = result;
  const forwardLabel = result.request.files.reverse ? 'Forward read' : 'Single read';
  document.getElementById('readFTab').textContent = forwardLabel;
  document.getElementById('readFTitle').textContent = forwardLabel;
  const repeatsFullMerge = primerTrimRepeatsFullMerge(outputs);
  primerTrimOutput.hidden = repeatsFullMerge;
  document.getElementById('primerTrimReadAlignment').hidden = repeatsFullMerge;
  for (const id of ['strict', 'full', 'primerTrim']) {
    if (outputs[OUTPUT_KEYS[id]] && (id !== 'primerTrim' || !repeatsFullMerge)) renderOutput(id, result);
  }
  for (const [id, direction] of Object.entries(READ_DIRECTIONS)) {
    if (!outputs[OUTPUT_KEYS[id]]) continue;
    const window = result.readWindows[id === 'readTrim' ? 'primerTrim' : direction];
    const details = window?.length === 3 && window.every(Number.isSafeInteger)
      ? `Original read bases ${window[0] + 1}–${window[1]} of ${window[2]}.`
      : 'Sequence in the original read direction.';
    document.getElementById(`${id}Details`).textContent = details;
    for (const target of [id, `${id}Mixed`]) {
      document.getElementById(target).innerHTML = renderConsensusHtml(resultFasta(result, target));
    }
  }
  document.getElementById('fullReadCoverage').innerHTML = renderReadCoverageHtml(outputs.consensus_full, undefined, alignment, overlapPassed);
  document.getElementById('strictReadCoverage').innerHTML = renderReadCoverageHtml(outputs.consensus_full, outputs.consensus_strict || '', alignment, overlapPassed);
  document.getElementById('peakThreshold').textContent = `Secondary peak threshold: ${result.request.settings.secondary_peak_threshold}% of the primary peak height.`;
  primerBindingResults.innerHTML = result.outputs.primer_trim
    ? renderPrimerAlignmentHtml(outputs.primer_trim, outputs.consensus_full, alignment, overlapPassed) : '';
  const readBinding = renderReadPrimerAlignmentHtml(outputs.read_primer_trim,
    result.readWindows.forward, result.readWindows.primerTrim, result.readPrimerSites);
  document.getElementById('readPrimerBindingResults').innerHTML = readBinding;
  document.getElementById('readPrimerBindings').hidden = !readBinding;
  for (const tab of resultTabs) tab.hidden = !outputs[OUTPUT_KEYS[tab.dataset.output]];
  selectResultTab(resultTabs.find(tab => !tab.hidden)?.dataset.output);
  const primerStatus = document.getElementById('primerOutcome');
  const notice = primerTrimNotice(result, repeatsFullMerge);
  primerStatus.textContent = notice;
  primerStatus.hidden = !notice;
  const banner = document.getElementById('server-warn');
  banner.textContent = displayAnalysisWarnings(result.warnings).join('\n');
  banner.hidden = result.warnings.length === 0;
  document.getElementById('staleResultNotice').hidden = true;
  resultsBox.dataset.stale = 'false';
  resultsBox.style.display = 'block';
}

async function submitAnalysis(request, requestId) {
  const { files, primers, settings } = request;
  const form = new FormData();
  if (files.forward) form.append('fileF', files.forward);
  if (files.reverse) form.append('fileR', files.reverse);
  if (primers.forward) form.append('primerF', primers.forward);
  if (primers.reverse) form.append('primerR', primers.reverse);
  for (const [key, value] of Object.entries(settings)) form.append(key, String(value));
  const controller = new AbortController();
  const timeoutId = setTimeout(() => controller.abort(), 60000);
  try {
    const resp = await fetch(BACKEND_URL, { method: 'POST', body: form, signal: controller.signal });
    if (!resp.ok) {
      let msg = resp.status === 413 ? 'The upload is too large. Check the file limits.' : `Server returned ${resp.status}. Please try again.`;
      try { msg = (await resp.json()).error || msg; } catch { /* non-JSON server response */ }
      if (resp.status === 500) msg = 'Analysis failed on the server. Check your chromatograms and try again.';
      throw new Error(msg);
    }
    const data = await resp.json();
    if (!data.outputs || typeof data.outputs !== 'object') throw new Error('The server returned no analysis outputs. Please try again.');
    const alignment = readAssemblyAlignment(data.summary, data.outputs);
    if (!runState.complete(requestId, {
      request, outputs: data.outputs, warnings: Array.isArray(data.warnings) ? data.warnings : [],
      analysis: data.analysis || null,
      orientation: data.summary?.orientation || null,
      overlapPassed: data.summary?.overlap_passed,
      readWindows: { forward: data.summary?.trim_f, reverse: data.summary?.trim_r, primerTrim: data.summary?.trim_read_primer },
      readPrimerSites: data.summary?.read_primer_sites,
      alignment,
    })) return false;
    traceViewer.setPeakCandidates(data.summary?.secondary_peak_candidates);
    document.getElementById('tracePeakStatus').hidden = data.summary?.secondary_peak_candidates?.schema_version === 1;
    renderResults(runState.result);
    return true;
  } finally {
    clearTimeout(timeoutId);
  }
}

function analysisErrorMessage(error) {
  if (error.name === 'AbortError') return 'The server took longer than 60 seconds. Try again shortly.';
  if (error instanceof TypeError) return 'Could not reach the analysis server. Check your connection and try again.';
  return error.message || 'Analysis failed. Please try again.';
}

// Every analysis input invalidates a completed result, including paste/file mode and reset.
uploadSection.addEventListener('input', event => {
  if (event.target.matches('input')) {
    event.target.removeAttribute('aria-invalid');
    setInlineError(event.target.id, null);
    invalidateResults();
  }
});
uploadSection.addEventListener('change', event => { if (event.target.matches('input')) invalidateResults(); });

analyzeBtn.addEventListener('click', async () => {
  if (analyzeBtn.disabled) return;
  setStatus('');
  setBusyState(true);
  // Lock throughout asynchronous validation; field errors receive focus after unlock.
  const inputs = activeReadInputs();
  let requestId;
  try {
    for (const input of inputs) {
      const file = input.files[0];
      if (!AB1_RE.test(file.name)) fieldError(input, 'Reads must be .ab1 chromatogram files.');
      if (file.size > MAX_INPUT_BYTES) fieldError(input, 'Chromatogram files must be no larger than 5 MB.');
      const magic = new TextDecoder().decode(await file.slice(0, 4).arrayBuffer());
      if (magic !== 'ABIF') fieldError(input, 'The file is missing its ABIF chromatogram signature.');
    }
    const [fF, fR] = inputs.map(input => input.files[0]);
    const pF = await readPrimer('F');
    const pR = await readPrimer('R');
    const settings = {
      mottCutoff: clampNumericInput(mottInput, 0.1),
      minPhred: Math.round(clampNumericInput(qPhredInput, 20)),
      secondary_peak_threshold: Math.round(clampNumericInput(secPeakInput, 33)),
    };
    mottInput.value = settings.mottCutoff;
    traceViewer.setMottCutoff(settings.mottCutoff);
    qPhredInput.value = settings.minPhred;
    secPeakInput.value = settings.secondary_peak_threshold;
    saveSettings();
    const request = {
      files: { forward: fF, ...(fR && { reverse: fR }) },
      filenames: { forward: fF.name, reverse: fR?.name },
      primers: { forward: pF, reverse: pR },
      settings,
    };
    requestId = runState.begin();
    loading.style.display = 'block';
    resultsBox.style.display = 'none';
    setStatus('Analyzing…');
    if (await submitAnalysis(request, requestId)) setStatus('Analysis complete.');
  } catch (error) {
    if (requestId !== undefined && !runState.isCurrent(requestId)) return;
    setStatus(analysisErrorMessage(error), true);
  } finally {
    loading.style.display = 'none';
    setBusyState(false);
    setResultActions(runState.isFresh());
    const invalid = [...uploadSection.querySelectorAll('[aria-invalid="true"]')].find(input => input.getClientRects().length);
    invalid?.focus();
  }
});

loadDemoBtn?.addEventListener('click', async () => {
  if (busy) return;
  setBusyState(true);
  const controller = new AbortController();
  const timeoutId = setTimeout(() => controller.abort(), 60000);
  try {
    const readInputs = activeReadInputs();
    const names = ['fwd_control.ab1'];
    if (readInputs.length === 2) names.push('rev_control.ab1');
    names.push('primer_fwd.fasta', 'primer_rev.fasta');
    const responses = await Promise.all(names.map(name => fetch(`${BASE}demo/${name}`, { signal: controller.signal })));
    if (responses.some(resp => !resp.ok)) throw new Error('Demo files are unavailable.');
    const payloads = await Promise.all(responses.map(response => response.arrayBuffer()));
    if (payloads.some(buffer => buffer.byteLength > MAX_INPUT_BYTES)) throw new Error('Demo input exceeds the 5 MB limit.');
    // Prepare every payload before changing the current files, primer modes or traces.
    const files = readInputs.map((_, index) => {
      parseABIF(payloads[index]);
      return new File([payloads[index]], names[index], { type: 'application/octet-stream' });
    });
    const decoder = new TextDecoder('utf-8', { fatal: true });
    const pFwd = normalizePrimer(decoder.decode(payloads[readInputs.length]));
    const pRev = normalizePrimer(decoder.decode(payloads[readInputs.length + 1]));
    setPrimerMode('F', 'text');
    setPrimerMode('R', 'text');
    document.getElementById('primerF-text').value = pFwd;
    document.getElementById('primerR-text').value = pRev;
    for (const [index, input] of readInputs.entries()) {
      setInputFile(input, files[index]);
      await validateAb1Field(input, false);
    }
    await refreshTraces();
    setStatus('Demo dataset loaded (cane toad tyrosinase control). Press Analyze.');
  } catch (error) {
    setStatus(error.name === 'AbortError'
      ? 'Demo files took longer than 60 seconds to load. Try again shortly.'
      : 'Could not load demo files. Check your connection and try again.', true);
  } finally {
    clearTimeout(timeoutId);
    controller.abort();
    setBusyState(false);
    setResultActions(runState.isFresh());
  }
});

function getSampleSlug(id) {
  const direction = READ_DIRECTIONS[id.replace(/Mixed$/, '')] || 'forward';
  const filenames = runState.result.request.filenames;
  return sampleSlug(filenames[direction] || filenames.reverse || filenames.forward || 'sample');
}

const copyTimers = new WeakMap();

async function flashCopied(btn, text, onCopyError) {
  const original = btn.dataset.origHtml || btn.innerHTML;
  btn.dataset.origHtml = original;
  try {
    if (!navigator.clipboard) throw new Error('Clipboard unavailable');
    await navigator.clipboard.writeText(text);
    clearTimeout(copyTimers.get(btn));
    btn.textContent = 'Copied!';
    copyTimers.set(btn, setTimeout(() => {
      btn.innerHTML = original;
      copyTimers.delete(btn);
    }, 1200));
  } catch {
    if (onCopyError) onCopyError();
    else setStatus('Could not copy to the clipboard. Use Download FASTA or Download Report instead.', true);
  }
}

const citationCopyStatus = document.getElementById('citationCopyStatus');
document.querySelectorAll('[data-copy-citation]').forEach(button => button.addEventListener('click', () => {
  const citation = document.getElementById(button.dataset.copyCitation).textContent.trim();
  citationCopyStatus.textContent = '';
  flashCopied(button, citation, () => {
    citationCopyStatus.textContent = 'Select and copy the citation text on this page.';
  });
}));

function triggerTextDownload(content, filename) {
  const url = URL.createObjectURL(new Blob([content], { type: 'text/plain;charset=utf-8' }));
  const a = document.createElement('a');
  a.href = url; a.download = filename;
  document.body.appendChild(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

for (const [selector, clean, download] of [
  ['.copy-fasta-btn', true, false], ['.download-fasta-btn', true, true],
  ['.copy-btn', false, false], ['.download-btn', false, true],
]) {
  document.querySelectorAll(selector).forEach(btn => btn.addEventListener('click', () => {
    if (!runState.isFresh() || busy) return;
    const id = btn.dataset.target;
    const result = runState.result;
    const content = clean ? resultFasta(result, id) : result.outputs[OUTPUT_KEYS[id]];
    if (!content) return;
    if (download) {
      const label = RESULT_LABELS[id];
      const suffix = result.request.files.reverse ? label : label.replace(/^forward-/, 'single-read-');
      triggerTextDownload(content, `SangerAnalyst-${getSampleSlug(id)}-${suffix}.${clean ? 'fasta' : 'txt'}`);
    } else flashCopied(btn, content);
  }));
}

document.querySelectorAll('.blast-btn').forEach(button => button.addEventListener('click', () => {
  if (!runState.isFresh() || busy) return;
  const { target, program } = button.dataset;
  const { fasta } = extractCleanFasta(runState.result.outputs[OUTPUT_KEYS[target]]);
  if (!fasta) return;
  // Load the editable query form. POST keeps the FASTA out of the address bar.
  const form = document.createElement('form');
  form.method = 'post';
  form.action = 'https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi';
  form.target = '_blank';
  form.rel = 'noopener noreferrer';
  form.hidden = true;
  for (const [name, value] of Object.entries({ PAGE_TYPE: 'BlastSearch', PROGRAM: program, QUERY: fasta })) {
    const input = document.createElement('input');
    input.type = 'hidden';
    input.name = name;
    input.value = value;
    form.append(input);
  }
  document.body.append(form);
  form.submit();
  form.remove();
}));

// ==================== MODALS (FEEDBACK, SUPPORT, DANA QR) ===================
const reportLink = document.getElementById('reportLink');
const overlay = document.getElementById('overlay');
const backdrop = document.getElementById('backdrop');
const modalBox = document.getElementById('modalBox');
const modalClose = document.getElementById('modalClose');
const sendBtn = document.getElementById('sendFeedbackBtn');
const fbForm = document.getElementById('feedbackForm');

function openModal() {
  overlay.classList.add('show');
  backdrop.classList.add('show');
  modalBox.classList.add('show');
  overlay.setAttribute('aria-hidden', 'false');
  modalClose.focus();
}
function closeModal() {
  modalBox.classList.remove('show');
  backdrop.classList.remove('show');
  setTimeout(() => { overlay.classList.remove('show'); overlay.setAttribute('aria-hidden', 'true'); }, 220);
}

reportLink.addEventListener('click', openModal);
modalClose.addEventListener('click', closeModal);
backdrop.addEventListener('click', closeModal);
document.addEventListener('keydown', (e) => { if (e.key === 'Escape' && overlay.classList.contains('show')) closeModal(); });

sendBtn.addEventListener('click', async () => {
  sendBtn.disabled = true;
  sendBtn.textContent = 'Sending...';

  const name = document.getElementById('fb_name').value || '';
  const email = document.getElementById('fb_email').value || '';
  const message = document.getElementById('fb_message').value || '';

  if (!message.trim()) {
    alert('Please enter a message.');
    sendBtn.disabled = false;
    sendBtn.textContent = 'Send';
    return;
  }

  try {
    const payload = new FormData();
    payload.append('name', name);
    payload.append('email', email);
    payload.append('message', message);

    const resp = await fetch(FORMSPREE_ENDPOINT, { method: 'POST', body: payload, headers: { 'Accept': 'application/json' } });
    if (!resp.ok) throw new Error('Failed to send feedback.');
    await resp.json();
    closeModal();
    showSentPopup();
    fbForm.reset();
  } catch (err) {
    console.error(err);
    alert('Failed to send feedback.');
  } finally {
    sendBtn.disabled = false;
    sendBtn.textContent = 'Send';
  }
});

const sentPopup = document.getElementById('sentPopup');
const sentClose = document.getElementById('sentClose');
let hideTimeout;

function showSentPopup() {
  sentPopup.setAttribute('aria-hidden', 'false');
  sentPopup.classList.add('show');
  hideTimeout = setTimeout(hideSentPopup, 3000);
  sentClose.onclick = () => {
    clearTimeout(hideTimeout);
    hideSentPopup();
  };
}
function hideSentPopup() {
  sentPopup.classList.remove('show');
  sentPopup.setAttribute('aria-hidden', 'true');
}

const supportLink = document.getElementById('supportLink');
const supportOverlay = document.getElementById('supportOverlay');
const supportBackdrop = document.getElementById('supportBackdrop');
const supportModalBox = document.getElementById('supportModalBox');
const supportClose = document.getElementById('supportClose');

function openSupportModal() {
  supportOverlay.classList.add('show');
  supportBackdrop.classList.add('show');
  supportModalBox.classList.add('show');
  supportOverlay.setAttribute('aria-hidden', 'false');
  supportClose.focus();
}

function closeSupportModal() {
  supportModalBox.classList.remove('show');
  supportBackdrop.classList.remove('show');
  setTimeout(() => {
    supportOverlay.classList.remove('show');
    supportOverlay.setAttribute('aria-hidden', 'true');
  }, 220);
}

supportLink.addEventListener('click', openSupportModal);
supportClose.addEventListener('click', closeSupportModal);
supportBackdrop.addEventListener('click', closeSupportModal);
document.addEventListener('keydown', (e) => {
  if (e.key === 'Escape' && supportOverlay.classList.contains('show')) closeSupportModal();
});

const openDanaQR = document.getElementById('openDanaQR');
const danaOverlay = document.getElementById('danaOverlay');
const danaBackdrop = document.getElementById('danaBackdrop');
const danaModalBox = document.getElementById('danaModalBox');
const danaClose = document.getElementById('danaClose');

function openDanaModal() {
  if (supportOverlay.classList.contains('show')) {
    supportModalBox.classList.remove('show');
    supportBackdrop.classList.remove('show');
    supportOverlay.classList.remove('show');
    supportOverlay.setAttribute('aria-hidden', 'true');
  }
  danaOverlay.classList.add('show');
  danaBackdrop.classList.add('show');
  danaModalBox.classList.add('show');
  danaOverlay.setAttribute('aria-hidden', 'false');
  danaClose?.focus();
}

function closeDanaModal() {
  danaModalBox.classList.remove('show');
  danaBackdrop.classList.remove('show');
  setTimeout(() => {
    danaOverlay.classList.remove('show');
    danaOverlay.setAttribute('aria-hidden', 'true');
    supportLink?.focus();
  }, 220);
}

openDanaQR?.addEventListener('click', (e) => {
  e.preventDefault();
  openDanaModal();
});
danaClose?.addEventListener('click', closeDanaModal);
danaBackdrop?.addEventListener('click', closeDanaModal);
document.addEventListener('keydown', (e) => {
  if (e.key === 'Escape' && danaOverlay?.classList.contains('show')) closeDanaModal();
});

const modalContainers = [modalBox, supportModalBox, danaModalBox];
document.addEventListener('keydown', (e) => {
  if (e.key !== 'Tab') return;
  const open = modalContainers.find(m => m?.classList.contains('show'));
  if (!open) return;
  const focusables = open.querySelectorAll(
    'a[href], button:not([disabled]), input:not([disabled]), textarea:not([disabled]), select, [tabindex]:not([tabindex="-1"])'
  );
  if (!focusables.length) return;
  const first = focusables[0];
  const last = focusables[focusables.length - 1];
  if (e.shiftKey && document.activeElement === first) {
    e.preventDefault();
    last.focus();
  } else if (!e.shiftKey && document.activeElement === last) {
    e.preventDefault();
    first.focus();
  }
});

window.addEventListener('resize', hideTooltips);

overlay.addEventListener('transitionend', () => {
  if (!overlay.classList.contains('show')) reportLink.focus();
});

supportOverlay.addEventListener('transitionend', () => {
  if (!supportOverlay.classList.contains('show') && !danaOverlay?.classList.contains('show')) {
    supportLink.focus();
  }
});
