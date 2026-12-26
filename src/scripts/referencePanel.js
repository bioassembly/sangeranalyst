// "Align to a reference" below the result tabs. The reference stays in this page,
// survives new analyses, and never changes a result.
import { readCalls } from './evidence.js';
import { automaticPosition } from './outputs.js';
import { compareToReference, parseReference } from './reference.js';
import {
  comparisonNotes, describeAligned, describeVerdict, referenceDifferencesTsv, referenceReportText,
  renderDifferenceRows, renderReferenceAlignmentHtml, unalignedBases,
} from './referenceReport.js';
import { sampleSlug, sha256 } from './runstate.js';

const MAX_FILE_BYTES = 5_000_000;
const byId = id => document.getElementById(id);

function paragraph(text, className) {
  const element = document.createElement('p');
  element.className = className;
  element.textContent = text;
  return element;
}

function differenceTable(differences, item) {
  const caption = 'Variants';
  const columns = ['Variant', 'Sequence', 'Ref. position', ...(Object.keys(item.calls ?? {}).length > 1 ? ['Reads'] : []), 'Trace'];
  return `<div class="peak-table-wrap" role="region" tabindex="0" aria-label="${caption}"><table class="peak-table"><caption>${caption}</caption>
    <thead><tr>${columns.map(name => `<th scope="col">${name}</th>`).join('')}</tr></thead>
    <tbody>${renderDifferenceRows(differences, item)}</tbody></table></div>`;
}

/**
 * inspect(tab, position, base, button) opens a base of the automatic FASTA in the
 * chromatograms, download(text, filename) saves a file, and onChange(reference) follows
 * the chosen reference. show() receives the sequences of the selected tab as
 * { tab, result, warning, sequences: [{ target, label, name, sequence, edits }] }.
 */
export function attachReferencePanel({ inspect, download, onChange }) {
  const section = byId('referenceSection'), form = byId('referenceForm'), textInput = byId('referenceText'), fileInput = byId('referenceFile');
  const error = byId('referenceError'), choice = byId('referenceSequence'), resultBox = byId('referenceResult');
  const tableButton = byId('downloadReferenceTable'), textButton = byId('downloadReferenceText');
  let reference = null, selection = null, shown = null, enabled = false;

  function setEnabled(next) {
    enabled = next;
    section.querySelectorAll('#referenceResult button').forEach(button => { button.disabled = !enabled; });
  }

  function show(next) {
    selection = next;
    section.hidden = !next;
    if (!next) return;
    const { sequences } = next, previous = choice.value;
    choice.replaceChildren(...sequences.map(({ target, label }) => new Option(label, target)));
    if (sequences.some(({ target }) => target === previous)) choice.value = previous;
    byId('referenceChoice').hidden = !reference || sequences.length < 2;
    compare();
  }

  function compare() {
    const chosen = selection.sequences.find(({ target }) => target === choice.value) ?? selection.sequences[0];
    // Keep the rendered buttons when nothing changed, so focus can return to them.
    if (shown && chosen && shown.reference === reference && shown.result === selection.result && shown.warning === selection.warning
      && ['target', 'name', 'sequence'].every(key => shown[key] === chosen[key])) return;
    shown = null;
    resultBox.hidden = true;
    if (!reference) return;
    const comparison = chosen ? compareToReference(chosen.sequence, reference) : null;
    if (!comparison) {
      if (chosen) showVerdict('No match', 'check that this is the right reference');
      else showVerdict('Nothing to align', 'this tab has no sequence');
      return;
    }
    const { result, warning } = selection;
    shown = { ...chosen, reference, comparison, result, warning, calls: readCalls(result, chosen.target, chosen.edits) };
    render(shown);
  }

  function showVerdict(verdict, detail, matches = false) {
    byId('referenceVerdict').textContent = verdict;
    byId('referenceVerdict').classList.toggle('is-match', matches);
    byId('referenceDetail').textContent = detail;
  }

  function render(item) {
    const { comparison, sequence, warning } = item, { differences } = comparison;
    const listed = differences.filter(({ type }) => type !== 'uncalled');
    showVerdict(describeVerdict(comparison), describeAligned(comparison), !listed.length && !unalignedBases(comparison, reference, sequence.length));
    const notes = comparisonNotes(comparison, reference, sequence.length, { overhangs: false });
    if (comparison.reversed && listed.length) notes.push('Your sequence runs in the opposite direction. Changes are written in the direction of the reference.');
    byId('referenceNotes').replaceChildren(...(warning ? [paragraph(warning, 'server-warn')] : []), ...notes.map(note => paragraph(note, 'small')));
    byId('referenceDifferences').innerHTML = listed.length ? differenceTable(listed, item) : '<p class="small">None. The file lists the uncalled bases (N).</p>';
    byId('referenceAlignment').innerHTML = renderReferenceAlignmentHtml(comparison, reference);
    byId('referenceVariants').hidden = !differences.length;
    resultBox.hidden = false;
    setEnabled(enabled);
  }

  function showError(message, input) {
    error.textContent = message;
    error.hidden = false;
    input.setAttribute('aria-invalid', 'true');
    input.focus();
  }

  function clearError() {
    error.hidden = true;
    for (const input of [textInput, fileInput]) input.removeAttribute('aria-invalid');
  }

  function setReference(next) {
    reference = next;
    if (selection) show(selection);
    onChange(reference);
  }

  async function load(text, fallbackName, input) {
    clearError();
    let next;
    try { next = parseReference(text, fallbackName); }
    catch (problem) { showError(problem.message, input); return; }
    next.hash = await sha256(new TextEncoder().encode(next.sequence));
    byId('referenceName').textContent = next.name;
    form.hidden = true;
    form.reset();
    byId('referenceLoaded').hidden = false;
    setReference(next);
    byId('referenceLoaded').focus({ preventScroll: true });
  }

  form.addEventListener('submit', event => {
    event.preventDefault();
    load(textInput.value, 'Pasted reference', textInput);
  });
  form.addEventListener('input', clearError);

  async function loadFile(file) {
    if (file.size > MAX_FILE_BYTES) showError('Reference files must be no larger than 5 MB.', fileInput);
    else await load(await file.text(), file.name.replace(/\.[^.]+$/, ''), fileInput);
    fileInput.value = ''; // Let the same file be chosen again after it was corrected.
  }
  fileInput.addEventListener('change', () => { if (fileInput.files[0]) loadFile(fileInput.files[0]); });

  // Without this, dropping a file here opens it in place of the page and loses the results.
  form.addEventListener('dragover', event => { if (event.dataTransfer.types.includes('Files')) event.preventDefault(); });
  form.addEventListener('drop', event => {
    const [file] = event.dataTransfer.files;
    if (!file) return;
    event.preventDefault();
    loadFile(file);
  });

  byId('changeReference').addEventListener('click', () => {
    byId('referenceLoaded').hidden = true;
    form.hidden = false;
    setReference(null);
    textInput.focus();
  });

  choice.addEventListener('change', compare);

  section.addEventListener('click', event => {
    const button = event.target.closest('[data-sequence-position]');
    if (!button || !shown) return;
    const position = Number(button.dataset.sequencePosition);
    inspect(selection.tab, automaticPosition(position, shown.edits), shown.sequence[position - 1], button);
  });

  function save(build, extension) {
    if (shown && enabled) download(build(shown), `${shown.name}-vs-${sampleSlug(reference.name).slice(0, 40)}.${extension}`);
  }
  tableButton.addEventListener('click', () => save(item => referenceDifferencesTsv([item]), 'tsv'));
  textButton.addEventListener('click', () => save(referenceReportText, 'txt'));

  function focus() {
    byId('referenceDetails').open = true;
    section.scrollIntoView({ block: 'start', behavior: 'instant' });
    (reference ? byId('referenceLoaded') : textInput).focus({ preventScroll: true });
  }

  // Fill in an example, but never replace what the user entered.
  function suggest(text) {
    if (!reference && !textInput.value.trim()) textInput.value = text;
  }

  return { show, setEnabled, focus, suggest };
}
