import { test } from 'node:test';
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFile } from 'node:fs/promises';
import { revcomp } from '../../src/scripts/traceviewer.js';
import { api, download, withPage } from './harness.mjs';

// ==================== FIXTURES ====================
// A small valid chromatogram whose signal and calls encode the given bases.
function chromatogram(bases) {
  const short = values => Buffer.concat(values.map(value => { const b = Buffer.alloc(2); b.writeInt16BE(value); return b; }));
  const signal = base => short(Array.from({ length: bases.length * 10 }, (_, i) =>
    (bases[Math.floor(i / 10)] === base ? [0, 0, 100, 400, 800, 1000, 800, 400, 100, 0][i % 10] : 0)));
  const tags = [
    ['PBAS', 2, 2, 1, Buffer.from(bases)], ['PCON', 2, 2, 1, Buffer.alloc(bases.length, 50)],
    ['PLOC', 2, 4, 2, short([...bases].map((_, i) => i * 10 + 5))], ['FWO_', 1, 2, 1, Buffer.from('GATC')],
    ...[...'GATC'].map((base, i) => ['DATA', 9 + i, 4, 2, signal(base)]),
  ];
  const header = Buffer.alloc(128), directory = Buffer.alloc(28 * tags.length), payload = [];
  header.write('ABIF');
  header.writeUInt16BE(101, 4);
  header.writeUInt32BE(tags.length, 18);
  header.writeUInt32BE(128, 26);
  let offset = 128 + directory.length;
  for (const [i, [name, number, type, size, data]] of tags.entries()) {
    const at = i * 28;
    directory.write(name, at);
    for (const [value, position, width] of [[number, 4, 4], [type, 8, 2], [size, 10, 2], [data.length / size, 12, 4], [data.length, 16, 4]]) {
      directory.writeUIntBE(value, at + position, width);
    }
    if (data.length <= 4) data.copy(directory, at + 20);
    else {
      directory.writeUInt32BE(offset, at + 20);
      offset += data.length;
      payload.push(data);
    }
  }
  return Buffer.concat([header, directory, ...payload]);
}

// Each sample has its own sequence and its own read length.
const bases = index => {
  const code = [...index.toString(4).padStart(4, '0')].map(digit => 'ACGT'[digit]).join('');
  return `${code}GATTACAGGCTTAACGTCCATGCAAGTTCAGGTACCTTGA${'ACGTTGCA'.repeat(13)}`.slice(0, 60 + index);
};
const upload = (name, sequence) => ({ name, mimeType: 'application/octet-stream', buffer: chromatogram(sequence) });
const pair = (index, name = `P${index}`) => [upload(`${name}_1492R.ab1`, revcomp(bases(index))), upload(`${name}_27F.ab1`, bases(index))];
const fasta = (header, sequence, report = '') => `>${header}\n${sequence}\n${report}`;

function postedFields(request) {
  const fields = {};
  for (const part of request.postDataBuffer().toString('latin1').split(/\r\n?--/)) {
    const [, name, filename] = part.match(/name="([^"]*)"(?:; filename="([^"]*)")?/) || [];
    if (!name) continue;
    const value = part.slice(part.indexOf('\r\n\r\n') + 4);
    fields[name] = filename === undefined ? value : { filename, bases: value.match(/[ACGT]{40,}/)[0] };
  }
  return fields;
}

// Answer from the uploaded bases, never from the file name.
function analysis({ fileF, fileR, primerF, ...fields }, { rejected = false, untrimmed = false, mixed } = {}) {
  const length = fileF.bases.length;
  const [first, last] = fields.trimF ? fields.trimF.split(':').map(Number) : [1, length];
  const full = fileF.bases.slice(first - 1, last);
  const parameters = Object.fromEntries(['mottCutoff', 'minPhred', 'secondary_peak_threshold'].map(key => [key, Number(fields[key])]));
  if (fields.trimF) parameters.trimF = fields.trimF;
  const direction = (key, file) => [key, { filename: file.filename, sha256: `sha-${file.filename}` }];
  const response = {
    warnings: [],
    summary: { trim_f: [first - 1, last, length], secondary_peak_candidates: { schema_version: 1, minimum_threshold: 1, forward: [], reverse: [] } },
    outputs: { read_forward: fasta('Forward_Read', full, '\n# Read report\n'), read_forward_iupac: fasta('Forward_Read_IUPAC', full) },
    analysis: {
      schema_version: 1, request_id: `request-${fileF.filename}`, created_at: '2026-12-23T00:00:00Z', parameters,
      inputs: Object.fromEntries([direction('forward', fileF), ...(fileR ? [direction('reverse', fileR)] : [])]),
      software: { revision: 'fixture' }, outputs: {}, primer_outcomes: {},
    },
  };
  if (mixed) {
    const facts = part => ({ mixed_signal: part ?? null });
    response.summary.reads = { forward: facts(mixed.forward), ...(fileR && { reverse: facts(mixed.reverse) }) };
  }
  if (!fileR) return response;
  const strict = rejected ? '' : full.slice(2, -2);
  Object.assign(response.outputs, {
    consensus_strict: fasta('Consensus_Strict', strict, '\n# High confidence report\n'),
    consensus_full: fasta('Consensus', full, '\n# Full merge report\n'),
    read_reverse: fasta('Reverse_Read', fileR.bases, '\n# Read report\n'), read_reverse_iupac: fasta('Reverse_Read_IUPAC', fileR.bases),
    ...(primerF && { primer_trim: untrimmed ? fasta('Consensus_primer_trimmed', full, '\n# Forward primer fallback: no match.\n')
      : fasta('Consensus_primer_trimmed', full.slice(10), '\n# Forward primer anchored span [1 - 10].\n') }),
  });
  const view = (start, end) => ({ span: start < end ? [start, end] : null, notes: [] });
  Object.assign(response.summary, {
    trim_r: [0, fileR.bases.length, fileR.bases.length], orientation: 'revcomp', overlap_passed: !rejected,
    alignment: {
      schema_version: 1, forward: full, reverse: full, overlap_span: [0, full.length], conflicts: [],
      primer_sites: primerF && !untrimmed ? { forward: [0, 10], reverse: null } : null,
      outputs: {
        consensus_full: view(0, full.length), consensus_strict: rejected ? view(0, 0) : view(2, full.length - 2),
        primer_trim: primerF ? view(untrimmed ? 0 : 10, full.length) : undefined,
      },
    },
  });
  if (rejected) response.warnings.push('WARNING: Overlap validation failed. =Check <b>both</b> files.');
  return response;
}

// `respond` may return { status, error, request_id }, 'offline', options of analysis(), or a promise of those.
async function mockApi(page, respond = () => ({})) {
  const requests = [];
  await page.route(api, async route => {
    const fields = postedFields(route.request());
    const name = fields.fileF.filename;
    requests.push({ name, fields });
    const answer = await respond(name, requests.filter(request => request.name === name).length, fields);
    const headers = { 'access-control-allow-origin': '*' };
    try {
      if (answer === 'offline') await route.abort('connectionrefused');
      else if (answer.status) await route.fulfill({ status: answer.status, headers, json: answer });
      else await route.fulfill({ headers, json: analysis(fields, answer) });
    } catch { /* the page stopped this request */ }
  });
  return requests;
}

// ==================== HELPERS ====================
const button = (page, name) => page.getByRole('button', { name, exact: true });
const row = (page, name) => page.locator('#batchTable tbody tr').filter({ has: button(page, `Open ${name}`) });
const batchStatus = (page, pattern) => page.waitForFunction(source => new RegExp(source).test(document.querySelector('#batchStatus').textContent), pattern.source);
const plainSpaces = text => text.replaceAll('\u00a0', ' ');
const names = page => page.locator('#batchTable .batch-name input').evaluateAll(inputs => inputs.map(input => input.value));
const states = page => page.locator('#batchTable .batch-state').allTextContents();

async function addFiles(page, files) {
  await page.locator('#batchFiles').setInputFiles(files);
  await page.waitForFunction(() => document.querySelector('#uploadSection').getAttribute('aria-busy') === 'false');
}
async function startBatch(page, files) {
  await page.getByRole('switch', { name: 'Multiple samples' }).check();
  await addFiles(page, files);
}
async function analyzeAll(page, pattern = /analyzed/) {
  await page.locator('#batchAnalyzeBtn').click();
  await batchStatus(page, pattern);
}
// Open an analyzed sample. The title changes at once, the results follow when both files are read.
async function openSample(page, name) {
  await button(page, `Open ${name}`).click();
  await page.waitForFunction(name => document.querySelector('#batchSampleTitle').textContent.startsWith(`${name} (`)
    && document.querySelector('#results').style.display === 'block', name);
}
async function downloadZip(page) {
  const { name, path } = await download(page, button(page, 'Download all (.zip)'));
  assert.match(name, /^SangerAnalyst-batch-\d{4}-\d\d-\d\d\.zip$/);
  const script = 'import json,sys,zipfile\nwith zipfile.ZipFile(sys.argv[1]) as z:\n assert z.testzip() is None\n print(json.dumps({i.filename: z.read(i).decode() for i in z.infolist()}))';
  const files = JSON.parse(execFileSync('python3', ['-I', '-c', script, path], { encoding: 'utf8', maxBuffer: 1 << 27 }));
  const [header, ...rows] = files['summary.tsv'].split('\n').slice(0, -1).map(line => line.split('\t'));
  return { files, summary: rows.map(cells => Object.fromEntries(header.map((key, i) => [key, cells[i]]))) };
}
// Request IDs that a problem report would include.
async function reportedRequests(page) {
  await page.locator('#reportLink').click();
  const ids = await page.locator('#fbRequestId').textContent();
  assert.equal(await page.locator('#fbRequestRow').isVisible(), Boolean(ids));
  await page.locator('#modalClose').click();
  await page.waitForFunction(() => !document.querySelector('#overlay').classList.contains('show'));
  return ids;
}
const records = text => Object.fromEntries((text || '').split('>').slice(1).map(record => {
  const [header, ...lines] = record.trimEnd().split('\n');
  return [header, lines.join('')];
}));

// ==================== TESTS ====================
test('24 pairs survive errors, a lost connection and a retry, and export under their own names', () => withPage(async page => {
  const requests = await mockApi(page, (name, attempt) => {
    if (name === 'P5_27F.ab1') return { status: 400, error: 'The reverse chromatogram could not be read. <img src=x onerror=alert(1)>' };
    if (name === 'P7_27F.ab1') return { rejected: true };
    if (name === 'P9_27F.ab1' && attempt === 1) return { status: 500, error: 'hidden detail', request_id: '9'.repeat(32) };
    if (name === 'P12_27F.ab1' && attempt === 1) return 'offline';
    return {};
  });
  const samples = Array.from({ length: 24 }, (_, i) => i + 1);
  // Upload order must not matter.
  await startBatch(page, samples.flatMap(index => pair(index)).sort((a, b) => bases(a.name.length).localeCompare(bases(b.name.length)) || b.name.localeCompare(a.name)));
  assert.equal(await page.locator('#batchHeading').textContent(), '24 samples');
  assert.equal(await page.locator('#batchCount').textContent(), '24 read pairs');
  assert.deepEqual(await names(page), samples.map(index => `P${index}`), 'natural order');
  await page.getByLabel('Forward primer (optional)').fill('GATTACAGGC');

  await analyzeAll(page, /Paused/);
  assert.match(await page.locator('#batchStatus').textContent(), /^Paused: Could not reach the analysis server.* 9 of 24 samples analyzed, 2 failed\. The ZIP covers the finished samples and lists 15 without a result\.$/);
  assert.equal(requests.length, 12, 'an unreachable server stops the run after one attempt');
  assert.deepEqual(await states(page), samples.map(i => (i === 5 || i === 9 ? 'Failed' : i === 7 ? 'Overlap not validated' : i < 12 ? 'Assembled' : 'Waiting')));
  assert.match(await row(page, 'P5').textContent(), /could not be read\. <img src=x/, 'server text is shown as text');
  assert.equal(await page.locator('#batchTable img').count(), 0);
  assert.match(await row(page, 'P9').textContent(), /Analysis failed on the server.* Request ID: 99999999/);
  assert.equal(await reportedRequests(page), '99999999', 'later requests do not hide the failed one');

  await page.getByRole('button', { name: 'Analyze 15 remaining samples' }).click();
  await batchStatus(page, /14 of 15 samples analyzed, 1 failed\./);
  assert.equal(requests.length, 27, 'finished samples are not sent again');
  assert.equal(requests.at(-1).name, 'P12_27F.ab1', 'a sample without an answer cannot hold up the others again');
  assert.equal(await reportedRequests(page), '');
  assert.equal(await page.getByRole('button', { name: 'Retry 1 failed sample', exact: true }).isEnabled(), true);
  assert.match(await row(page, 'P3').textContent(), /AssembledHigh confidence: 59 bp, 0 NFull merge: 63 bp, 0 NPrimer trimmed: 53 bp, 0 N/);
  assert.match(await row(page, 'P7').textContent(), /Overlap not validatedCandidate merge: 67 bp, 0 N1 warning/);

  const { files, summary } = await downloadZip(page);
  const accepted = samples.filter(index => index !== 5 && index !== 7);
  const expected = (label, slice) => Object.fromEntries(accepted.map(index => [`P${index} ${label}`, slice(bases(index))]));
  assert.deepEqual(records(files['high-confidence-consensus.fasta']), expected('high-confidence-consensus', text => text.slice(2, -2)));
  assert.deepEqual(records(files['full-merge.fasta']), expected('full-merge', text => text));
  assert.deepEqual(records(files['primer-trimmed-consensus.fasta']), expected('primer-trimmed-consensus', text => text.slice(10)));
  assert.deepEqual(records(files['overlap-not-validated-full-merge.fasta']), { 'P7 full-merge overlap-not-validated': bases(7) });
  assert.deepEqual(records(files['overlap-not-validated-primer-trimmed-consensus.fasta']), { 'P7 primer-trimmed-consensus overlap-not-validated': bases(7).slice(10) });
  for (const index of accepted) {
    const folder = `samples/P${index}/SangerAnalyst-P${index}`;
    assert.equal(files[`${folder}_27F-full-merge.fasta`].split('\n').slice(1).join(''), bases(index));
    assert.equal(files[`${folder}_1492R-reverse-primary.fasta`].split('\n').slice(1).join(''), revcomp(bases(index)));
    assert.match(files[`${folder}_27F-high-confidence-consensus.txt`], /# High confidence report/);
  }
  assert.ok(Object.keys(files).every(path => !path.startsWith('samples/P5/') && !path.startsWith('samples/P7/')));
  assert.deepEqual(summary.map(line => line.fasta_id), samples.map(index => `P${index}`));
  assert.deepEqual([summary[4].status, summary[4].folder], ['failed', '']);
  assert.match(summary[4].message, /could not be read/);
  assert.deepEqual([summary[6].status, summary[6].full_merge_bases, summary[6].unvalidated_merge_bases, summary[6].folder],
    ['overlap not validated', '', '67', 'overlap-not-validated/P7/']);
  const manifest = JSON.parse(files['manifest.json']);
  assert.deepEqual(manifest.missing, [{ sample: 'P5', status: 'failed' }]);
  assert.deepEqual([manifest.settings, manifest.primers], [
    { mottCutoff: 0.1, minPhred: 20, secondary_peak_threshold: 33 }, { forward: 'GATTACAGGC', reverse: null },
  ]);
  assert.deepEqual(manifest.samples[0].inputs.reverse, { filename: 'P1_1492R.ab1', sha256: 'sha-P1_1492R.ab1' });
  assert.deepEqual(manifest.samples[6].warnings, ['WARNING: Overlap validation failed. =Check <b>both</b> files.']);
}));

test('unclear files stay separate until the user pairs, swaps, renames, splits or removes them', () => withPage(async page => {
  const requests = await mockApi(page);
  await startBatch(page, [
    ...pair(1), upload('X_F.ab1', bases(2)), upload('X-F.ab1', bases(3)), upload('X_R.ab1', revcomp(bases(2))),
    upload('solo.ab1', bases(4)), upload('copy.ab1', bases(4)), upload('Sample_1.ab1', bases(5)), upload('Sample_2.ab1', bases(6)),
  ]);
  assert.deepEqual(await names(page), ['copy', 'P1', 'Sample_1', 'Sample_2', 'solo', 'X_F', 'X_R', 'X-F']);
  assert.equal(await page.locator('#batchCount').textContent(), '1 read pair and 7 single reads');
  assert.match(await row(page, 'X_R').textContent(), /More than one file has this sample name\./);
  assert.match(await row(page, 'Sample_1').textContent(), /No read direction in the file name\./);
  assert.match(await row(page, 'P1').textContent(), /Paired by a partial name match\. Check both files\./);
  await page.waitForFunction(() => document.querySelector('#batchTable').textContent.includes('solo.ab1 has the same contents as copy.ab1.'));

  // Keyboard: choose the mate from the unpaired reads, then confirm.
  await button(page, 'Pair X_R with another read').press('Enter');
  const mate = page.getByLabel('Other read for X_R');
  assert.equal(await mate.evaluate(select => select === document.activeElement), true);
  assert.deepEqual(await mate.locator('option').allTextContents(), ['copy.ab1', 'Sample_1.ab1', 'Sample_2.ab1', 'solo.ab1', 'X_F.ab1', 'X-F.ab1']);
  await mate.press('Escape');
  assert.equal(await button(page, 'Pair X_R with another read').evaluate(el => el === document.activeElement), true);
  await button(page, 'Pair X_R with another read').click();
  await page.getByLabel('Other read for X_R').selectOption('X_F.ab1');
  await button(page, 'Pair X_R with the chosen read').click();
  assert.deepEqual(await names(page), ['copy', 'P1', 'Sample_1', 'Sample_2', 'solo', 'X', 'X-F']);
  assert.deepEqual(await row(page, 'X').locator('.batch-file').allTextContents(), ['FX_F.ab1', 'RX_R.ab1'], 'the forward file comes first');

  await button(page, 'Swap the forward and reverse reads of X').click();
  assert.deepEqual(await row(page, 'X').locator('.batch-file').allTextContents(), ['FX_R.ab1', 'RX_F.ab1']);
  await button(page, 'Swap the forward and reverse reads of X').click();

  // Leaving the name field by clicking a button must not swallow that click.
  await row(page, 'X').getByLabel('Sample name').fill('  Liver   7 ');
  await button(page, 'Remove Sample_2').click();
  assert.deepEqual(await names(page), ['copy', 'P1', 'Sample_1', 'solo', 'Liver 7', 'X-F']);
  await row(page, 'solo').getByLabel('Sample name').fill('p1');
  await page.keyboard.press('Tab');
  assert.equal(await button(page, 'Open p1').evaluate(el => el === document.activeElement), true);
  assert.match(await row(page, 'P1').textContent(), /Another sample has the same name\./);
  await button(page, 'Split P1 into two samples').click();
  assert.deepEqual(await names(page), ['copy', 'P1_27F', 'P1_1492R', 'Sample_1', 'p1', 'Liver 7', 'X-F']);
  await addFiles(page, pair(9));
  assert.deepEqual((await names(page)).slice(1, 3), ['P1_27F', 'P1_1492R'], 'new files do not undo a split');
  assert.equal(await row(page, 'P9').locator('.batch-notes').textContent(), '', 'the list already shows that 27F and 1492R are primers');

  await analyzeAll(page, /8 of 8 samples analyzed/);
  assert.deepEqual(requests.find(request => request.name === 'X_F.ab1').fields.fileR.filename, 'X_R.ab1');
  assert.equal(requests.filter(request => request.fields.fileR).length, 2);
  assert.match(await row(page, 'P1_1492R').textContent(), /Single readPrimary calls: 61 bp, 0 N/);
  const { files } = await downloadZip(page);
  assert.deepEqual(records(files['full-merge.fasta']), { 'Liver_7 full-merge': bases(2), 'P9 full-merge': bases(9) });
  assert.equal(records(files['single-reads.fasta'])['P1_1492R single-read'], revcomp(bases(1)));
  assert.equal(Object.keys(records(files['single-reads.fasta'])).length, 6);

  page.once('dialog', dialog => dialog.accept());
  await button(page, 'Remove all').click();
  assert.equal(await page.locator('#batchList').isVisible(), false);
}));

test('unusable files are listed, repeats are ignored and the list stops at 96 samples', () => withPage(async page => {
  await startBatch(page, [
    ...pair(1), { name: 'notes.txt', mimeType: 'text/plain', buffer: Buffer.from('ABIF') },
    { name: '<b>bad</b>.ab1', mimeType: 'application/octet-stream', buffer: Buffer.from('nope') },
    { name: 'large.ab1', mimeType: 'application/octet-stream', buffer: Buffer.concat([Buffer.from('ABIF'), Buffer.alloc(5_000_000)]) },
  ]);
  const rejected = page.locator('#batchRejected');
  assert.deepEqual(await rejected.locator('li').allTextContents(), [
    'notes.txt Not an .ab1 or .abi file.', '<b>bad</b>.ab1 Missing ABIF signature.', 'large.ab1 Larger than 5 MB.',
  ]);
  assert.equal(await rejected.locator('b').count(), 0);

  // The same files again, dropped on the upload area together with a new pair.
  const files = [...pair(1), ...pair(2)].map(({ name, buffer }) => ({ name, data: buffer.toString('base64') }));
  const drop = files => page.evaluate(async files => {
    const transfer = new DataTransfer();
    for (const { name, data } of files) {
      const bytes = Uint8Array.from(atob(data), letter => letter.charCodeAt(0));
      const known = [...document.querySelector('#batchFiles').files].find(file => file.name === name);
      transfer.items.add(known || new File([bytes], name));
    }
    document.querySelector('#uploadSection').dispatchEvent(new DragEvent('drop', { bubbles: true, cancelable: true, dataTransfer: transfer }));
  }, files);
  await drop(files);
  await batchStatus(page, /^Added 2 files\. 2 files are already in the list\.$/);
  assert.deepEqual(await names(page), ['P1', 'P2']);
  assert.equal(await rejected.isVisible(), false);

  await addFiles(page, Array.from({ length: 96 }, (_, i) => upload(`read${i + 1}.ab1`, bases(i % 40))));
  assert.equal(await page.locator('#batchHeading').textContent(), '96 samples');
  assert.deepEqual(await rejected.locator('li').allTextContents(), ['read95.ab1 The list holds up to 96 samples.', 'read96.ab1 The list holds up to 96 samples.']);

  // Splitting a pair may exceed the limit. Another file must not push out a listed sample.
  await button(page, 'Split P1 into two samples').click();
  const listed = await names(page);
  await addFiles(page, [upload('late.ab1', bases(7))]);
  assert.deepEqual(await names(page), listed);
  assert.equal(listed.length, 97);
  assert.deepEqual(await rejected.locator('li').allTextContents(), ['late.ab1 The list holds up to 96 samples.']);
  assert.equal(await page.locator('#batchStatus').textContent(), '');
}));

test('stopping keeps finished samples, and the partial ZIP names what is missing', () => withPage(async page => {
  let release;
  const gate = new Promise(resolve => { release = resolve; });
  const requests = await mockApi(page, async (name, attempt) => {
    if (name === 'P3_27F.ab1' && attempt === 1) await gate;
    return {};
  });
  await startBatch(page, [1, 2, 3, 4].flatMap(index => pair(index)));
  await page.locator('#batchAnalyzeBtn').click();
  await batchStatus(page, /^Analyzing 3 of 4: P3$/);
  const leaving = () => page.evaluate(() => {
    const event = new Event('beforeunload', { cancelable: true });
    window.dispatchEvent(event);
    return event.defaultPrevented;
  });
  assert.equal(await leaving(), true);
  assert.equal(await page.locator('#batchProgress').evaluate(bar => `${bar.value}/${bar.max}`), '2/4');
  for (const control of [page.locator('#mottCutoff'), button(page, 'Open P1'), page.locator('#batchFiles'), button(page, 'Download all (.zip)'), page.locator('#batchAnalyzeBtn')]) {
    assert.equal(await control.isDisabled(), true);
  }
  assert.equal(await button(page, 'Stop').evaluate(el => el === document.activeElement), true);
  await button(page, 'Stop').click();
  await batchStatus(page, /^Stopped\. 2 of 4 samples analyzed\. The ZIP covers the finished samples and lists 2 without a result\.$/);
  release();
  assert.deepEqual(await states(page), ['Assembled', 'Assembled', 'Waiting', 'Waiting']);
  assert.equal(await button(page, 'Stop').isVisible(), false);
  assert.equal(await page.locator('#batchProgress').isVisible(), false);
  assert.equal(await leaving(), false);

  const { files, summary } = await downloadZip(page);
  assert.deepEqual(Object.keys(records(files['full-merge.fasta'])), ['P1 full-merge', 'P2 full-merge']);
  assert.deepEqual(summary.map(({ sample, status }) => `${sample} ${status}`), ['P1 assembled', 'P2 assembled', 'P3 not analyzed', 'P4 not analyzed']);
  assert.deepEqual(JSON.parse(files['manifest.json']).missing.map(({ sample }) => sample), ['P3', 'P4']);

  await page.getByRole('button', { name: 'Analyze 2 remaining samples' }).click();
  await batchStatus(page, /^2 of 2 samples analyzed\.$/);
  assert.deepEqual(requests.map(({ name }) => name[1]), ['1', '2', '3', '3', '4']);
}));

test('a finished sample that opens after a run has started stays locked until the run ends', () => withPage(async page => {
  let answer;
  const gate = new Promise(resolve => { answer = resolve; });
  await mockApi(page, async name => {
    if (name === 'P2_27F.ab1') await gate;
    return {};
  });
  await startBatch(page, pair(1));
  await analyzeAll(page, /^1 of 1 sample analyzed\.$/);
  await addFiles(page, pair(2));
  // The traces of P1 are still being read when the run starts.
  await page.evaluate(() => {
    const read = Blob.prototype.arrayBuffer, held = new Promise(resolve => { window.finishReading = resolve; });
    Blob.prototype.arrayBuffer = async function () { await held; return read.call(this); };
    document.querySelector('[aria-label="Open P1"]').click();
  });
  await page.locator('#batchAnalyzeBtn').click();
  await batchStatus(page, /^Analyzing 1 of 1: P2$/);
  await page.evaluate(() => window.finishReading());
  await page.locator('#results').waitFor({ state: 'visible' });
  const disabled = () => page.locator('#results .result-controls button:visible').evaluateAll(buttons => buttons.map(button => button.disabled));
  const during = await disabled();
  assert.ok(during.length > 1 && during.every(Boolean), `disabled during the run: ${during}`);
  answer();
  await batchStatus(page, /^1 of 1 sample analyzed\.$/);
  assert.deepEqual(await disabled(), during.map(() => false));
}));

test('changed inputs block the export until they change back or the samples are rerun', () => withPage(async page => {
  const requests = await mockApi(page);
  await startBatch(page, [1, 2].flatMap(index => pair(index)));
  await analyzeAll(page);
  await openSample(page, 'P1');
  const zip = button(page, 'Download all (.zip)'), copy = page.locator('.copy-fasta-btn[data-target="strict"]');
  await page.waitForFunction(text => document.querySelector('#strict').textContent.includes(text), bases(1).slice(2, -2).slice(0, 57));
  assert.deepEqual([await zip.isEnabled(), await copy.isEnabled()], [true, true]);

  const cutoff = page.locator('#mottCutoff');
  await cutoff.fill('0.2');
  assert.deepEqual(await states(page), ['Out of date', 'Out of date']);
  assert.match(await page.locator('#batchStatus').textContent(), /^Inputs changed after 2 samples were analyzed\. Analyze again before downloading\.$/);
  assert.deepEqual([await zip.isDisabled(), await copy.isDisabled(), await page.locator('#staleResultNotice').isVisible()], [true, true, true]);
  await cutoff.fill('0.1');
  assert.deepEqual(await states(page), ['Assembled', 'Assembled']);
  assert.deepEqual([await zip.isEnabled(), await copy.isEnabled(), await page.locator('#staleResultNotice').isVisible()], [true, true, false]);
  await page.getByRole('button', { name: 'Toggle Forward primer input mode' }).click();
  assert.deepEqual(await states(page), ['Assembled', 'Assembled'], 'an empty primer field is no primer in either input mode');
  await page.getByRole('button', { name: 'Toggle Forward primer input mode' }).click();

  // Adding or running other samples leaves the open result usable.
  await addFiles(page, pair(3));
  assert.deepEqual([await copy.isEnabled(), await zip.isEnabled()], [true, true]);
  await analyzeAll(page, /1 of 1 sample analyzed/);
  assert.deepEqual([await copy.isEnabled(), await zip.isEnabled()], [true, true]);
  await button(page, 'Remove P3').click();
  requests.length = 2;

  const primer = page.getByLabel('Forward primer (optional)');
  await primer.fill('GATT');
  await page.getByRole('button', { name: 'Analyze 2 samples' }).click();
  await page.waitForFunction(() => /at least 10 bases/.test(document.querySelector('#status').textContent));
  assert.equal(await primer.evaluate(el => el === document.activeElement), true);
  assert.equal(requests.length, 2, 'an invalid primer sends nothing');
  await primer.fill('GATTACAGGC');
  await page.getByRole('button', { name: 'Analyze 2 samples' }).click();
  await batchStatus(page, /^2 of 2 samples analyzed\.$/);
  assert.deepEqual(requests.slice(2).map(({ fields }) => fields.primerF), ['GATTACAGGC', 'GATTACAGGC']);
  await page.getByRole('tab', { name: 'Primer trimmed', exact: true }).waitFor(); // the open sample shows its new result
  assert.equal(await zip.isEnabled(), true);

  // Both buttons beside the primer remove it, so results that used it are out of date.
  for (const name of ['Clear Forward primer', 'Toggle Forward primer input mode']) {
    await button(page, name).click();
    assert.deepEqual(await states(page), ['Out of date', 'Out of date'], name);
    assert.deepEqual([await zip.isDisabled(), await copy.isDisabled(), await page.getByRole('button', { name: 'Analyze 2 samples' }).isEnabled()], [true, true, true]);
    if (await page.locator('#primerF-file').isVisible()) await button(page, 'Toggle Forward primer input mode').click();
    await primer.fill('GATTACAGGC');
    assert.deepEqual(await states(page), ['Assembled', 'Assembled'], name);
  }
}));

test('a manual read range belongs to its own file and reruns only that sample', () => withPage(async page => {
  const requests = await mockApi(page);
  await startBatch(page, [1, 2].flatMap(index => pair(index)));
  await analyzeAll(page);
  await openSample(page, 'P2');
  await page.getByText('Manual trimming', { exact: true }).click();
  await page.getByText('Enter base numbers', { exact: true }).click();
  const forward = page.getByRole('group', { name: 'Forward read' });
  assert.equal(await forward.getByLabel('Last base').getAttribute('max'), String(bases(2).length), 'the open sample supplies the chromatogram');
  await forward.getByLabel('First base').fill('3');
  await forward.getByLabel('Last base').fill('50');
  assert.deepEqual(await states(page), ['Assembled', 'Out of date']);
  await button(page, 'Analyze this sample').click();
  await batchStatus(page, /^1 of 1 sample analyzed\.$/);
  assert.equal(requests.length, 3);
  assert.deepEqual([requests[2].name, requests[2].fields.trimF, requests[2].fields.trimR], ['P2_27F.ab1', '3:50', undefined]);
  assert.match(await row(page, 'P2').textContent(), /Full merge: 48 bp/);
  assert.equal(await button(page, 'Analyze this sample').isVisible(), false);
  await page.waitForFunction(() => document.querySelector('#manualRangeNotice').textContent.includes('forward read bases 3–50'));

  await openSample(page, 'P1');
  await page.waitForFunction(length => document.querySelector('#trimEndF').max === length, String(bases(1).length));
  assert.equal(await forward.getByLabel('First base').inputValue(), '');
  const { files } = await downloadZip(page);
  assert.deepEqual(records(files['full-merge.fasta']), { 'P1 full-merge': bases(1), 'P2 full-merge': bases(2).slice(2, 50) });
  assert.deepEqual(JSON.parse(files['manifest.json']).samples.map(({ parameters }) => parameters.trimF), [undefined, '3:50']);
}));

test('manual edits stay with their sample and reach the ZIP', () => withPage(async page => {
  await mockApi(page);
  await startBatch(page, [1, 2].flatMap(index => pair(index)));
  await analyzeAll(page);
  await openSample(page, 'P1');
  const strict = index => bases(index).slice(2, -2);
  const shown = async () => (await page.locator('#strict').textContent()).split('\n').slice(1).join('');
  const showing = sequence => page.waitForFunction(text => document.querySelector('#strict').textContent.split('\n').slice(1).join('') === text, sequence);
  await showing(strict(1));
  await page.locator('#consensusEditor summary').click();
  await page.getByLabel('FASTA position').fill('2');
  await page.getByLabel('Use base').selectOption('R');
  await button(page, 'Apply base').click();
  await page.getByLabel('FASTA position').fill('6');
  await button(page, 'Delete base').click();
  const edited = `${strict(1)[0]}R${strict(1).slice(2, 5)}${strict(1).slice(6)}`;
  assert.equal(await shown(), edited);
  assert.match(await row(page, 'P1').textContent(), /2 edits/);

  await button(page, 'Open the next sample').click();
  await showing(strict(2));
  assert.equal(await page.locator('#consensusEditor summary').textContent(), 'Edit consensus bases');
  assert.equal(await button(page, 'Open the next sample').isDisabled(), true);
  await button(page, 'Open the previous sample').click();
  await showing(edited);
  assert.equal(await page.locator('#consensusEditor summary').textContent(), 'Edit consensus bases (2 changed)');
  assert.equal(await button(page, 'Review deleted base 6').count(), 1);

  const single = await download(page, page.locator('.download-fasta-btn[data-target="strict"]'));
  const { files, summary } = await downloadZip(page);
  assert.equal(single.name, 'SangerAnalyst-P1_27F-high-confidence-consensus-edited.fasta');
  assert.equal(files[`samples/P1/${single.name}`].split('\n').slice(1).join(''), edited);
  assert.match(files[`samples/P1/${single.name.replace('.fasta', '.txt')}`], /# Manual FASTA edits.*\n# 2\t[ACGT]\tR\n# 6\t[ACGT]\tdeleted\n$/);
  assert.deepEqual(records(files['high-confidence-consensus.fasta']), {
    'P1 high-confidence-consensus edited': edited, 'P2 high-confidence-consensus': strict(2),
  });
  assert.deepEqual(summary.map(line => line.manual_edits), ['2', '']);
  await button(page, 'Back to samples ↑').click();
  assert.equal(await button(page, 'Open P1').evaluate(el => el === document.activeElement), true);

  // Edits cannot be recomputed, so actions that drop them ask first.
  const questions = [];
  let answer = false;
  page.on('dialog', dialog => { questions.push(dialog.message()); return answer ? dialog.accept() : dialog.dismiss(); });
  await button(page, 'Swap the forward and reverse reads of P1').click();
  await page.locator('#mottCutoff').fill('0.2');
  await page.getByRole('button', { name: 'Analyze 2 samples' }).click();
  assert.deepEqual(questions, Array(2).fill('This removes your manual edits in 1 sample. Continue?'));
  await page.locator('#mottCutoff').fill('0.1');
  assert.match(await row(page, 'P1').textContent(), /2 edits/);
  answer = true;
  await page.locator('#mottCutoff').fill('0.2');
  await page.getByRole('button', { name: 'Analyze 2 samples' }).click();
  await batchStatus(page, /^2 of 2 samples analyzed\.$/);
  await showing(strict(1));
  assert.doesNotMatch(await row(page, 'P1').textContent(), /edit/);
}));

test('each mode keeps its own files, and batch results never appear in the other modes', () => withPage(async page => {
  await mockApi(page);
  const batch = page.getByRole('switch', { name: 'Multiple samples' }), single = page.getByRole('switch', { name: 'Single chromatogram' });
  const [reverse, forward] = pair(20, 'own');
  await page.locator('#fileF').setInputFiles(forward);
  await page.locator('#fileR').setInputFiles(reverse);
  await button(page, 'Analyze').click();
  await page.waitForFunction(() => document.querySelector('#status').textContent === 'Analysis complete.');
  assert.equal(await page.locator('#results').isVisible(), true);

  await startBatch(page, pair(1));
  assert.deepEqual([await page.locator('#results').isVisible(), await page.locator('#traceSection').isVisible(), await page.locator('#pairedReads').isVisible()], [false, false, false]);
  assert.deepEqual([await button(page, 'Analyze').isVisible(), await page.locator('#loadDemoBtn').isVisible()], [false, false]);
  await analyzeAll(page);
  await openSample(page, 'P1');
  await page.waitForFunction(() => document.querySelector('#results').style.display === 'block');

  await single.check();
  assert.equal(await batch.isChecked(), false);
  assert.deepEqual([await page.locator('#results').isVisible(), await page.locator('#batchPanel').isVisible(), await page.locator('#batchSampleBar').isVisible()], [false, false, false]);
  assert.equal(await page.locator('#fileSingle').isVisible(), true);
  await single.uncheck();
  assert.equal(await page.locator('#fileF').evaluate(input => input.files[0].name), 'own_27F.ab1');
  await page.waitForFunction(length => document.querySelector('#trimEndF').max === length, String(bases(20).length));
  assert.deepEqual([await button(page, 'Analyze').isEnabled(), await page.locator('#results').isVisible()], [true, false]);

  await batch.check();
  await page.waitForFunction(text => document.querySelector('#results').style.display === 'block' && document.querySelector('#strict').textContent.includes(text), bases(1).slice(2, 40));
  assert.deepEqual(await states(page), ['Assembled']);
}));

test('local Flask: a batch exports the same sequences as separate runs', { skip: !process.env.SANGER_INTEGRATION }, () => withPage(async page => {
  const [forward, reverse] = await Promise.all(['fwd_control.ab1', 'rev_control.ab1'].map(name => readFile(new URL(`../../public/demo/${name}`, import.meta.url))));
  const file = (name, buffer) => ({ name, mimeType: 'application/octet-stream', buffer });
  await startBatch(page, [file('S1_27F.ab1', forward), file('S1_1492R.ab1', reverse), file('S2.ab1', reverse)]);
  await analyzeAll(page, /^2 of 2 samples analyzed\.$/);
  assert.match(await row(page, 'S1').textContent(), /AssembledHigh confidence: 363 bp, 0 NFull merge: 429 bp, 3 N/);
  const { files } = await downloadZip(page);
  await page.getByRole('switch', { name: 'Multiple samples' }).uncheck();
  await page.locator('#fileF').setInputFiles(file('S1_27F.ab1', forward));
  await page.locator('#fileR').setInputFiles(file('S1_1492R.ab1', reverse));
  await button(page, 'Analyze').click();
  await page.waitForFunction(() => document.querySelector('#status').textContent === 'Analysis complete.');
  for (const [tab, target] of [['High confidence', 'strict'], ['Full merge', 'full'], ['Forward read', 'readF'], ['Reverse read', 'readR']]) {
    await page.getByRole('tab', { name: tab, exact: true }).click();
    for (const kind of ['download-fasta-btn', 'download-btn']) {
      const { name, path } = await download(page, page.locator(`.${kind}[data-target="${target}"]`));
      assert.equal(files[`samples/S1/${name}`], await readFile(path, 'utf8'), name);
    }
  }
  assert.match(files['samples/S2/SangerAnalyst-S2-single-read-primary.fasta'], /^>Single_Read\n[ACGTN\n]+$/);
}));

test('the sample list fits a phone and keeps its table meaning', () => withPage(async page => {
  await mockApi(page, name => ({ rejected: name.startsWith('P2') }));
  await startBatch(page, [...pair(1, 'A_very_long_sample_name_from_a_sequencing_provider_2026-12'), ...pair(2)]);
  await analyzeAll(page);
  await openSample(page, 'P2');
  assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
  const table = page.getByRole('table', { name: 'Samples and their results' });
  assert.equal(await table.getByRole('row').count(), 3);
  assert.deepEqual(await table.getByRole('row').nth(2).getByRole('cell').count(), 3);
  assert.equal(await table.getByRole('row').nth(2).getAttribute('aria-current'), 'true');
  for (const box of await Promise.all((await table.getByRole('button').all()).map(item => item.boundingBox()))) {
    assert.ok(box.height >= 40 && box.width >= 44 && box.x >= 0 && box.x + box.width <= 390, JSON.stringify(box));
  }
}, { width: 390, height: 844 }));

test('the list and the summary point out reads with continuing double peaks', () => withPage(async page => {
  const part = { first_base: 12, last_base: 58, double_peaks: 0.8, indel_size: 3 };
  await mockApi(page, name => ({ mixed: { P1_27F: { reverse: part }, 'Alone_F': { forward: part } }[name.slice(0, -4)] ?? {} }));
  await startBatch(page, [...pair(1), ...pair(2), upload('Alone_F.ab1', bases(3))]);
  await analyzeAll(page);
  assert.match(await row(page, 'P1').locator('.batch-result').textContent(), /^Assembled.*Double peaks continue from base 12 of the reverse read$/);
  assert.match(await row(page, 'Alone_F').locator('.batch-result').textContent(), /^Single read.*Double peaks continue from base 12$/);
  assert.doesNotMatch(await row(page, 'P2').locator('.batch-result').textContent(), /Double peaks/);
  assert.deepEqual(await page.locator('#batchTable .batch-state').evaluateAll(list => list.map(state => state.dataset.tone)), ['review', 'review', 'done']);
  const { summary } = await downloadZip(page);
  assert.deepEqual(summary.map(sample => [sample.sample, sample.mixed_signal_bases]), [
    ['Alone_F', '12 to 58 (3-base indel)'], ['P1', 'reverse 12 to 58 (3-base indel)'], ['P2', ''],
  ]);
}));

test('an empty list explains file names and offers a demo with a matching reference', () => withPage(async page => {
  await page.getByLabel('Forward primer (optional)').fill('CCCCCCCCCC');
  await page.getByRole('switch', { name: 'Multiple samples' }).check();
  const help = page.locator('#batchFormat'), demo = button(page, 'Try demo data');
  const names = await help.locator('tbody tr').evaluateAll(items => items.map(row => [...row.cells].map(cell => cell.textContent)));
  assert.deepEqual([await help.evaluate(details => details.open), await demo.isVisible()], [true, true]);
  await demo.click();
  await page.waitForFunction(() => document.querySelector('#status').textContent.includes('Demo dataset loaded'));
  // The demo files are named like the examples, and the list treats them as described.
  const list = await page.locator('#batchTable tbody tr').evaluateAll(items => items.map(row =>
    [...[...row.querySelectorAll('.batch-file span:last-child')].map(file => file.textContent), row.querySelector('input').value]));
  assert.deepEqual(list, names.map(([forward, reverse, sample]) => [forward, ...(reverse === 'none' ? [] : [reverse]), sample.split(' ')[0]]));
  assert.deepEqual([await help.evaluate(details => details.open), await demo.isVisible()], [false, false]);
  assert.equal(await page.getByLabel('Forward primer (optional)').inputValue(), '', 'primers would apply to every sample');
  assert.equal(await page.locator('#batchAnalyzeBtn').textContent(), 'Analyze 3 samples');
  assert.match(await page.locator('#referenceText').inputValue(), /^>pINS-1 expected insert\n[ACGT]{70}\n/);

  await button(page, 'Remove all').click();
  assert.deepEqual([await help.evaluate(details => details.open), await demo.isVisible()], [true, true]);
  await page.getByRole('switch', { name: 'Multiple samples' }).uncheck();
  assert.equal(await demo.isVisible(), true);
}));

test('local Flask: the demo batch assembles and shows both changed clones', { skip: !process.env.SANGER_INTEGRATION }, () => withPage(async page => {
  await page.getByRole('switch', { name: 'Multiple samples' }).check();
  await button(page, 'Try demo data').click();
  await button(page, 'Analyze 3 samples').click();
  await batchStatus(page, /3 of 3 samples analyzed/);
  await button(page, 'Align to a reference').click();
  await button(page, 'Align').click();
  await page.waitForFunction(() => [...document.querySelectorAll('.batch-result')].every(cell => cell.textContent.includes('Reference: ')));
  const results = await page.locator('.batch-result').evaluateAll(cells => cells.map(cell => [cell.firstChild.textContent, cell.lastChild.textContent]));
  assert.deepEqual(results.map(([state, line]) => [state, plainSpaces(line)]), [
    ['Assembled', 'Reference: 100% identity, no variants'], ['Assembled', 'Reference: 99.9% identity, 1 variant'], ['Single read', 'Reference: 99.6% identity, 1 variant']]);
  const changes = [];
  for (const sample of ['clone02', 'clone03_F']) {
    await openSample(page, sample);
    if (sample === 'clone02') await page.getByRole('tab', { name: 'Full merge', exact: true }).click();
    changes.push(await page.locator('#referenceDifferences tbody tr').evaluateAll(items => items.map(row => [...row.cells].slice(0, -1).map(cell => cell.textContent.replaceAll('\u00a0', ' ')))));
  }
  assert.deepEqual(changes, [[['SNV', 'C → T', '521', 'Both agree']], [['Deletion', 'GGT (3 bp)', '561–563']]]);
}));

test('one reference checks all samples, including those analyzed later', () => withPage(async page => {
  await mockApi(page, name => ({ rejected: name === 'P4_27F.ab1', untrimmed: true }));
  const other = 'TTGCGCAATCGGATCCTAGGCATTAGCGGCTATCCAAGTGGCATTCGAGCATCGGTAACT';
  await page.getByLabel('Forward primer (optional)').fill('CCCCCCCCCC');
  await startBatch(page, [...pair(1), ...pair(2), ...pair(4), upload('Half.ab1', bases(2) + other), upload('Other.ab1', other)]);
  const referenceButton = page.locator('#batchReferenceBtn');
  assert.equal(await referenceButton.isDisabled(), true, 'nothing to align yet');
  await analyzeAll(page);
  await button(page, 'Align to a reference').click();
  await page.waitForFunction(() => document.activeElement.id === 'referenceText');
  assert.match(await page.locator('#batchSampleTitle').textContent(), /^Half /, 'opens a sample so the reference can be added');

  // A primer trim that changed nothing cannot be aligned, so the button moves to another tab.
  await openSample(page, 'P1');
  await page.getByRole('tab', { name: 'Primer trimmed', exact: true }).click();
  assert.equal(await page.locator('#referenceSection').isVisible(), false);
  await button(page, 'Align to a reference').click();
  await page.waitForFunction(() => document.activeElement.id === 'referenceText');
  assert.equal(await page.getByRole('tab', { name: 'Full merge', exact: true }).getAttribute('aria-selected'), 'true');

  const reference = bases(2).replace('CATGC', 'CACGC') + [...other + other].reverse().join(''); // The flank matches no sample.
  await page.getByLabel('Reference sequence').fill(`>Expected insert\n${reference}`);
  await button(page, 'Align').click();
  const line = async name => plainSpaces(await row(page, name).locator('.batch-result > div').last().textContent());
  await page.waitForFunction(() => document.querySelectorAll('#batchTable tbody tr').length === [...document.querySelectorAll('.batch-result')].filter(cell => cell.textContent.includes('Reference: ')).length);
  assert.equal(await line('P2'), 'Reference: 98.4% identity, 1 variant');
  assert.equal(await line('P1'), 'Reference: 96.7% identity, 2 variants');
  assert.equal(await line('Other'), 'Reference: no match');
  assert.equal(await line('P4'), 'Reference: skipped');
  assert.equal(await line('Half'), 'Reference: 98.4% identity, 1 variant, 59 bases not aligned', 'one base of the flank matches by chance');
  assert.match(await page.locator('#batchStatus').textContent(), /Full merge aligned to Expected insert\./);

  await addFiles(page, pair(3));
  await page.locator('#batchAnalyzeBtn').click();
  await batchStatus(page, /1 of 1 sample analyzed/);
  assert.match(await line('P3'), /^Reference: [\d.]+% identity, (no|\d) variants?$/);
  const { files, summary } = await downloadZip(page);
  assert.deepEqual(summary.map(({ sample, reference_variants }) => [sample, reference_variants]).sort(),
    [['Half', '1'], ['Other', 'no match'], ['P1', '2'], ['P2', '1'], ['P3', summary.find(({ sample }) => sample === 'P3').reference_variants], ['P4', 'skipped']]);
  assert.equal(summary.find(({ sample }) => sample === 'Half').reference_unaligned_bases, '59');
  assert.match(files['reference-variants.tsv'], /^P2 full-merge\tSNV\t25\t25\tC\tT\tBoth agree\tT\t50\tT\t50\t25\t25\t\+\tExpected insert$/m);

  await openSample(page, 'P2');
  assert.equal(await page.locator('#referenceName').textContent(), 'Expected insert');
  const view = await page.locator('#referenceDifferences button').first().elementHandle();
  for (const cutoff of ['0.2', '0.1']) await page.locator('#mottCutoff').fill(cutoff);
  assert.deepEqual([await view.isEnabled(), await view.evaluate(node => node.isConnected)], [true, true], 'the list is kept, so focus can return to it');
  await button(page, 'Change reference').click();
  assert.equal(await page.locator('#batchTable').getByText('Reference: ').count(), 0);
  assert.equal(await button(page, 'Align to a reference').isEnabled(), true);
}));
