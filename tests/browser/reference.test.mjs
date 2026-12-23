import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFile } from 'node:fs/promises';
import { api, download, origin, withPage } from './harness.mjs';
import { reverseComplement } from '../../src/scripts/reference.js';
import { extractCleanFasta } from '../../src/scripts/sequtils.js';
import { parseABIF } from '../../src/scripts/traceviewer.js';

// A stored API response for the bundled demo reads.
const response = JSON.parse(await readFile(new URL('../fixtures/demo-analysis.json', import.meta.url)));
const strict = extractCleanFasta(response.outputs.consensus_strict).seq;
const other = base => ({ A: 'C', C: 'A', G: 'T', T: 'G' })[base];
const dna = length => Array.from({ length }, (_, i) => 'ACGT'[(i * i * 7 + i * 3 + (i >> 2)) % 4]).join('');
// Base 101 of the High confidence FASTA differs, bases 202-204 are extra, and five bases after 280 are missing.
const edited = `${strict.slice(0, 100)}${other(strict[100])}${strict.slice(101, 200)}${strict.slice(203, 280)}GATTC${strict.slice(280)}`;
const reference = `${dna(200)}${edited}${dna(150)}`;

async function analyze(page, body = response) {
  await page.route(api, route => route.fulfill({ json: body, headers: { 'access-control-allow-origin': '*' } }));
  await page.getByRole('button', { name: 'Try demo data' }).click();
  await page.waitForFunction(() => document.querySelector('#status').textContent.includes('Demo dataset loaded'));
  await rerun(page);
}
async function rerun(page) {
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await page.waitForFunction(() => document.querySelector('#status').textContent.includes('Analysis complete.'));
}
async function compare(page, text) {
  await page.getByLabel('Reference sequence').fill(text);
  await page.getByRole('button', { name: 'Compare', exact: true }).click();
}
const rows = page => page.locator('#referenceDifferences tbody tr').evaluateAll(items =>
  items.map(row => [...row.querySelectorAll('strong, th span, td:not(:nth-last-child(-n + 2))')].map(cell => cell.textContent)));
const reads = page => page.locator('#referenceDifferences tbody td:nth-last-child(2)').evaluateAll(cells =>
  cells.map(cell => [...cell.children].map(line => line.textContent)));
const openTab = (page, name) => page.getByRole('tab', { name, exact: true }).click();
const text = async (page, button) => {
  const { name, path } = await download(page, button);
  return { name, content: await readFile(path, 'utf8') };
};

test('a pasted reference lists each difference, opens its trace, and exports the comparison', () => withPage(async page => {
  await analyze(page);
  const requests = [];
  page.on('request', request => requests.push(`${request.method()} ${request.url()}`));
  await compare(page, `>=SUM(1) <img src=x onerror=alert(1)>\n${reference}`);
  assert.equal(await page.locator('#referenceName').textContent(), '=SUM(1) <img src=x onerror=alert(1)>');
  assert.equal(await page.locator('#referenceSection img').count(), 0);
  assert.deepEqual(await rows(page), [
    [`${other(strict[100])} → ${strict[100]}`, 'Substitution', '301', '101'],
    ['GGG inserted', 'Insertion', 'after 401', '202–204'],
    ['GATTC deleted', 'Deletion', '478–482', 'after 280'],
  ]);
  assert.match(await page.locator('#referenceSummary').textContent(), /99\.7%359 \/ 360 compared bases.*31 substitution, 1 insertion, 1 deletion/);
  assert.match(await page.locator('#referenceSpan').textContent(), /FASTA bases 1–363 align with reference bases 201–565 of 715 on the same strand/);

  const view = page.locator('#referenceDifferences button').first();
  await view.click();
  const label = await page.locator('#traceReviewLabel').textContent();
  const [, ...bases] = label.match(new RegExp(`High confidence: consensus base 101 \\(${strict[100]}\\)\nForward .ab1: base (\\d+) .*\nReverse .ab1: base (\\d+) `));
  // The scores in the table belong to the same .ab1 bases that the traces show.
  const scores = await Promise.all(['fwd_control', 'rev_control'].map(async (name, i) =>
    parseABIF(Uint8Array.from(await readFile(new URL(`../../public/demo/${name}.ab1`, import.meta.url))).buffer).qual[bases[i] - 1]));
  const evidence = await reads(page);
  assert.deepEqual(evidence[0], [`Forward: ${strict[100]}, Q${scores[0]}`, `Reverse: ${strict[100]}, Q${scores[1]}`]);
  assert.match(evidence[1].join(), /^Forward: GGG, Q\d+,Reverse: GGG, Q\d+$/);
  assert.match(evidence[2].join(), /^Forward: no base, Q\d+,Reverse: no base, Q\d+$/);
  await page.getByRole('button', { name: 'Back to result ↓' }).click();
  assert.equal(await view.evaluate(button => button === document.activeElement), true);

  const hash = createHash('sha256').update(reference).digest('hex');
  const table = await text(page, page.getByRole('button', { name: 'Download differences (.tsv)' }));
  assert.equal(table.name, 'SangerAnalyst-fwd_control-high-confidence-consensus-vs-_SUM_1_img_src_x_onerror_alert_1_.tsv');
  const [header, first, ...rest] = table.content.trimEnd().split('\n').map(line => line.split('\t'));
  assert.deepEqual(Object.fromEntries(header.map((name, i) => [name, first[i]])), {
    sequence: 'SangerAnalyst-fwd_control-high-confidence-consensus', reference: "'=SUM(1) <img src=x onerror=alert(1)>", reference_sha256: hash,
    strand: 'same', type: 'substitution', reference_start: '301', reference_end: '301', reference_bases: other(strict[100]), sequence_bases: strict[100],
    sequence_start: '101', sequence_end: '101',
    forward_or_single_read_coverage: 'full', forward_or_single_read_bases: strict[100], forward_or_single_read_lowest_phred: String(scores[0]),
    reverse_read_coverage: 'full', reverse_read_bases: strict[100], reverse_read_lowest_phred: String(scores[1]),
  });
  assert.deepEqual(rest.map(row => row[4]), ['insertion', 'deletion']);
  const report = await text(page, page.getByRole('button', { name: 'Download comparison (.txt)' }));
  assert.match(report.name, /\.txt$/);
  for (const part of [hash, 'Differences: 1 substitution, 1 insertion, 1 deletion', 'Deletion: GATTC deleted, reference 478–482, FASTA after 280', 'reference     201 ']) {
    assert.ok(report.content.includes(part), part);
  }
  const ownAssets = `GET ${origin}/sangeranalyst/assets/`;
  assert.deepEqual(requests.filter(request => !request.startsWith(ownAssets) && !request.startsWith('GET blob:')), [], 'The reference must not leave the browser.');
}));

test('the comparison follows tabs, both read FASTAs, manual edits, and new analyses', () => withPage(async page => {
  const body = structuredClone(response);
  const read = extractCleanFasta(body.outputs.read_reverse_iupac).seq;
  const at = read.indexOf(reverseComplement(strict.slice(30, 60))) + 10; // A base inside the compared part of this read.
  assert.ok(at > 10);
  const code = { A: 'R', C: 'Y', G: 'R', T: 'Y' }[read[at]];
  body.outputs.read_reverse_iupac = `>Reverse_Read_IUPAC\n${read.slice(0, at)}${code}${read.slice(at + 1)}\n`;
  await analyze(page, body);
  await compare(page, reference);
  await openTab(page, 'Full merge');
  assert.deepEqual((await rows(page)).map(row => row[3]), ['129', '230–232', 'after 308']);
  assert.match(await page.locator('#referenceNotes').textContent(), /Not matched to the reference: FASTA 1–28 and 39\d–429\./);

  await openTab(page, 'Reverse read');
  assert.match(await page.locator('#referenceSpan').textContent(), /on the opposite strand\. Changes are written in the direction of the reference\./);
  assert.equal((await rows(page)).some(row => row[1] === 'Mixed base'), false);
  assert.match((await reads(page))[0].join(), /^no base, Q\d+$/);
  await page.getByLabel('Compared FASTA').selectOption('With ambiguity codes');
  const mixed = (await rows(page)).find(row => row[1] === 'Mixed base');
  assert.match(mixed[0], /^[ACGT] → [RY] \([AC] or [GT]\)$/);
  assert.equal(mixed[3], String(at + 1));
  assert.match(await page.locator('#referenceSummary').textContent(), /also 1 mixed base/);
  await page.locator('#referenceDifferences tr', { hasText: 'Mixed base' }).getByRole('button').click();
  assert.match(await page.locator('#traceReviewLabel').textContent(), new RegExp(`Reverse read: FASTA base ${at + 1} \\(${code}\\)\nOriginal .ab1 base \\d+ \\(${read[at]}, Q\\d+\\)\n`));

  await openTab(page, 'High confidence');
  assert.equal(await page.locator('#referenceChoice').isVisible(), false);
  await page.locator('#consensusEditor summary').click();
  await page.locator('#editBasePosition').fill('150');
  await page.locator('#editBaseValue').selectOption(other(strict[149]));
  await page.locator('#applyBaseEdit').click();
  assert.deepEqual((await rows(page))[1], [`${strict[149]} → ${other(strict[149])}`, 'Substitution', '350', '150']);
  assert.equal(await page.locator('#referenceDifferences tbody tr').nth(1).locator('mark').count(), 2, 'both reads differ from the edited base');
  const saved = await text(page, page.getByRole('button', { name: 'Download differences (.tsv)' }));
  assert.match(saved.name, /high-confidence-consensus-edited-vs-Pasted_reference\.tsv$/);

  await rerun(page);
  assert.equal(await page.locator('#referenceName').textContent(), 'Pasted reference');
  assert.equal((await rows(page)).length, 3, 'The new result is compared with the same reference, without the old edit.');
}));

test('changed inputs lock traces and exports, and a rejected overlap stays flagged', () => withPage(async page => {
  const body = structuredClone(response);
  body.summary.overlap_passed = false;
  await analyze(page, body);
  await openTab(page, 'Full merge');
  await compare(page, reference);
  const buttons = page.locator('#referenceResult button');
  assert.equal(await buttons.count(), 5);
  assert.equal(await page.locator('#referenceNotes .server-warn').textContent(), 'Overlap validation failed. This sequence is a candidate assembly.');
  const report = await text(page, page.getByRole('button', { name: 'Download comparison (.txt)' }));
  assert.match(report.content, /WARNING: Overlap validation failed\./);
  await openTab(page, 'Forward read');
  assert.equal(await page.locator('#referenceNotes .server-warn').count(), 0);
  await page.locator('#secPeak').fill('50');
  for (const name of ['Forward read', 'Full merge']) {
    await openTab(page, name);
    assert.equal(await buttons.evaluateAll(items => items.length > 0 && items.every(button => button.disabled)), true, name);
  }
}));

test('a circular GenBank map is read across its origin, and unusable references are explained', () => withPage(async page => {
  await analyze(page);
  await compare(page, '>first\nACGT\n>second\nACGT');
  const input = page.getByLabel('Reference sequence');
  assert.equal(await page.locator('#referenceError').textContent(), 'Use exactly one FASTA record.');
  assert.equal(await input.getAttribute('aria-invalid'), 'true');
  assert.equal(await input.evaluate(element => element === document.activeElement), true);
  await input.fill('');
  assert.equal(await page.locator('#referenceError').isVisible(), false);

  await page.locator('#referenceForm').evaluate((form, text) => {
    const dataTransfer = new DataTransfer();
    dataTransfer.items.add(new File([text], 'dropped.txt'));
    form.dispatchEvent(new DragEvent('drop', { dataTransfer, bubbles: true, cancelable: true }));
  }, reference);
  await page.locator('#referenceLoaded').waitFor({ state: 'visible' });
  assert.equal(await page.locator('#referenceName').textContent(), 'dropped');
  assert.equal((await rows(page)).length, 3);
  await page.getByRole('button', { name: 'Use another reference' }).click();

  const file = page.getByLabel('or choose a file');
  await file.setInputFiles({ name: 'map.dna', mimeType: 'application/octet-stream', buffer: Buffer.from([9, 0, 0, 0, 14, 83, 110, 97, 112, 71]) });
  await page.locator('#referenceError').waitFor({ state: 'visible' });
  assert.match(await page.locator('#referenceError').textContent(), /not plain text\. Save the reference as FASTA or GenBank/);

  // The plasmid is stored on the other strand and starts in the middle of the sequence.
  const insert = reverseComplement(strict), plasmid = (insert.slice(200) + dna(900) + insert.slice(0, 200)).toLowerCase();
  const lines = plasmid.match(/.{1,60}/g).map((line, i) => `${String(i * 60 + 1).padStart(9)} ${line.match(/.{1,10}/g).join(' ')}`);
  await file.setInputFiles({ name: 'pToy.gb', mimeType: 'text/plain', buffer: Buffer.from(
    `LOCUS       Exported     ${plasmid.length} bp ds-DNA     circular SYN 01-JAN-2026\nORIGIN\n${lines.join('\n')}\n//\n`) });
  await page.locator('#referenceLoaded').waitFor({ state: 'visible' });
  assert.equal(await page.locator('#referenceLoaded p').textContent(), `pToy${plasmid.length.toLocaleString('en-US')} bases, circular`);
  assert.match(await page.locator('#referenceSummary').textContent(), /100\.0%363 \/ 363 compared bases.*0None in the compared bases/);
  assert.match(await page.locator('#referenceSpan').textContent(), /reference bases 1,064–1,263 and 1–163 of 1,263 on the opposite strand/);
  assert.equal(await page.getByRole('button', { name: 'Download differences (.tsv)' }).isVisible(), false);

  await page.getByRole('button', { name: 'Use another reference' }).click();
  await compare(page, dna(600));
  assert.equal(await page.locator('#referenceSummary').textContent(), 'This sequence does not match the reference. Check that you chose the right one.');
  assert.equal(await page.locator('#referenceResult').isVisible(), false);
}));

test('the comparison fits a phone and works by keyboard', () => withPage(async page => {
  await analyze(page);
  const scattered = [...strict].map((base, i) => i % 9 === 4 ? other(base) : base).join('');
  await page.getByLabel('Reference sequence').fill(scattered);
  await page.keyboard.press('Tab');
  await page.keyboard.press('Enter');
  assert.equal((await rows(page)).length, 40);
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth), true);
  const table = page.getByRole('region', { name: 'Differences from the reference' });
  assert.equal(await table.evaluate(element => element.scrollWidth <= element.clientWidth && element.scrollHeight > element.clientHeight), true);
  await table.focus();
  await page.keyboard.press('Tab');
  assert.match(await page.evaluate(() => document.activeElement.getAttribute('aria-label')), /^View [ACGT] → [ACGT], reference 5, in the chromatograms$/);
  await page.keyboard.press('Enter');
  assert.match(await page.locator('#traceReviewLabel').textContent(), /consensus base 5 /);
}, { width: 390, height: 844 }));
