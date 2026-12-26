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
async function openSection(page, id) {
  const section = page.locator(id);
  if (!await section.evaluate(details => details.open)) await section.locator('> summary').click();
}
async function align(page, text) {
  await openSection(page, '#referenceDetails');
  await page.getByLabel('Reference sequence').fill(text);
  await page.getByRole('button', { name: 'Align', exact: true }).click();
}
// Every cell but the button: the kind, the bases, the place in the reference, and what the reads say.
const rows = page => page.locator('#referenceDifferences tbody tr').evaluateAll(items =>
  items.map(row => [...row.cells].slice(0, -1).map(cell => cell.textContent.replaceAll('\u00a0', ' '))));
const fastaBases = page => page.locator('#referenceDifferences button').evaluateAll(buttons => buttons.map(button => Number(button.dataset.sequencePosition)));
const outcome = async page => [await page.locator('#referenceVerdict').textContent(), await page.locator('#referenceDetail').textContent()];
const openTab = (page, name) => page.getByRole('tab', { name, exact: true }).click();
const exportAs = (page, name) => text(page, page.getByRole('button', { name }));
const text = async (page, button) => {
  const { name, path } = await download(page, button);
  return { name, content: await readFile(path, 'utf8') };
};

test('a pasted reference lists each variant, opens its trace, and exports the alignment', () => withPage(async page => {
  await analyze(page);
  assert.equal(await page.getByLabel('Reference sequence').isVisible(), false, 'closed until someone needs it');
  const requests = [];
  page.on('request', request => requests.push(`${request.method()} ${request.url()}`));
  await align(page, `>=SUM(1) <img src=x onerror=alert(1)>\n${reference}`);
  assert.equal(await page.locator('#referenceName').textContent(), '=SUM(1) <img src=x onerror=alert(1)>');
  assert.equal(await page.locator('#referenceSection img').count(), 0);
  assert.deepEqual(await outcome(page), ['97.6% identity, 3 variants', '360 bases aligned']);
  assert.deepEqual(await rows(page), [
    ['SNV', `${other(strict[100])} → ${strict[100]}`, '301', 'Both agree'],
    ['Insertion', 'GGG (3 bp)', 'after 401', 'Both agree'],
    ['Deletion', 'GATTC (5 bp)', '478–482', 'Both agree'],
  ]);
  assert.deepEqual(await fastaBases(page), [101, 202, 280]);
  assert.equal(await page.locator('#referenceNotes').textContent(), '');
  // The alignment is there at once, and no button touches the legend below it.
  assert.match(await page.getByLabel('Alignment to the reference').textContent(), /^reference {5}201 [ACGT]{60} 260\n/);
  const legend = await page.getByLabel('Reference alignment legend').boundingBox();
  for (const name of ['Download variants (.tsv)', 'Download alignment (.txt)']) {
    const { y, height } = await page.getByRole('button', { name }).boundingBox();
    assert.ok(y + height < legend.y - 40, name);
  }

  const view = page.locator('#referenceDifferences button').first();
  await view.click();
  const label = await page.locator('#traceReviewLabel').textContent();
  const [, ...bases] = label.match(new RegExp(`High confidence: consensus base 101 \\(${strict[100]}\\)\nForward .ab1: base (\\d+) .*\nReverse .ab1: base (\\d+) `));
  // The scores in the exported table belong to the same .ab1 bases that the traces show.
  const scores = await Promise.all(['fwd_control', 'rev_control'].map(async (name, i) =>
    parseABIF(Uint8Array.from(await readFile(new URL(`../../public/demo/${name}.ab1`, import.meta.url))).buffer).qual[bases[i] - 1]));
  await page.getByRole('button', { name: 'Back to result ↓' }).click();
  assert.equal(await view.evaluate(button => button === document.activeElement), true);

  const hash = createHash('sha256').update(reference).digest('hex'), wanted = other(strict[100]), called = strict[100];
  const table = await exportAs(page, 'Download variants (.tsv)');
  assert.equal(table.name, 'SangerAnalyst-fwd_control-high-confidence-consensus-vs-_SUM_1_img_src_x_onerror_alert_1_.tsv');
  const [header, first, ...rest] = table.content.trimEnd().split('\n').map(line => line.split('\t'));
  assert.deepEqual(Object.fromEntries(header.map((name, i) => [name, first[i]])), {
    sample: 'SangerAnalyst-fwd_control-high-confidence-consensus', type: 'SNV', start: '301', end: '301', ref: wanted, alt: called,
    reads: 'Both agree', fwd_base: called, fwd_phred: String(scores[0]), rev_base: called, rev_phred: String(scores[1]),
    fasta_start: '101', fasta_end: '101', strand: '+', reference: "'=SUM(1) <img src=x onerror=alert(1)>",
  });
  assert.deepEqual(rest.map(row => row.slice(1, 6)), [['Insertion', '401', '402', '-', 'GGG'], ['Deletion', '478', '482', 'GATTC', '-']]);
  const report = await exportAs(page, 'Download alignment (.txt)');
  assert.match(report.name, /\.txt$/);
  for (const part of [hash, 'FASTA bases 1–363 align with reference bases 201–565 of 715 on the same strand', 'Identity: 97.6% (359 of 368 positions, gaps included)',
    'Variants: 1 SNV, 1 insertion, 1 deletion', 'Deletion: GATTC (5 bp), reference 478–482, FASTA after 280; forward read: no base, Q', 'reference     201 ']) {
    assert.ok(report.content.includes(part), part);
  }
  const ownAssets = `GET ${origin}/sangeranalyst/assets/`;
  assert.deepEqual(requests.filter(request => !request.startsWith(ownAssets) && !request.startsWith('GET blob:')), [], 'The reference must not leave the browser.');
}));

test('the alignment follows tabs, both read FASTAs, manual edits, and new analyses', () => withPage(async page => {
  const body = structuredClone(response);
  const read = extractCleanFasta(body.outputs.read_reverse_iupac).seq;
  const at = read.indexOf(reverseComplement(strict.slice(30, 60))) + 10; // A base inside the aligned part of this read.
  assert.ok(at > 10);
  const code = { A: 'R', C: 'Y', G: 'R', T: 'Y' }[read[at]];
  body.outputs.read_reverse_iupac = `>Reverse_Read_IUPAC\n${read.slice(0, at)}${code}${read.slice(at + 1)}\n`;
  await analyze(page, body);
  await align(page, reference);
  await openTab(page, 'Full merge');
  assert.deepEqual(await fastaBases(page), [129, 230, 308]);
  assert.match(await page.locator('#referenceNotes').textContent(), /Not aligned to the reference: FASTA 1–28 and 39\d–429\./);

  await openTab(page, 'Reverse read');
  assert.match(await page.locator('#referenceNotes').textContent(), /runs in the opposite direction\. Changes are written in the direction of the reference\./);
  assert.deepEqual((await rows(page))[0].length, 3, 'one read has nothing to agree with');
  const isMixed = ([kind]) => kind === 'Mixed base';
  assert.equal((await rows(page)).some(isMixed), false);
  await page.getByLabel('FASTA to align').selectOption('With ambiguity codes');
  const mixed = (await rows(page)).findIndex(isMixed);
  assert.match((await rows(page))[mixed][1], /^[ACGT] → [RY] \([AC] or [GT]\)$/);
  assert.equal((await fastaBases(page))[mixed], at + 1);
  assert.match((await outcome(page))[0], /^\d\d\.\d% identity, \d+ variants, 1 mixed base$/);
  await page.locator('#referenceDifferences button').nth(mixed).click();
  assert.match(await page.locator('#traceReviewLabel').textContent(), new RegExp(`Reverse read: FASTA base ${at + 1} \\(${code}\\)\nOriginal .ab1 base \\d+ \\(${read[at]}, Q\\d+\\)\n`));

  await openTab(page, 'High confidence');
  assert.equal(await page.locator('#referenceChoice').isVisible(), false);
  await page.locator('#consensusEditor summary').click();
  await page.locator('#editBasePosition').fill('150');
  await page.locator('#editBaseValue').selectOption(other(strict[149]));
  await page.locator('#applyBaseEdit').click();
  assert.deepEqual((await rows(page))[1], ['SNV', `${strict[149]} → ${other(strict[149])}`, '350', 'Not in the reads']);
  assert.equal(await page.locator('#referenceDifferences mark').count(), 1);
  const saved = await exportAs(page, 'Download variants (.tsv)');
  assert.match(saved.name, /high-confidence-consensus-edited-vs-Pasted_reference\.tsv$/);

  // A deleted base shifts the edited FASTA. The traces still open the same bases.
  await page.locator('#deleteBase').click();
  assert.deepEqual((await rows(page))[1], ['Deletion', `${strict[149]} (1 bp)`, '350', 'Not in the reads']);
  assert.deepEqual(await fastaBases(page), [101, 149, 201, 279]);
  await page.locator('#referenceDifferences button').nth(2).click();
  assert.match(await page.locator('#traceReviewLabel').textContent(), new RegExp(`^High confidence: consensus base 202 \\(${strict[201]}\\)\n`));
  await page.getByRole('button', { name: 'Back to result ↓' }).click();

  await rerun(page);
  assert.equal(await page.locator('#referenceName').textContent(), 'Pasted reference');
  assert.equal((await rows(page)).length, 3, 'The new result is aligned to the same reference, without the old edit.');
}));

test('changed inputs lock traces and exports, and a rejected overlap stays flagged', () => withPage(async page => {
  const body = structuredClone(response);
  body.summary.overlap_passed = false;
  await analyze(page, body);
  await openTab(page, 'Full merge');
  await align(page, reference);
  const buttons = page.locator('#referenceResult button');
  assert.equal(await buttons.count(), 5);
  assert.equal(await page.locator('#referenceNotes .server-warn').textContent(), 'Overlap validation failed. This sequence is a candidate assembly.');
  const report = await exportAs(page, 'Download alignment (.txt)');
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
  await openSection(page, '#referenceDetails');
  await align(page, '>first\nACGT\n>second\nACGT');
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
  await page.getByRole('button', { name: 'Change reference' }).click();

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
  assert.equal(await page.locator('#referenceLoaded p').textContent(), '100% identity, no variantspToy: 363 bases aligned');
  assert.equal(await page.locator('#referenceNotes').textContent(), '', 'the strand does not matter without a variant');
  assert.equal(await page.locator('#referenceVerdict.is-match').count(), 1);
  assert.match((await exportAs(page, 'Download alignment (.txt)')).content, /reference bases 1,064–1,263 and 1–163 of 1,263 on the opposite strand/);
  assert.equal(await page.getByRole('button', { name: 'Download variants (.tsv)' }).isVisible(), false);
  assert.equal(await page.getByLabel('Alignment to the reference').isVisible(), true, 'also without a variant');

  // Without a variant, bases that do not align still take the check mark away.
  await page.getByRole('button', { name: 'Change reference' }).click();
  await align(page, strict.slice(0, 200) + [...strict.slice(200)].map(other).join(''));
  assert.deepEqual(await outcome(page), ['100% identity, no variants', '200 bases aligned']);
  assert.equal(await page.locator('#referenceNotes').textContent(), 'Not aligned to the reference: FASTA 201–363.');
  assert.equal(await page.locator('#referenceVerdict.is-match').count(), 0);

  // An N is no variant, but the table file lists it.
  await openTab(page, 'Full merge');
  await page.getByRole('button', { name: 'Change reference' }).click();
  await align(page, extractCleanFasta(response.outputs.consensus_full).seq.replaceAll('N', 'A'));
  assert.deepEqual(await outcome(page), ['100% identity, no variants', '426 bases aligned, 3 N skipped']);
  assert.equal(await page.locator('#referenceDifferences').textContent(), 'None. The file lists the uncalled bases (N).');
  assert.match((await exportAs(page, 'Download variants (.tsv)')).content, /\tUncalled\t12\t14\tAAA\tNNN\t/);

  await page.getByRole('button', { name: 'Change reference' }).click();
  await align(page, dna(600));
  assert.deepEqual(await outcome(page), ['No match', 'check that this is the right reference']);
  assert.equal(await page.locator('#referenceVerdict.is-match').count(), 0);
  assert.equal(await page.locator('#referenceResult').isVisible(), false);
}));

test('the reference alignment fits a phone and works by keyboard', () => withPage(async page => {
  await analyze(page);
  const changed = [...strict].map((base, i) => i % 9 === 4 ? other(base) : base).join('');
  const scattered = changed.slice(0, 180) + dna(45) + changed.slice(180); // The bases of a long deletion have to wrap.
  await page.locator('#referenceDetails > summary').focus();
  await page.keyboard.press('Enter');
  await page.getByLabel('Reference sequence').fill(scattered);
  await page.keyboard.press('Tab');
  await page.keyboard.press('Enter');
  const listed = await rows(page);
  assert.equal(listed.length, 41);
  assert.equal(listed.filter(([kind, bases]) => kind === 'Deletion' && /^[ACGT]{10}… \(45 bp\)$/.test(bases)).length, 1);
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth), true);
  const table = page.getByRole('region', { name: 'Variants' });
  assert.equal(await table.evaluate(element => element.scrollWidth <= element.clientWidth && element.scrollHeight > element.clientHeight), true);
  await table.focus();
  await page.keyboard.press('Tab');
  assert.match(await page.evaluate(() => document.activeElement.getAttribute('aria-label')), /^View SNV [ACGT] → [ACGT], reference 5, in the chromatograms$/);
  await page.keyboard.press('Enter');
  assert.match(await page.locator('#traceReviewLabel').textContent(), /consensus base 5 /);
}, { width: 390, height: 844 }));
