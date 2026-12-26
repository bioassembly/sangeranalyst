import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { extractCleanFasta, wrapFastaSeq } from '../../src/scripts/sequtils.js';
import { computeMottTrimWindow, parseABIF } from '../../src/scripts/traceviewer.js';
import { api, download as saveFile, origin, withPage as withBrowserPage } from './harness.mjs';

const ncbiBlast = 'https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi';
const sequence = 'ACGTACGTRYSWACGTACGT';
const alignment = 'forward          1 ACGTACGTACGTACGTACGT    20\n                  ||||||||....||||||||\nreverse_rc       1 ACGTACGTGTCAACGTACGT    20';
const report = `>demo_consensus\n${sequence}\n\n# Identity: 16/20 (80.0%)\n# Gaps: 0/20 (0.0%)\n${alignment}\n\n# Conflict report\n`;
const fullReport = report.replace('demo_consensus', 'demo_full');
const fixture = {
  outputs: { consensus_strict: report, consensus_full: fullReport },
  warnings: ['Review mixed bases before use.'],
  analysis: { schema_version: 1, tool: { revision: 'fixture-revision' } },
  summary: { secondary_peak_candidates: {schema_version:1,minimum_threshold:1,forward:[],reverse:[
    {position:5,primary_base:'A',secondary_base:'G',percentage:46.43},
    {position:6,primary_base:'A',secondary_base:'G',percentage:59.05},
    {position:8,primary_base:'A',secondary_base:'C',percentage:50.68},
  ]}},
};

// These tests open the page themselves, often after changing its environment.
const withPage = (run, viewport) => withBrowserPage(run, viewport, { open: false });
async function status(page, text) { await page.waitForFunction(text => document.querySelector('#status')?.textContent.includes(text), text); }
async function demo(page) {
  await page.goto(`${origin}/sangeranalyst/`);
  await page.getByRole('button', { name: 'Try demo data' }).click();
  await status(page, 'Demo dataset loaded');
}
async function assemble(page, body = fixture) {
  await page.route(api, route => route.fulfill({ json: body, headers: { 'access-control-allow-origin': '*' } }));
  await demo(page);
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'Analysis complete.');
}
async function download(page, locator) {
  const { name, path } = await saveFile(page, locator);
  return { name, text: await readFile(path, 'utf8') };
}

async function openBlastQuery(page, button) {
  const context = page.context();
  await context.route(ncbiBlast, route => route.fulfill({ contentType: 'text/html', body: '<title>BLAST test</title>' }));
  const [request, popup] = await Promise.all([
    context.waitForEvent('request', request => request.url() === ncbiBlast),
    context.waitForEvent('page'),
    button.click(),
  ]);
  await popup.close();
  await context.unroute(ncbiBlast);
  assert.equal(request.method(), 'POST');
  const fields = new URLSearchParams(request.postData());
  assert.equal(fields.get('PAGE_TYPE'), 'BlastSearch');
  assert.equal(fields.has('CMD'), false);
  return fields;
}

test('demo loads both chromatograms without needing the analysis API', () => withPage(async page => {
  let analysisCalls = 0;
  await page.route(api, route => { analysisCalls++; return route.abort(); });
  await demo(page);
  assert.equal(await page.locator('#fileF').evaluate(input => input.files[0]?.name), 'fwd_control.ab1');
  assert.equal(await page.locator('#fileR').evaluate(input => input.files[0]?.name), 'rev_control.ab1');
  assert.equal(await page.locator('#traceSection').count(), 1);
  assert.equal(await page.locator('#traceSection').isVisible(), true);
  await page.waitForFunction(() => ['traceCanvasF', 'traceCanvasR'].every(id => {
    const canvas = document.getElementById(id);
    const pixels = canvas.getContext('2d').getImageData(0, 0, canvas.width, canvas.height).data;
    let colored = 0;
    for (let i = 0; i < pixels.length; i += 4) {
      if (pixels[i + 3] && (
        (pixels[i] > pixels[i + 1] * 1.5 && pixels[i] > pixels[i + 2] * 1.5) ||
        (pixels[i + 1] > pixels[i] * 1.5 && pixels[i + 1] > pixels[i + 2] * 1.2) ||
        (pixels[i + 2] > pixels[i] * 1.5 && pixels[i + 2] > pixels[i + 1] * 1.2)
      )) colored++;
    }
    return colored > 20;
  }));
  assert.equal(analysisCalls, 0);
  assert.equal(await page.locator('#results').isVisible(), false);
  await page.locator('#traceSection').screenshot({ path: '/tmp/sanger-demo-chromatograms.png' });
}));

test('balanced scaling flags tall peaks and fit-all mode reveals their full height', () => withPage(async page => {
  await demo(page);
  await page.locator('#traceAmp').fill('4');
  assert.equal(await page.locator('#traceScaleNote').isVisible(), true);
  assert.match(await page.locator('#traceScaleNote').textContent(), /Fit all peaks/);
  await page.locator('#traceScrollBar').evaluate(el => { el.scrollLeft = el.scrollWidth; });
  assert.equal(await page.locator('#traceScaleNote').isVisible(), true);
  await page.getByLabel('Peak scaling').selectOption('all');
  assert.equal(await page.locator('#traceScaleNote').isVisible(), true);
  await page.getByRole('button', { name: 'Reset view' }).click();
  assert.equal(await page.getByLabel('Peak scaling').inputValue(), 'balanced');
  assert.equal(await page.locator('#traceAmp').inputValue(), '1');
}));

test('a synthetic outlier does not flatten neighboring peaks in balanced mode', () => withPage(async page => {
  await page.goto(`${origin}/sangeranalyst/`);
  const result = await page.evaluate(async () => {
    const { attachTraceViewer } = await import('/sangeranalyst/src/scripts/traceviewer.js');
    const outer = document.createElement('div');
    const inner = document.createElement('div');
    const canvas = document.createElement('canvas');
    canvas.style.width = '600px';
    canvas.style.height = '190px';
    inner.append(canvas); outer.append(inner); document.body.append(outer);
    const select = document.createElement('select');
    select.add(new Option('Balanced', 'balanced'));
    select.add(new Option('Fit all', 'all'));
    const note = document.createElement('p');
    const positions = Array.from({ length: 20 }, (_, i) => i * 20 + 10);
    const signal = new Array(420).fill(0);
    for (const [i, position] of positions.entries()) {
      const height = i === 10 ? 10000 : 100;
      signal[position - 1] = height / 2;
      signal[position] = height;
      signal[position + 1] = height / 2;
    }
    const zeros = new Array(420).fill(0);
    const read = { bases: 'A'.repeat(20), ploc: positions, qual: new Array(20).fill(40), channels: { A: signal, C: zeros, G: zeros, T: zeros } };
    const viewer = attachTraceViewer({ canvasF: canvas, scaleSelect: select, scaleNote: note });
    viewer.setData(read, null, 'synthetic', '');
    const peakY = index => {
      const x = Math.round((index + 1) * canvas.clientWidth / 22);
      const ctx = canvas.getContext('2d');
      const pixels = ctx.getImageData(x - 4, 48, 9, 124).data;
      for (let y = 0; y < 124; y++) for (let dx = 0; dx < 9; dx++) {
        const i = (y * 9 + dx) * 4;
        if (pixels[i + 3] > 50 && pixels[i + 1] > pixels[i] * 1.3 && pixels[i + 1] > pixels[i + 2] * 1.1) return y + 48;
      }
      return null;
    };
    const balanced = { normal: peakY(5), noticeVisible: !note.hidden };
    select.value = 'all'; select.dispatchEvent(new Event('change'));
    return { balanced, all: { normal: peakY(5), outlier: peakY(10), noticeVisible: !note.hidden } };
  });
  assert.equal(result.balanced.noticeVisible, true);
  assert.ok(result.balanced.normal < 130, `Normal peak should be visible: ${JSON.stringify(result)}`);
  assert.equal(result.all.noticeVisible, true);
  assert.ok(result.all.normal > 145, `All-peaks mode should use the outlier height: ${JSON.stringify(result)}`);
  assert.ok(result.all.outlier > 48 && result.all.outlier < 65, `The outlier should fit: ${JSON.stringify(result)}`);
}));

test('secondary peak calls are readable and selecting a marker opens the matching read base', () => withPage(async page => {
  await page.addInitScript(() => {
    const clear = CanvasRenderingContext2D.prototype.clearRect;
    const move = CanvasRenderingContext2D.prototype.moveTo;
    CanvasRenderingContext2D.prototype.clearRect = function (...args) {
      if (this.canvas.id === 'traceCanvasR') window.peakMarkers = [];
      return clear.apply(this, args);
    };
    CanvasRenderingContext2D.prototype.moveTo = function (x, y) {
      if (this.canvas.id === 'traceCanvasR' && this.fillStyle === '#d97706' && y === 38.5) window.peakMarkers.push({ x, y: y + 3.5 });
      return move.call(this, x, y);
    };
  });
  await assemble(page);
  assert.equal(await page.locator('#tracePeakInspector').isVisible(), true);
  await page.getByLabel('Choose a peak').selectOption({ label: 'Reverse read 8: T / G' });
  assert.match(await page.locator('#tracePeakPosition').textContent(), /Reverse read, base 8/);
  assert.equal(await page.locator('#tracePrimaryBase').textContent(), 'T');
  assert.equal(await page.locator('#traceSecondaryBase').textContent(), 'G');
  assert.equal(await page.locator('#tracePeakSelect option').count(), 2);
  assert.match(await page.locator('#tracePeakRatio').textContent(), /50.68%/);
  assert.match(await page.locator('#traceCanvasR').getAttribute('aria-label'), /original read base 8/);
  const markers = await page.evaluate(() => window.peakMarkers);
  assert.ok(markers.length >= 1);
  await page.locator('#traceCanvasR').scrollIntoViewIfNeeded();
  const box = await page.locator('#traceCanvasR').boundingBox();
  await page.mouse.click(box.x + markers[0].x, box.y + markers[0].y);
  assert.match(await page.locator('#tracePeakPosition').textContent(), /Reverse read, base 8/);
  assert.match(await page.locator('#tracePeakRatio').textContent(), /50.68%/);
  await page.locator('#traceSection').screenshot({ path: '/tmp/sanger-peak-inspector.png', style: 'astro-dev-toolbar { display: none; }' });
  await page.getByRole('button', { name: 'Reset view' }).click();
  assert.equal(await page.getByLabel('Choose a peak').inputValue(), '');
  assert.equal(await page.locator('#tracePeakDetail').isVisible(), false);
}));

test('chromatogram peaks stay out of the position and base labels at high peak height', () => withPage(async page => {
  await demo(page);
  const canvases = page.locator('#traceCanvasF, #traceCanvasR');
  await canvases.evaluateAll(items => {
    window.traceAnnotationBands = items.map(canvas => {
      const ctx = canvas.getContext('2d');
      const ratio = window.devicePixelRatio;
      return [
        ctx.getImageData(0, 0, canvas.width, Math.floor(36 * ratio)).data,
        ctx.getImageData(0, Math.ceil((canvas.clientHeight - 17) * ratio), canvas.width, Math.floor(17 * ratio)).data,
      ];
    });
  });
  await page.locator('#traceAmp').fill('4');
  const changed = await canvases.evaluateAll(items => items.reduce((total, canvas, i) => {
    const ctx = canvas.getContext('2d');
    const ratio = window.devicePixelRatio;
    const regions = [
      ctx.getImageData(0, 0, canvas.width, Math.floor(36 * ratio)).data,
      ctx.getImageData(0, Math.ceil((canvas.clientHeight - 17) * ratio), canvas.width, Math.floor(17 * ratio)).data,
    ];
    return total + regions.reduce((sum, region, j) => sum + region.reduce((count, value, k) =>
      count + (value !== window.traceAnnotationBands[i][j][k] ? 1 : 0), 0), 0);
  }, 0));
  assert.equal(changed, 0, 'Changing peak height must keep traces away from the position, quality and base labels.');
  await page.locator('#traceSection').screenshot({ path: '/tmp/sanger-viewer-boundaries.png' });
  await page.getByRole('button', { name: 'Reset view' }).click();
  assert.equal(await page.locator('#traceAmp').inputValue(), '1');
}));

test('chromatogram scrollbar reaches the end of the read when zoomed in', () => withPage(async page => {
  await page.addInitScript(() => {
    const clear = CanvasRenderingContext2D.prototype.clearRect;
    const drawText = CanvasRenderingContext2D.prototype.fillText;
    CanvasRenderingContext2D.prototype.clearRect = function (...args) {
      if (this.canvas.id === 'traceCanvasF') Object.assign(window, { traceTicks: [], traceBaseXs: [] });
      return clear.apply(this, args);
    };
    CanvasRenderingContext2D.prototype.fillText = function (value, x, y, ...rest) {
      if (this.canvas.id === 'traceCanvasF' && y === 11 && /^\d+$/.test(value)) window.traceTicks.push(Number(value));
      if (/^traceCanvas[FR]$/.test(this.canvas.id) && /^[ACGTN]$/.test(value)) window.traceBaseXs.push(x);
      return drawText.call(this, value, x, y, ...rest);
    };
  });
  await demo(page);
  assert.ok(await page.evaluate(() => Math.min(...window.traceBaseXs) > 8), 'The first base needs room inside the viewport.');
  for (let i = 0; i < 8; i++) await page.getByRole('button', { name: 'Zoom in' }).click();
  await page.locator('#traceScrollBar').evaluate(el => new Promise(resolve => {
    el.addEventListener('scroll', () => requestAnimationFrame(resolve), { once: true });
    el.scrollLeft = el.scrollWidth;
  }));
  const ticks = await page.evaluate(() => window.traceTicks);
  const file = await readFile(new URL('../../public/demo/fwd_control.ab1', import.meta.url));
  const { length } = parseABIF(Uint8Array.from(file).buffer).bases;
  assert.ok(ticks.some(value => value > length - 5), `Expected the last of ${length} forward bases; visible ticks: ${ticks}`);
}));

test('traces follow the analysis range, and the alignment of the analysis once it is known', () => withPage(async page => {
  const label = () => page.locator('#traceLabelR').textContent(), warned = () => page.locator('#traceWarn').isVisible();
  // Keep the base letters of each trace with their place on the canvas.
  await page.addInitScript(() => {
    const { clearRect, fillText } = CanvasRenderingContext2D.prototype;
    window.baseLetters = {};
    CanvasRenderingContext2D.prototype.clearRect = function (...args) {
      window.baseLetters[this.canvas.id] = [];
      return clearRect.apply(this, args);
    };
    CanvasRenderingContext2D.prototype.fillText = function (text, x, y, ...rest) {
      if (y === this.canvas.clientHeight - 20) window.baseLetters[this.canvas.id].push([Math.round(x), text]);
      return fillText.call(this, text, x, y, ...rest);
    };
  });
  const shownRows = () => page.evaluate(() => {
    const letters = ['traceCanvasF', 'traceCanvasR'].map(id => new Map(window.baseLetters[id]));
    const places = [...new Set(letters.flatMap(read => [...read.keys()]))].sort((a, b) => a - b);
    return letters.map(read => places.map(x => read.get(x) ?? '-').join(''));
  });
  await demo(page);
  assert.deepEqual([await label(), await warned()], ['Reverse (reverse-complemented)', false]);
  await page.getByText('Manual trimming', { exact: true }).click();
  await page.getByText('Enter base numbers', { exact: true }).click();
  const forward = page.getByRole('group', { name: 'Forward read' });
  await forward.getByLabel('First base').fill('1');
  await forward.getByLabel('Last base').fill('20');
  assert.equal(await warned(), false, 'the traces stay in place while numbers are typed');
  await forward.getByLabel('Last base').press('Enter');
  assert.deepEqual([await label(), await warned()], ['Reverse', true]);

  // The analysis accepted this overlap, so the page must not say the opposite. Its alignment has
  // a gap in the forward read, and the traces show it at the same place.
  const recorded = JSON.parse(await readFile(new URL('../fixtures/demo-analysis.json', import.meta.url), 'utf8'));
  const { forward: row, reverse } = recorded.summary.alignment, start = row.search(/[^-]/), end = start + 21;
  assert.equal(row.slice(start, end).replaceAll('-', '').length, 20);
  await page.route(api, route => route.fulfill({ headers: { 'access-control-allow-origin': '*' }, json: {
    ...recorded, analysis: { ...fixture.analysis, parameters: { trimF: '1:20' } },
    summary: { ...recorded.summary, trim_f: [0, 20, 399], alignment: { ...recorded.summary.alignment, forward: row.slice(0, end).padEnd(row.length, '-') } },
  } }));
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'Analysis complete.');
  assert.deepEqual([await label(), await warned()], ['Reverse (reverse-complemented)', false]);
  const [shownF, shownR] = await shownRows(), kept = [start + 2, end]; // The first base can be out of view.
  const at = shownF.indexOf(row.slice(...kept));
  assert.ok(at >= 0, shownF);
  assert.equal(shownR.slice(at, at + 19), reverse.slice(...kept));
  await page.getByRole('button', { name: 'Reset Trimming Regions' }).click();
  assert.deepEqual([await label(), await warned()], ['Reverse (reverse-complemented)', false]);
}));

test('mobile chromatograms fit the screen and show readable quality scores', () => withPage(async page => {
  await page.addInitScript(() => {
    const fillText = CanvasRenderingContext2D.prototype.fillText;
    const clearRect = CanvasRenderingContext2D.prototype.clearRect;
    CanvasRenderingContext2D.prototype.clearRect = function (...args) {
      if (['traceCanvasF', 'traceCanvasR'].includes(this.canvas.id)) {
        (window.clippedTraceLabels ||= {})[this.canvas.id] = [];
      }
      return clearRect.apply(this, args);
    };
    CanvasRenderingContext2D.prototype.fillText = function (value, x, y, ...rest) {
      if (['traceCanvasF', 'traceCanvasR'].includes(this.canvas.id) && y === 22 && /^\d+$/.test(value)) {
        (window.qualityScoresDrawn ||= {})[this.canvas.id] = true;
      }
      if (['traceCanvasF', 'traceCanvasR'].includes(this.canvas.id) && [11, 22, this.canvas.clientHeight - 5].includes(y)) {
        const half = this.measureText(String(value)).width / 2;
        if (x - half < 0 || x + half > this.canvas.clientWidth) window.clippedTraceLabels[this.canvas.id].push(String(value));
      }
      return fillText.call(this, value, x, y, ...rest);
    };
  });
  await demo(page);
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), true);
  assert.equal(await page.evaluate(() => window.qualityScoresDrawn?.traceCanvasF && window.qualityScoresDrawn?.traceCanvasR), true);
  assert.deepEqual(await page.evaluate(() => window.clippedTraceLabels), { traceCanvasF: [], traceCanvasR: [] });
  await page.locator('#traceSection').screenshot({ path: '/tmp/sanger-viewer-mobile.png' });
  const scrollbar = page.locator('#traceScrollBar');
  assert.ok(await scrollbar.evaluate(el => el.scrollLeft > 0), 'Both reads should be visible at their overlap.');
  await scrollbar.evaluate(el => { el.scrollLeft = 0; });
  assert.equal(await scrollbar.evaluate(el => el.scrollLeft), 0, 'The earlier read end remains accessible.');
}, { width: 390, height: 844 }));

test('final FASTA and server alignment are immediately visible, with clean exports and no JSON', () => withPage(async page => {
  await assemble(page);
  assert.equal(await page.locator('#downloadAnalysisBtn, #summaryCard, #orfStrip, #inspectorStrip').count(), 0);
  assert.equal(await page.locator('#pageTitle').textContent(), 'SangerAnalyst');
  assert.equal(await page.locator('#strictReport').isVisible(), true);
  assert.equal(await page.locator('#strictReport').textContent(), alignment);
  assert.equal(await page.locator('#strictReport .aln-mismatch').count(), 12);
  assert.match(await page.locator('#strict').textContent(), new RegExp(sequence));
  assert.doesNotMatch(await page.locator('#strict').textContent(), /Identity/);
  assert.match(await page.locator('#strictAlignmentStats').textContent(), /Identity80.0%16 \/ 20 alignment columns/);
  assert.match(await page.locator('#server-warn').textContent(), /mixed bases/);
  const fasta = await download(page, page.locator('.download-fasta-btn[data-target="strict"]'));
  assert.match(fasta.name, /fwd_control-high-confidence-consensus.fasta/);
  assert.equal(fasta.text, `>demo_consensus\n${sequence}\n`);
  const raw = await download(page, page.locator('.download-btn[data-target="strict"]'));
  assert.equal(raw.text, report);
  assert.equal(await page.locator('#strict').isVisible(), true);
  assert.equal(await page.locator('#fullReport').isVisible(), false);
  await page.getByRole('tab', { name: 'Full merge', exact: true }).click();
  assert.equal(await page.locator('#strictReport').isVisible(), false);
  assert.equal(await page.locator('#fullReport').isVisible(), true);
  const merged = await download(page, page.locator('.download-fasta-btn[data-target="full"]'));
  assert.equal(merged.text, `>demo_full\n${sequence}\n`);
  await page.screenshot({ path: '/tmp/sanger-desktop-results.png', fullPage: true, style: 'astro-dev-toolbar { display: none; }' });
}));

test('settings and file edits invalidate exports and BLAST', () => withPage(async page => {
  await assemble(page);
  await page.locator('#mottCutoff').fill('0.2');
  assert.equal(await page.locator('#staleResultNotice').isVisible(), true);
  assert.equal(await page.locator('.download-btn[data-target="strict"]').isDisabled(), true);
  assert.equal(await page.locator('.download-fasta-btn[data-target="strict"]').isDisabled(), true);
  for (const program of ['blastn', 'blastx']) {
    assert.equal(await page.locator(`.blast-btn[data-target="strict"][data-program="${program}"]`).isDisabled(), true);
  }
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'Analysis complete.');
  await page.locator('#fileF').setInputFiles({ name: 'sample_B_F.ab1', mimeType: 'application/octet-stream', buffer: Buffer.from('ABIFinvalid-trace') });
  assert.equal(await page.locator('#staleResultNotice').isVisible(), true);
  assert.equal(await page.locator('.download-fasta-btn[data-target="strict"]').isDisabled(), true);
}));

test('a file dropped outside the upload areas never replaces the page', () => withPage(async page => {
  await demo(page);
  const prevented = (selector, type, name) => page.locator(selector).evaluate((node, [type, name]) => {
    const dataTransfer = new DataTransfer();
    if (name) dataTransfer.items.add(new File(['x'], name));
    else dataTransfer.setData('text/plain', 'ACGT');
    const event = new DragEvent(type, { bubbles: true, cancelable: true, dataTransfer });
    node.dispatchEvent(event);
    return event.defaultPrevented;
  }, [type, name]);
  for (const type of ['dragover', 'drop']) {
    assert.equal(await prevented('#faq', type, 'read.ab1'), true);
    assert.equal(await prevented('#uploadSection .actions, #uploadSection', type, 'primer.fasta'), true);
    assert.equal(await prevented('#faq', type), false, 'dragged text keeps working');
  }
  assert.equal(await prevented('#primerF-file', 'drop', 'primer.fasta'), false, 'a file input takes the file by itself');
}));

test('resetting analysis parameters restores saved defaults and updates the trace', () => withPage(async page => {
  await assemble(page);
  const reset = page.getByRole('button', { name: 'Reset to defaults', exact: true });
  const stale = page.locator('#staleResultNotice');
  await reset.click();
  assert.equal(await stale.isVisible(), false);

  await page.locator('#mottCutoff').fill('1');
  await page.locator('#qPhred').fill('70');
  await page.locator('#secPeak').fill('100');
  const analyze = page.getByRole('button', { name: 'Analyze', exact: true });
  await analyze.click();
  await status(page, 'Analysis complete.');
  assert.equal(await stale.isVisible(), false);
  assert.equal(await page.locator('#tracePeakInspector').isVisible(), false);

  const settings = () => page.locator('#mottCutoff, #qPhred, #secPeak').evaluateAll(inputs => inputs.map(input => input.value));
  await reset.click();
  assert.deepEqual(await settings(), ['0.1', '20', '33']);
  assert.equal(await stale.isVisible(), true);
  assert.equal(await page.locator('.download-fasta-btn[data-target="strict"]').isDisabled(), true);
  assert.equal(await page.locator('#tracePeakSelect option').count(), 2);
  assert.equal(await analyze.isEnabled(), true);
  await page.reload();
  assert.deepEqual(await settings(), ['0.1', '20', '33']);
}));

test('a server failure gives a request ID that a problem report can include', () => withPage(async page => {
  const request_id = '1a2b3c4d5e6f47a8b9c0d1e2f3a4b5c6', reports = [];
  const answer = (route, response) => route.fulfill({ headers: { 'access-control-allow-origin': '*' }, ...response });
  await page.route('https://formspree.io/**', route => { reports.push(route.request().postData()); return answer(route, { json: { ok: true } }); });
  await page.route(api, route => answer(route, { status: 500, json: { error: 'Internal details', request_id } }));
  await demo(page);
  const report = async (message, include = true) => {
    await page.locator('#reportLink').click();
    const offered = await page.locator('#fbRequestRow').isVisible();
    const requestId = await page.locator('#fbRequestId').textContent();
    await page.locator('#fb_message').fill(message);
    if (offered) await page.locator('#fb_request').setChecked(include);
    await page.getByRole('button', { name: 'Send', exact: true }).click();
    await page.waitForFunction(() => !document.querySelector('#overlay').classList.contains('show'));
    return [offered, requestId, /name="request ID"\r\n\r\n1a2b3c4d\r\n/.test(reports.at(-1))];
  };
  assert.deepEqual(await report('Before any analysis'), [false, '', false]);
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'Analysis failed on the server. Check your chromatograms and try again. Request ID: 1a2b3c4d');
  assert.deepEqual(await report('It failed'), [true, '1a2b3c4d', true]);
  assert.deepEqual(await report('It failed, without the ID', false), [true, '1a2b3c4d', false]);
  // A request that never got an answer has no ID, and the older one is not about it.
  await page.route(api, route => route.abort());
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'Could not reach the analysis server.');
  assert.deepEqual(await report('No connection'), [false, '', false]);
  assert.equal(reports.length, 4);
}));

test('busy requests lock controls and restore them after API failure', () => withPage(async page => {
  let release;
  const gate = new Promise(resolve => { release = resolve; });
  await page.route(api, async route => { await gate; await route.fulfill({ status: 400, headers: { 'access-control-allow-origin': '*' }, json: { error: 'Choose another pair.' } }); });
  await demo(page);
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await page.waitForFunction(() => document.querySelector('#mottCutoff').disabled);
  assert.equal(await page.locator('#fileF').isDisabled(), true);
  assert.equal(await page.locator('#swapReadsBtn').isDisabled(), true);
  release();
  await status(page, 'Choose another pair');
  assert.equal(await page.locator('#fileF').isEnabled(), true);
  assert.equal(await page.getByRole('button', { name: 'Analyze', exact: true }).isEnabled(), true);
}));

test('empty consensus and clipboard failure are explained visibly', () => withPage(async page => {
  await page.addInitScript(() => Object.defineProperty(navigator, 'clipboard', { configurable: true, value: { writeText: () => Promise.reject(new Error('denied')) } }));
  const warning = 'WARNING: No statistically significant overlap found between Forward and Reverse reads (candidate overlap 15 bp, 8 matches) — High Confidence Consensus is empty; verify both files come from the same amplicon.';
  await assemble(page, { outputs: { consensus_strict: `>empty\n\n# ${warning}\n`, consensus_full: report }, warnings: [warning, 'Review mixed bases.'] });
  assert.equal(await page.locator('#strict').isVisible(), true);
  assert.equal(await page.locator('#strict').textContent(), 'No high-confidence consensus sequence could be made.');
  assert.deepEqual(await page.locator('#server-warn > .server-warn').allTextContents(), [
    'WARNING: Overlap validation failed.', 'Review mixed bases.',
  ]);
  const raw = await download(page, page.locator('.download-btn[data-target="strict"]'));
  assert.match(raw.text, /candidate overlap 15 bp/);
  assert.equal(await page.locator('.copy-fasta-btn[data-target="strict"]').isDisabled(), true);
  await page.getByRole('tab', { name: 'Full merge', exact: true }).click();
  await page.locator('.copy-fasta-btn[data-target="full"]').click();
  await status(page, 'Could not copy');
  assert.match(await page.locator('#status').textContent(), /Download/);
}));

test('the versioned citation appears in a matching panel and can be copied', () => withPage(async page => {
  await page.addInitScript(() => Object.defineProperty(navigator, 'clipboard', {
    configurable: true,
    value: { writeText: async text => {
      if (window.denyCopy) throw new Error('denied');
      window.copiedCitation = text;
    } },
  }));
  await page.goto(`${origin}/sangeranalyst/`);
  const how = page.getByRole('heading', { name: 'How Does It Work?', exact: true });
  assert.equal(await how.evaluate(heading => heading.closest('.how').previousElementSibling.id), 'citation');
  assert.equal(await page.locator('footer').getByRole('link', { name: 'Cite SangerAnalyst', exact: true }).count(), 0);
  const citation = page.getByRole('region', { name: 'Cite SangerAnalyst' });
  const apa = 'Bioassembly. (2026). SangerAnalyst (Version 1.3.0) [Computer software]. https://bioassembly.github.io/sangeranalyst/';
  assert.equal(await citation.locator('#citationApa').textContent(), apa);
  const panelStyle = element => {
    const { backgroundColor, borderRadius, boxShadow, padding } = getComputedStyle(element);
    const textStyle = tag => {
      const { color, fontSize, fontWeight, margin } = getComputedStyle(element.querySelector(tag));
      return { color, fontSize, fontWeight, margin };
    };
    return { backgroundColor, borderRadius, boxShadow, padding, heading: textStyle('h3'), body: textStyle('p') };
  };
  assert.deepEqual(await citation.evaluate(panelStyle), await page.locator('.how').filter({ has: how }).evaluate(panelStyle));
  assert.equal(await citation.getByText('BibTeX', { exact: true }).count(), 0);
  await citation.getByRole('button', { name: 'Copy citation', exact: true }).click();
  await page.waitForFunction(apa => window.copiedCitation === apa, apa);

  await page.evaluate(() => { window.denyCopy = true; });
  await citation.getByRole('button', { name: 'Copy citation', exact: true }).click();
  assert.match(await citation.getByRole('status').textContent(), /Select and copy the citation/);
  assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
}, { width: 320, height: 740 }));

test('upload errors keep the backend file-specific explanation', () => withPage(async page => {
  const message = 'The forward chromatogram must be no larger than 5 MB.';
  await page.route(api, route => route.fulfill({ status: 413, json: {error: message, field: 'fileF'},
    headers: {'access-control-allow-origin': '*'} }));
  await demo(page);
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, message);
  assert.equal(await page.getByRole('button', { name: 'Analyze', exact: true }).isEnabled(), true);
}));

test('single-read FASTA shows trace links and hides redundant ambiguity codes after trimming', () => withPage(async page => {
  const primary = '>Single_Read\nACGTANGTACGTACGTACGT\n';
  const mixed = '>Single_Read_IUPAC\nRCGHANGTACGTACGTACGT\n';
  const report = primary.replace('>Single_Read', '>Forward_Read') + '\n# ==== Significant secondary peaks in Forward Chromatogram:\n# 4  1  A  G  60\n';
  const trimmed = '>Primer_Trimmed_Read\nACGTACGT\n';
  const trimmedMixed = '>Primer_Trimmed_Read_IUPAC\nACGTACGT\n';
  const binding = [
    `${'read'.padEnd(12)} ${'1'.padStart(7)} ACGTACGT-ACGT 12`,
    `${' '.repeat(21)}||.|| || ||||`,
    `${'primer_f'.padEnd(12)} ${'1'.padStart(7)} ACTTA-GTCACGT 12`,
  ].join('\n');
  let submitted = false;
  await page.route(api, route => {
    const multipart = route.request().postData();
    assert.match(multipart, /name="fileF"; filename="rev_control\.ab1"/);
    assert.match(multipart, /name="primerF"\r\n\r\nACTTAGTCACGT\r\n/);
    assert.doesNotMatch(multipart, /name="(?:fileR|primerR)"/);
    submitted = true;
    return route.fulfill({
      json: { outputs: {
        read_forward: report, read_forward_iupac: mixed.replace('>Single_Read', '>Forward_Read'),
        read_primer_trim: trimmed + '\n# No significant secondary peak in "Forward Chromatogram"\n\n' + binding,
        read_primer_trim_iupac: trimmedMixed,
      }, summary: { trim_f: [3, 23, 25], trim_read_primer: [15, 23, 25],
        read_primer_sites: { forward: { span: [3, 15], reverse_complemented: false } },
      }, warnings: [] },
      headers: { 'access-control-allow-origin': '*' },
    });
  });
  await page.goto(`${origin}/sangeranalyst/`);
  const analyze = page.getByRole('button', { name: 'Analyze', exact: true });
  const mode = page.getByRole('switch', { name: 'Single chromatogram' });
  assert.equal(await mode.count(), 1);
  assert.equal(await mode.isChecked(), false);
  assert.equal(await analyze.isDisabled(), true);
  const forward = page.getByLabel('Forward read (.ab1)', { exact: true });
  const reverse = page.getByLabel('Reverse read (.ab1)', { exact: true });
  const primer = page.locator('#primerF-text');
  const demoFile = name => fileURLToPath(new URL(`../../public/demo/${name}`, import.meta.url));
  await forward.setInputFiles(demoFile('fwd_control.ab1'));
  assert.equal(await analyze.isDisabled(), true);
  assert.equal(await page.locator('#status').textContent(), '');
  await reverse.setInputFiles(demoFile('rev_control.ab1'));
  await primer.fill('ACTTAGTCACGT');
  assert.equal(await analyze.isEnabled(), true);

  await mode.check();
  const single = page.getByLabel('Chromatogram (.ab1)', { exact: true });
  assert.equal(await single.isVisible(), true);
  assert.equal(await analyze.isDisabled(), true);
  for (const hidden of [forward, reverse, page.locator('#swapReadsBtn')]) {
    assert.equal(await hidden.isVisible(), false);
  }
  assert.equal(await primer.isVisible(), true);
  await single.setInputFiles(demoFile('rev_control.ab1'));
  await analyze.click();
  await status(page, 'Analysis complete.');
  assert.equal(submitted, true);
  assert.deepEqual(await page.getByRole('tab').allTextContents(), ['Single read', 'Primer trimmed read']);
  assert.match(await page.locator('#readFDetails').textContent(), /Original read bases 4–23 of 25/);
  assert.equal(await page.locator('#readF').textContent(), primary);
  assert.equal(await page.locator('#readFMixed').textContent(), mixed);
  await page.getByRole('heading', { name: 'With ambiguity codes', exact: true }).waitFor();
  const legendItems = page.locator('#readFMixedLegend li');
  assert.deepEqual(await legendItems.allTextContents(), ['R = A or G', 'H = A, C, or T', 'N = Unknown base']);
  const [rTop, hTop, nTop] = await legendItems.evaluateAll(items => items.map(item => item.getBoundingClientRect().top));
  assert.ok(rTop < hTop && hTop < nTop);
  assert.equal(await page.locator('#readFLegend').textContent(), 'N = Unknown base');
  await page.locator('#readFMixed').getByRole('button', { name: 'View R at FASTA base 1' }).click();
  assert.match(await page.locator('#traceReviewLabel').textContent(), /FASTA base 1 \(R\).*\nOriginal .ab1 base 4\n/, 'no calls, because this file has another length');
  await page.getByRole('button', { name: 'Back to result ↓' }).click();
  await page.locator('#readF').getByRole('button', { name: 'View N at FASTA base 6' }).click();
  assert.match(await page.locator('#traceReviewLabel').textContent(), /Original .ab1 base 9\n/);
  await page.getByRole('button', { name: 'Back to result ↓' }).click();
  const primaryDownload = page.locator('.download-fasta-btn[data-target="readF"]');
  const mixedDownload = page.locator('.download-fasta-btn[data-target="readFMixed"]');
  assert.deepEqual(await download(page, primaryDownload), { name: 'SangerAnalyst-rev_control-single-read-primary.fasta', text: primary });
  assert.deepEqual(await download(page, mixedDownload), { name: 'SangerAnalyst-rev_control-single-read-iupac.fasta', text: mixed });
  await page.getByRole('columnheader', { name: 'Read position', exact: true }).waitFor();
  assert.match(await page.locator('#sharedPeaks tbody').textContent(), /Read41AG60%/);
  await page.getByRole('tab', { name: 'Primer trimmed read', exact: true }).click();
  assert.match(await page.locator('#readTrimDetails').textContent(), /Original read bases 16–23 of 25/);
  const map = page.locator('#readPrimerBindingResults');
  assert.ok(await map.evaluate(el => document.getElementById('readTrimMixed').compareDocumentPosition(el) & Node.DOCUMENT_POSITION_FOLLOWING));
  assert.deepEqual(await map.locator('.primer-map-row').allTextContents(), ['Read4–23', 'Primer F →4–15', 'Trimmed16–23']);
  assert.equal(await map.locator('.primer-map-axis').textContent(), '25 bp');
  assert.equal(await map.locator('.map-site.map-mismatch').getAttribute('title'), 'Mismatch: Read 6');
  assert.deepEqual(await map.locator('.map-site.map-gap').evaluateAll(marks => marks.map(mark => mark.title)), [
    'Gap: Read 9', 'Gap: Read between 11 and 12',
  ]);
  const aligned = map.getByLabel('Forward primer alignment', { exact: true });
  assert.match(await aligned.textContent(), /^Read\s+4\s+ACGTACGT-ACGT 15/);
  assert.equal(await aligned.locator('.aln-mismatch').count(), 2);
  assert.equal(await aligned.locator('.aln-gap').count(), 4);
  assert.match(await page.locator('#sharedPeaks').textContent(), /no significant secondary peaks/);
  assert.equal((await download(page, page.locator('.download-fasta-btn[data-target="readTrim"]'))).text, trimmed);
  assert.equal(await page.locator('.download-fasta-btn[data-target="readTrimMixed"]').isVisible(), false);
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth), true);

  await mode.uncheck();
  assert.equal(await single.isVisible(), false);
  assert.equal(await forward.isVisible(), true);
  assert.equal(await reverse.isVisible(), true);
  assert.equal(await forward.evaluate(input => input.files[0].name), 'fwd_control.ab1');
  assert.equal(await reverse.evaluate(input => input.files[0].name), 'rev_control.ab1');
  assert.equal(await primer.inputValue(), 'ACTTAGTCACGT');
  assert.equal(await analyze.isEnabled(), true);
  assert.equal(await primaryDownload.isDisabled(), true);
  assert.equal(await mixedDownload.isDisabled(), true);
}, { width: 390, height: 844 }));

test('manual consensus edits follow FASTA exports, BLAST, and the selected result', () => withPage(async page => {
  await page.addInitScript(() => Object.defineProperty(navigator, 'clipboard', {
    configurable: true, value: { writeText: async text => { window.copiedFasta = text; } },
  }));
  await assemble(page);
  const editor = page.locator('#consensusEditor summary');
  await editor.click();
  const position = page.getByLabel('FASTA position');
  const marker = page.locator('#strict .fasta-selected-base');
  assert.equal(await marker.textContent({ timeout: 5000 }), 'A');
  await position.fill('2');
  assert.equal(await marker.textContent({ timeout: 5000 }), 'C');
  assert.equal(await marker.getAttribute('data-fasta-position'), '2');
  await position.fill('');
  assert.equal(await marker.count(), 0);
  await position.fill('1');
  await page.getByLabel('Use base').selectOption('T');
  await page.getByRole('button', { name: 'Apply base', exact: true }).click();
  const edited = `>demo_consensus_edited\nT${sequence.slice(1)}\n`;
  assert.equal(await page.locator('#strict').textContent(), edited);
  assert.equal(await page.locator('#strict .manual-base').textContent(), 'T');
  assert.equal(await marker.textContent(), 'T');
  await page.getByRole('button', { name: 'Copy FASTA', exact: true }).click();
  await page.waitForFunction(text => window.copiedFasta === text, edited);
  assert.equal((await download(page, page.getByRole('button', { name: 'Download .fasta', exact: true }))).text, edited);
  const analysis = await download(page, page.getByRole('button', { name: 'Download Report (.txt)', exact: true }));
  assert.match(analysis.text, /Manual FASTA edits.*\n# 1\tA\tT/);
  const blast = await openBlastQuery(page, page.getByRole('button', { name: 'NCBI BLASTn' }));
  assert.equal(blast.get('QUERY').replaceAll('\r\n', '\n'), edited);
  await page.getByRole('tab', { name: 'Full merge', exact: true }).click();
  assert.equal(await page.locator('#full').textContent(), `>demo_full\n${sequence}\n`);
  assert.equal(await marker.count(), 0);
  await page.getByRole('tab', { name: 'High confidence', exact: true }).click();
  await editor.click();
  await page.getByRole('button', { name: 'Restore base', exact: true }).click();
  assert.equal(await page.locator('#strict').textContent(), `>demo_consensus\n${sequence}\n`);
  assert.equal(await marker.textContent(), 'A');
  await editor.click();
  await marker.waitFor({ state: 'detached' });
}, { width: 390, height: 844 }));

test('an extra base can be deleted from the consensus, reviewed, and restored', () => withPage(async page => {
  const recorded = JSON.parse(await readFile(new URL('../fixtures/demo-analysis.json', import.meta.url)));
  const { fasta: automatic, seq } = extractCleanFasta(recorded.outputs.consensus_strict);
  await assemble(page, recorded);
  const button = name => page.getByRole('button', { name, exact: true }), strict = page.locator('#strict');
  const label = page.locator('#traceReviewLabel'), marker = strict.locator('.fasta-selected-base');

  // Only the forward read has base 21. Its gap in the alignment opens the traces and selects the base in the editor.
  await page.locator('#strictReport').getByRole('button', { name: 'Inspect consensus base 21: forward A, reverse -' }).first().click();
  await page.getByRole('button', { name: 'Back to result' }).click();
  await page.locator('#consensusEditor summary').click();
  assert.equal(await page.getByLabel('FASTA position').inputValue(), '21');
  assert.equal(await page.locator('#editPositionNote').isVisible(), false);
  await button('Delete base').click();
  const edited = `>Consensus_Strict_edited\n${wrapFastaSeq(seq.slice(0, 20) + seq.slice(21))}\n`;
  assert.equal(await strict.textContent(), edited);
  assert.equal(await page.locator('#editBaseEvidence').textContent(),
    'Automatic base: A. Forward read: A, Q21. Reverse read: no base. Deleted from the exported FASTA.');
  assert.equal(await page.locator('#consensusEditor summary').textContent(), 'Edit consensus bases (1 changed)');
  assert.equal(await page.locator('#editPositionNote').isVisible(), true);
  assert.deepEqual([await button('Delete base').isDisabled(), await button('Restore base').isDisabled()], [true, false]);

  // The deleted base stays visible, but a manual copy leaves it out like the exports.
  const deleted = button('Review deleted base 21');
  assert.equal(await deleted.evaluate(node => getComputedStyle(node, '::before').content), '"A"');
  assert.equal(await marker.getAttribute('aria-label'), 'Review deleted base 21');
  assert.equal(await strict.evaluate(node => {
    getSelection().selectAllChildren(node);
    return getSelection().toString().trim();
  }), edited.trim());
  assert.equal((await download(page, button('Download .fasta'))).text, edited);
  assert.match((await download(page, button('Download Report (.txt)'))).text, /# Manual FASTA edits.*\n# 21\tA\tdeleted\n$/);

  // Later bases keep their positions, so they still open the right place.
  for (const position of [22, 100]) {
    await page.getByLabel('FASTA position').fill(String(position));
    assert.equal(await marker.count(), 1);
    assert.equal(await strict.evaluate(node => {
      const range = document.createRange();
      range.setStart(node, 0);
      range.setEndBefore(node.querySelector('.fasta-selected-base'));
      return range.toString().split('\n').slice(1).join('').length;
    }), position - 2);
    assert.equal(await marker.textContent(), seq[position - 1]);
  }
  await deleted.click();
  assert.equal(await label.textContent(), 'High confidence: consensus base 21 (A, deleted)\nForward .ab1: base 20 (A, Q21)\n'
    + 'Reverse read: no base\nBlue outlines mark the selected bases.');
  await page.getByRole('button', { name: 'Back to result' }).click();
  await button('View chromatograms ↑').first().click();
  assert.match(await label.textContent(), /^High confidence: consensus base 21 \(A, deleted\)\n/);
  await button('Restore base').click();
  assert.equal(await strict.textContent(), automatic);
  assert.deepEqual([await deleted.count(), await page.locator('#editPositionNote').isVisible()], [0, false]);
}, { width: 390, height: 844 }));

test('the visible chromatograms can be saved as a sharp image', () => withPage(async page => {
  await demo(page);
  const width = await page.locator('#traceCanvasF').evaluate(canvas => canvas.clientWidth);
  const save = async () => {
    const file = await saveFile(page, page.getByRole('button', { name: 'Save image', exact: true }));
    assert.equal(file.name, 'SangerAnalyst-fwd_control-chromatogram.png');
    const bytes = await readFile(file.path);
    // Count strongly colored pixels in the upper and the lower half, one half per read.
    const colored = await page.evaluate(async source => {
      const bitmap = await createImageBitmap(await (await fetch(source)).blob());
      const canvas = Object.assign(document.createElement('canvas'), { width: bitmap.width, height: bitmap.height });
      const context = canvas.getContext('2d');
      context.drawImage(bitmap, 0, 0);
      const { data } = context.getImageData(0, 0, bitmap.width, bitmap.height), counts = [0, 0];
      for (let i = 0; i < data.length; i += 4) {
        if (Math.max(data[i], data[i + 1], data[i + 2]) - Math.min(data[i], data[i + 1], data[i + 2]) > 120) counts[Number(i >= data.length / 2)]++;
      }
      return counts;
    }, `data:image/png;base64,${bytes.toString('base64')}`);
    return { width: bytes.readUInt32BE(16), height: bytes.readUInt32BE(20), colored };
  };
  const image = await save();
  assert.equal(image.width, (width + 32) * 4);
  assert.equal(image.height, (2 * 190 + 84) * 4);
  assert.ok(image.colored.every(count => count > 5000), `both traces are drawn: ${image.colored}`);
  await page.locator('#traceZoomOut').click();
  assert.notDeepEqual(await save(), image, 'the image follows the view');
}));

test('a mixed base confirmed by both reads has its own FASTA and opens both traces', () => withPage(async page => {
  const plain = 'ACGTACGTACGTACGTACGT';
  const coded = 'ACGTRCGTACGTACGTACGT';
  const body = {
    outputs: {
      consensus_strict: `>Consensus_Strict\n${plain}\n\n# report\n`, consensus_strict_iupac: `>Consensus_Strict_IUPAC\n${coded}`,
      consensus_full: `>Consensus\n${plain}\n\n# report\n`,
    },
    warnings: [], analysis: null,
    summary: {
      orientation: 'revcomp', overlap_passed: true, trim_f: [0, 20, 399], trim_r: [377, 397, 397],
      alignment: { schema_version: 1, forward: plain, reverse: plain, overlap_span: [0, 20], conflicts: [],
        outputs: { consensus_strict: { span: [0, 20], notes: [] }, consensus_full: { span: [0, 20], notes: [] } } },
    },
  };
  await assemble(page, body);
  const section = page.locator('section', { has: page.locator('#strictMixed') });
  assert.equal(await section.getByRole('heading', { name: 'With ambiguity codes' }).isVisible(), true);
  assert.equal(await page.locator('#strict').textContent(), `>Consensus_Strict\n${plain}\n`);
  assert.equal(await page.locator('#strictMixed').textContent(), `>Consensus_Strict_IUPAC\n${coded}\n`);
  assert.equal(await page.locator('#strictMixedLegend').textContent(), 'R = A or G');
  assert.deepEqual(await download(page, section.getByRole('button', { name: 'Download .fasta' })), {
    name: 'SangerAnalyst-fwd_control-high-confidence-consensus-iupac.fasta', text: `>Consensus_Strict_IUPAC\n${coded}\n`,
  });
  await page.getByRole('button', { name: 'Inspect mixed base R at consensus base 5' }).click();
  assert.equal(await page.locator('#traceReviewLabel').textContent(),
    'High confidence: consensus base 5 (R)\nForward .ab1: base 5 (A, Q10)\nReverse .ab1: base 393 (A, Q46)\nBlue outlines mark the selected bases.');
  await page.locator('#consensusEditor summary').click();
  assert.equal(await page.locator('#editBaseEvidence').textContent(), 'Automatic base: A. Forward read: A, Q10. Reverse read: A, Q46.');
  await page.getByRole('tab', { name: 'Full merge', exact: true }).click();
  assert.equal(await page.locator('#fullMixed').isVisible(), false);
}));

test('a warning about continuing double peaks opens the base where they start', () => withPage(async page => {
  const mixed = (first_base, last_base) => ({ mixed_signal: { first_base, last_base, double_peaks: 0.7, indel_size: null } });
  const warning = (range, read) => `WARNING: Double peaks continue through .ab1 bases ${range} of the ${read} read (70% of them).`;
  await recordTraceRulers(page);
  await assemble(page, {
    ...fixture, warnings: [...fixture.warnings, warning('120–300', 'forward'), warning('90–250', 'reverse')],
    summary: { ...fixture.summary, reads: { forward: mixed(120, 300), reverse: mixed(90, 250) } },
  });
  const boxes = page.locator('#server-warn > .server-warn');
  assert.deepEqual(await boxes.evaluateAll(list => list.map(box => box.querySelectorAll('button').length)), [0, 1, 1]);
  await page.getByRole('tab', { name: 'Full merge', exact: true }).click();
  const label = page.locator('#traceReviewLabel');
  await page.getByRole('button', { name: 'Show base 120 in the chromatogram' }).click();
  assert.equal(await label.textContent(), 'Forward read: double peaks continue from .ab1 base 120 to 300\nA blue outline marks the first of these bases.');
  assert.match(await page.locator('#traceCanvasF').getAttribute('aria-label'), /selected original read base 120$/);
  // The ruler counts .ab1 bases like the link, although a paired read rarely starts in the first column.
  const offCenter = (key, position) => page.locator(`#traceCanvas${key}`).evaluate((canvas, label) =>
    Math.abs(window.traceRulers[canvas.id][label] - canvas.clientWidth / 2), position);
  assert.ok(await offCenter('F', 120) < 2);

  const button = page.getByRole('button', { name: 'Show base 90 in the chromatogram' });
  await button.click();
  assert.match(await label.textContent(), /^Reverse read: double peaks continue from .ab1 base 90 to 250\n/);
  assert.match(await page.locator('#traceCanvasR').getAttribute('aria-label'), /selected original read base 90$/);
  assert.ok(await offCenter('R', 90) < 2);
  assert.equal(await page.locator('#traceReview').evaluate(node => node === document.activeElement), true);
  await page.getByRole('button', { name: 'Back to result' }).click();
  assert.equal(await button.evaluate(node => node === document.activeElement), true);
  assert.equal(await page.getByRole('tab', { name: 'Full merge', exact: true }).getAttribute('aria-selected'), 'true');

  // Changed inputs disable the link like every other trace link.
  await page.locator('#qPhred').fill('25');
  assert.deepEqual([await button.isDisabled(), await page.locator('#traceReview').isVisible()], [true, false]);
}));

async function recordTraceRulers(page) {
  await page.addInitScript(() => {
    window.traceRulers = {};
    const clear = CanvasRenderingContext2D.prototype.clearRect;
    const drawText = CanvasRenderingContext2D.prototype.fillText;
    CanvasRenderingContext2D.prototype.clearRect = function (...args) {
      if (/^traceCanvas[FR]$/.test(this.canvas.id)) window.traceRulers[this.canvas.id] = {};
      return clear.apply(this, args);
    };
    CanvasRenderingContext2D.prototype.fillText = function (value, x, y, ...rest) {
      const ruler = window.traceRulers[this.canvas.id];
      if (ruler && y === 11 && /^\d+$/.test(value)) ruler[value] = x;
      return drawText.call(this, value, x, y, ...rest);
    };
  });
}

async function dragOnTrace(page, canvas, firstX, lastX) {
  await canvas.scrollIntoViewIfNeeded();
  const box = await canvas.boundingBox();
  const y = box.y + box.height / 2;
  await page.mouse.move(box.x + firstX, y);
  await page.mouse.down();
  await page.mouse.move(box.x + lastX, y, { steps: 4 });
  await page.mouse.up();
}

function trimEdge(page, canvas, side) {
  return page.locator('.trace-wrap').filter({ has: canvas }).locator(`[data-trim-edge="${side}"]`);
}

async function slideTrimEdge(page, canvas, side, delta) {
  const edge = trimEdge(page, canvas, side);
  await edge.scrollIntoViewIfNeeded();
  const box = await edge.boundingBox();
  const x = box.x + box.width / 2, y = box.y + box.height / 2;
  await page.mouse.move(x, y);
  await page.mouse.down();
  await page.mouse.move(x + delta, y, { steps: 4 });
  await page.mouse.up();
}

test('local Flask: resizing a trim range updates FASTAs and trace links', { skip: !process.env.SANGER_INTEGRATION }, () => withPage(async page => {
  await recordTraceRulers(page);
  await page.goto(`${origin}/sangeranalyst/`, { waitUntil: 'domcontentloaded' });
  await page.getByRole('switch', { name: 'Single chromatogram' }).check();
  const trace = fileURLToPath(new URL('../../../sangeranalyst-api/tests/fixtures/single_read.ab1', import.meta.url));
  await page.getByLabel('Chromatogram (.ab1)', { exact: true }).setInputFiles(trace);
  await page.locator('#manualTrimming > summary').click();
  await page.getByRole('button', { name: 'Reset view' }).click();
  const canvas = page.locator('#traceCanvasF');
  await trimEdge(page, canvas, 'start').waitFor({ timeout: 5000 });
  await trimEdge(page, canvas, 'end').waitFor({ timeout: 5000 });
  const ticks = await page.evaluate(() => window.traceRulers.traceCanvasF);
  const [[near, nearX], [far, farX]] = Object.entries(ticks).map(([pos, x]) => [Number(pos), x]);
  const spacing = (farX - nearX) / (far - near);
  await slideTrimEdge(page, canvas, 'start', 3 * spacing);
  assert.match(await page.locator('#trimStatusF').textContent(), /Keeping bases 7–23 of 25/);
  await slideTrimEdge(page, canvas, 'end', -11 * spacing);
  assert.match(await page.locator('#trimStatusF').textContent(), /Keeping bases 7–12 of 25/);
  const analyze = page.getByRole('button', { name: 'Analyze', exact: true });
  await analyze.click();
  await status(page, 'Analysis complete.');
  assert.match(await page.locator('#readFDetails').textContent(), /Original read bases 7–12 of 25/);
  assert.match(await page.locator('#manualRangeNotice').textContent(), /Manual trimming kept read bases 7–12/);
  assert.equal(await page.locator('#readF').textContent(), '>Single_Read\nTANGTA\n');
  assert.equal(await page.locator('#readFMixed').textContent(), '>Single_Read_IUPAC\nHANGTA\n');
  await page.getByRole('button', { name: 'View H at FASTA base 1' }).click();
  assert.match(await page.locator('#traceReviewLabel').textContent(), /Original .ab1 base 7/);
  await page.getByText('Enter base numbers', { exact: true }).click();
  const last = page.getByRole('spinbutton', { name: 'Last base', exact: true });
  await last.fill('26');
  assert.equal(await page.locator('.download-fasta-btn[data-target="readF"]').isDisabled(), true);
  await analyze.click();
  await status(page, 'Enter a read range using bases 1 to 25');
  await page.getByRole('button', { name: 'Reset Trimming Regions', exact: true }).click();
  await analyze.click();
  await status(page, 'Analysis complete.');
  assert.equal(await page.locator('#readF').textContent(), '>Single_Read\nACGTANGTACGTACGTACGT\n');
}, { width: 390, height: 844 }));

test('manual ranges require confirmation from the analysis API', () => withPage(async page => {
  await page.route(api, route => {
    assert.match(route.request().postData(), /name="trimF"\r\n\r\n2:399\r\n/);
    return route.fulfill({ json: fixture, headers: { 'access-control-allow-origin': '*' } });
  });
  await demo(page);
  await page.locator('#manualTrimming > summary').click();
  await page.getByText('Enter base numbers', { exact: true }).click();
  await page.locator('#trimStartF').fill('2');
  await page.locator('#trimEndF').fill('399');
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'The server did not apply the manual read range');
  assert.equal(await page.locator('#results').isVisible(), false);
}));

test('paired trim edges resize independently in original read coordinates', () => withPage(async page => {
  await recordTraceRulers(page);
  await assemble(page);
  const downloadButton = page.locator('.download-fasta-btn[data-target="strict"]');
  assert.equal(await downloadButton.isEnabled(), true);
  const reverse = page.locator('#traceCanvasR');
  const cursor = () => reverse.evaluate(canvas => getComputedStyle(canvas).cursor);
  const grab = await cursor();
  assert.match(grab, /^url\(.+\) 12 12, grab$/);
  const scroll = page.locator('#traceScrollBar');
  const viewport = () => scroll.evaluate(el => ({ position: el.scrollLeft, zoom: el.scrollWidth }));
  const zoomIn = page.getByRole('button', { name: 'Zoom in' });
  await zoomIn.click();
  await zoomIn.click();
  await scroll.evaluate(el => new Promise(resolve => {
    el.addEventListener('scroll', () => requestAnimationFrame(resolve), { once: true });
    el.scrollLeft += 300;
  }));
  const beforeOpening = await viewport();
  const manual = page.locator('#manualTrimming > summary');
  await manual.click();
  await page.evaluate(() => new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve))));
  assert.deepEqual(await viewport(), beforeOpening, 'Opening manual trimming preserves pan and zoom');
  await page.getByRole('button', { name: 'Reset view' }).click();
  await trimEdge(page, reverse, 'start').waitFor();
  await trimEdge(page, reverse, 'end').waitFor();
  assert.equal(await cursor(), grab);
  const headingStyle = summary => {
    const { color, fontSize } = getComputedStyle(summary);
    return { color, fontSize: parseFloat(fontSize) };
  };
  const parentStyle = await manual.evaluate(headingStyle);
  const childStyle = await page.locator('#trimBaseNumbers > summary').evaluate(headingStyle);
  assert.notEqual(childStyle.color, parentStyle.color);
  assert.ok(childStyle.fontSize < parentStyle.fontSize);
  await zoomIn.click();
  const box = await reverse.boundingBox();
  const beforePan = await scroll.evaluate(el => el.scrollLeft);
  await dragOnTrace(page, reverse, box.width / 2 + 25, box.width / 2 - 25);
  assert.notEqual(await scroll.evaluate(el => el.scrollLeft), beforePan);
  assert.equal(await page.locator('#trimStatusR').isVisible(), false);
  assert.equal(await downloadButton.isEnabled(), true);
  await page.getByRole('button', { name: 'Reset view' }).click();
  const rulers = await page.evaluate(() => window.traceRulers);
  for (const [key, filename] of [['F', 'fwd_control.ab1'], ['R', 'rev_control.ab1']]) {
    const canvas = page.locator(`#traceCanvas${key}`);
    const [firstX, lastX] = Object.values(rulers[`traceCanvas${key}`]);
    if (key === 'R') assert.ok(firstX > lastX, 'Reverse-complemented trace runs in descending original base order');
    const file = await readFile(new URL(`../../public/demo/${filename}`, import.meta.url));
    const [start, end] = computeMottTrimWindow(parseABIF(Uint8Array.from(file).buffer).qual);
    const edge = trimEdge(page, canvas, 'start');
    assert.match(await edge.evaluate(el => getComputedStyle(el).cursor), /^url\(.+\) 12 12, ew-resize$/);
    await slideTrimEdge(page, canvas, 'start', 35);
    const text = await page.locator(`#trimStatus${key}`).textContent();
    const [, first, last] = text.match(/Keeping bases (\d+)–(\d+)/);
    if (key === 'R') {
      assert.equal(Number(first), start + 1);
      assert.ok(Number(last) < end);
    } else {
      assert.ok(Number(first) > start + 1);
      assert.equal(Number(last), end);
    }
  }
  assert.equal(await downloadButton.isDisabled(), true);
  const reset = page.getByRole('button', { name: 'Reset Trimming Regions', exact: true });
  await reset.click();
  assert.equal(await page.locator('#trimStatusF').isVisible(), false);
  assert.equal(await page.locator('#trimStatusR').isVisible(), false);
  assert.equal(await reset.isDisabled(), true);
  const beforeClosing = await viewport();
  await manual.click();
  await trimEdge(page, reverse, 'start').waitFor({ state: 'hidden' });
  assert.deepEqual(await viewport(), beforeClosing, 'Closing manual trimming preserves pan and zoom');
  assert.equal(await cursor(), grab);
}));

test('rejected joins stay exportable with warnings in maps and reports', () => withPage(async page => {
  await page.addInitScript(() => {
    Object.defineProperty(navigator, 'clipboard', { configurable: true, value: { writeText: async text => { window.copiedFasta = text; } } });
  });
  const warning = 'WARNING: Overlap validation failed. Any Full Merge or Primer-Trimmed sequence is a candidate assembly.';
  const full = '>full\nAAAACCCC\n';
  const primer = '>trimmed\nAAACCC\n';
  await assemble(page, {
    outputs: { consensus_strict: '>empty\n', consensus_full: `${full}\n# ${warning}\n`, primer_trim: `${primer}\n# ${warning}\n` },
    warnings: [warning], summary: { overlap_passed: false, orientation: 'revcomp', alignment: {
      schema_version: 1, forward: 'AAAA----', reverse: '----CCCC', overlap_span: null, conflicts: [],
      outputs: { consensus_full: { span: [0, 8], notes: ['has support from only one read at 8 of 8 called positions.'] },
        consensus_strict: { span: null }, primer_trim: { span: [1, 7] } },
    } },
  });
  assert.equal(await page.locator('#server-warn > .server-warn').textContent(), 'WARNING: Overlap validation failed.');
  assert.equal(await page.locator('.download-fasta-btn[data-target="strict"]').isDisabled(), true);
  for (const [key, tab, expected, map] of [['full', 'Full merge', full, '#fullReadCoverage'],
    ['primerTrim', 'Primer trimmed', primer, '#primerBindingResults']]) {
    await page.getByRole('tab', { name: tab, exact: true }).click();
    assert.equal(await page.locator(`${map} .primer-map-row`).last().locator('span').first().textContent(), 'Consensus');
    assert.match(await page.locator(map).textContent(), /Overlap validation failed/);
    assert.equal(await page.locator(`${map} .map-selected`).count(), 0);
    assert.equal(await page.locator(`#${key} .conflict-base`).count(), 0);
    assert.equal((await download(page, page.locator(`.download-fasta-btn[data-target="${key}"]`))).text, expected);
    await page.locator(`.copy-fasta-btn[data-target="${key}"]`).click();
    assert.equal(await page.evaluate(() => window.copiedFasta), expected);
    const fields = await openBlastQuery(page, page.locator(`.blast-btn[data-target="${key}"][data-program="blastn"]`));
    assert.equal(fields.get('QUERY').replaceAll('\r\n', '\n'), expected);
    assert.ok((await download(page, page.locator(`.download-btn[data-target="${key}"]`))).text.includes(warning));
  }
}));

test('identical inputs retain all-N warnings, exports, and a report note', () => withPage(async page => {
  const strict = '>strict\nNNNN\n';
  const report = strict + '\n# Both uploads are identical and provide evidence from one read.\n';
  const notes = ['contains only Ns (no bases were called).'];
  await assemble(page, { outputs: { consensus_strict: report, consensus_full: report },
    warnings: [`WARNING: High Confidence ${notes[0]}`],
    summary: { overlap_passed: true, identical_inputs: true, alignment: {
      schema_version: 1, forward: 'ACGT', reverse: 'ACGT', overlap_span: [0, 4],
      outputs: { consensus_full: { span: [0, 4], notes }, consensus_strict: { span: [0, 4], notes } },
    } },
  });
  assert.doesNotMatch(await page.locator('#results').textContent(), /Both uploads are identical/);
  assert.match(await page.locator('#strictReadCoverage').textContent(), /contains only Ns/);
  assert.equal((await download(page, page.locator('.download-fasta-btn[data-target="strict"]'))).text, strict);
  assert.equal((await download(page, page.locator('.download-btn[data-target="strict"]'))).text, report);
  assert.equal(await page.locator('.copy-fasta-btn[data-target="strict"]').isEnabled(), true);
  for (const program of ['blastn', 'blastx']) {
    assert.equal(await page.locator(`.blast-btn[data-target="strict"][data-program="${program}"]`).isEnabled(), true);
  }
}));

test('mobile result actions fit the viewport', () => withPage(async page => {
  await assemble(page);
  await page.getByRole('tab', { name: 'Full merge', exact: true }).click();
  await page.locator('.download-fasta-btn[data-target="full"]').scrollIntoViewIfNeeded();
  assert.equal(await page.locator('#fullReport').evaluate(el => getComputedStyle(el).whiteSpace), 'pre');
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth), true);
  await page.screenshot({ path: '/tmp/sanger-mobile-results.png', fullPage: true, style: 'astro-dev-toolbar { display: none; }' });
}, { width: 390, height: 844 }));

test('local Flask smoke: bundled chromatograms assemble and export', { skip: !process.env.SANGER_INTEGRATION }, () => withPage(async page => {
  await demo(page);
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'Analysis complete.');
  assert.deepEqual(await page.getByRole('tab').allTextContents(), [
    'High confidence', 'Full merge', 'Primer trimmed', 'Forward read', 'Reverse read',
  ]);
  for (const [direction, key] of [['Forward', 'readF'], ['Reverse', 'readR']]) {
    await page.getByRole('tab', { name: `${direction} read`, exact: true }).click();
    const panel = page.getByRole('tabpanel', { name: `${direction} read`, exact: true });
    assert.equal(await panel.getByRole('button', { name: 'Download .fasta', exact: true }).count(), 1);
    assert.match(await panel.locator(`#${key}`).textContent(), new RegExp(`^>${direction}_Read\\n[ACGTN]`));
    assert.match(await panel.locator(`#${key}Mixed`).textContent(), new RegExp(`^>${direction}_Read_IUPAC\\n[ACGTN]`));
  }
  assert.equal(await page.locator('#primerOutcome').isVisible(), false);
  await page.getByRole('tab', { name: 'Primer trimmed', exact: true }).click();
  assert.match(await page.locator('#primerTrimReport').textContent(), /forward\s+1/);
  assert.deepEqual(await page.locator('#primerBindingResults .primer-map-row').allTextContents(), [
    'Forward →29–429', 'Primer R ←408–428', 'Reverse ←1–391', 'Primer F →2–25', 'Consensus26–407',
  ]);
  const trimmedColumns = (await page.locator('#primerTrimReport').textContent()).split('\n')
    .filter(line => line.startsWith('forward')).map(line => line.match(/\d+\s+([A-Z-]+)\s+\d+/)[1].length);
  assert.deepEqual(trimmedColumns, [60, 60, 60, 60, 60, 60, 22]);
  assert.match(await page.locator('#primerBindingResults .map-key').textContent(), /Primer/);
  assert.match(await page.locator('#primerBindingResults .map-key').textContent(), /NNNN/);
  assert.equal(await page.locator('#primerBindingResults .map-key [aria-label="Uncalled bases"] .map-uncalled').count(), 1);
  assert.equal(await page.locator('#primerBindingResults .map-key .map-used').evaluate(el => getComputedStyle(el).borderLeftColor), 'rgb(189, 48, 56)');
  await page.locator('#primerBindingResults .primer-map').screenshot({ path: '/tmp/sanger-demo-primer-map.png' });
  await page.locator('#primerTrimReport').screenshot({ path: '/tmp/sanger-demo-trimmed-alignment.png' });
  assert.doesNotMatch(await page.locator('#results').textContent(), /anchored span/);
  const fasta = await download(page, page.locator('.download-fasta-btn[data-target="primerTrim"]'));
  assert.match(fasta.text.split('\n').slice(1).join(''), /^[ACGTNRYKMSWBDHV]+$/);
  await page.screenshot({ path: '/tmp/sanger-demo-final-results.png', fullPage: true, style: 'astro-dev-toolbar { display: none; }' });
  assert.match(await page.locator('#strictReport').textContent(), /forward\s+1/);
  assert.notEqual(await page.locator('#fullReport').textContent(), await page.locator('#primerTrimReport').textContent());
  await page.getByLabel('Choose a peak').selectOption({ label: 'Reverse read 8: T / G' });
  for (const [tab, id, position] of [['High confidence', 'strict', 16], ['Full merge', 'full', 44], ['Primer trimmed', 'primerTrim', 19]]) {
    await page.getByRole('tab', { name: tab, exact: true }).click();
    await page.locator(`#${id} .conflict-base[data-conflict-index="1"]`).click();
    assert.match(await page.locator(`#${id}Conflicts`).textContent(), /Read quality: forward Q\d+, reverse Q\d+/);
    assert.match(await page.locator('#traceReviewLabel').textContent(), new RegExp(`consensus base ${position}\n`));
    assert.deepEqual((await page.locator('#traceReviewLabel').textContent()).split('\n').slice(1), ['Forward .ab1: base 15 (A, Q8)', 'Reverse .ab1: base 354 (C, Q61)', 'Blue outlines mark the selected bases.']);
    assert.equal(await page.locator('#traceReviewLabel').evaluate(el => getComputedStyle(el).whiteSpace), 'pre-line');
    assert.match(await page.locator('#traceCanvasF').getAttribute('aria-label'), /original read base 15/);
    assert.match(await page.locator('#traceCanvasR').getAttribute('aria-label'), /original read base 354/);
    assert.equal(await page.locator('#tracePeakDetail').isVisible(), false);
    await page.locator('#traceSection').screenshot({ path: '/tmp/sanger-conflict-traces.png' });
    await page.getByRole('button', { name: 'Back to result' }).click();
    assert.equal(await page.locator(`#${id} .conflict-base[data-conflict-index="1"]`).evaluate(el => el === document.activeElement), true);
  }
  await page.locator('#primerTrim .conflict-base[data-conflict-index="1"]').click();
  await page.getByRole('button', { name: 'Reset view' }).click();
  assert.equal(await page.locator('#traceReview').isVisible(), false);
  assert.equal(await page.locator('#traceCanvasF').getAttribute('aria-label'), 'Forward chromatogram');
  await page.locator('#mottCutoff').fill('0.2');
  assert.equal(await page.locator('#traceReview').isVisible(), false);
  assert.equal(await page.locator('#primerTrim .conflict-base').first().isDisabled(), true);
}));

test('local Flask flags missing peak locations while keeping sequence export', { skip: !process.env.SANGER_INTEGRATION }, () => withPage(async page => {
  await demo(page);
  const buffer = await readFile(new URL('../../public/demo/fwd_control.ab1', import.meta.url));
  const count = buffer.readUInt32BE(18), start = buffer.readUInt32BE(26);
  for (let i = 0; i < count; i++) {
    const offset = start + 28 * i;
    if (buffer.toString('ascii', offset, offset + 4) === 'PLOC') buffer.write('NOPL', offset, 4, 'ascii');
  }
  await page.locator('#fileF').setInputFiles({ name: 'without-locations.ab1', mimeType: 'application/octet-stream', buffer });
  await page.waitForFunction(() => document.querySelector('#traceMeta').textContent.includes('Exact trace links are unavailable'));
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'Analysis complete.');
  assert.match(await page.locator('#sharedPeaks').textContent(), /Forward: secondary peaks could not be screened/);
  assert.equal(await page.locator('.download-fasta-btn[data-target="strict"]').isEnabled(), true);
}));

test('BLASTn and BLASTx open a prefilled NCBI form with the selected FASTA', () => withPage(async page => {
  await page.addInitScript(() => {
    Object.defineProperty(navigator, 'clipboard', { configurable: true, value: { writeText: async () => { window.clipboardUsed = true; } } });
  });
  await assemble(page);
  assert.equal(await page.getByRole('button', { name: 'NCBI BLASTx' }).count(), 1);
  const nucleotide = await openBlastQuery(page, page.getByRole('button', { name: 'NCBI BLASTn' }));
  assert.equal(nucleotide.get('PROGRAM'), 'blastn');
  assert.equal(nucleotide.get('QUERY').replaceAll('\r\n', '\n'), `>demo_consensus\n${sequence}\n`);
  await page.getByRole('tab', { name: 'Full merge', exact: true }).click();
  const translated = await openBlastQuery(page, page.getByRole('button', { name: 'NCBI BLASTx' }));
  assert.equal(translated.get('PROGRAM'), 'blastx');
  assert.equal(translated.get('QUERY').replaceAll('\r\n', '\n'), `>demo_full\n${sequence}\n`);
  assert.equal(await page.evaluate(() => window.clipboardUsed), undefined);
}));

test('local Flask: each N in the Full Merge FASTA opens the original read position', { skip: !process.env.SANGER_INTEGRATION }, () => withPage(async page => {
  await demo(page);
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'Analysis complete.');
  await page.getByRole('tab', { name: 'Full merge', exact: true }).click();
  const uncalled = page.locator('#full .uncalled-base');
  assert.equal(await uncalled.count(), 3);
  for (const [index, [rawPosition, call]] of [[386, 'G, Q14'], [385, 'T, Q16'], [384, 'A, Q15']].entries()) {
    const base = uncalled.nth(index);
    await base.click();
    const review = await page.locator('#traceReviewLabel').textContent();
    assert.equal(review, `Full merge: consensus base ${12 + index} (N)\nForward read: not covered\nReverse .ab1: base ${rawPosition} (${call})\nBlue outlines mark the selected bases.`);
    await page.getByRole('button', { name: 'Back to result' }).click();
    assert.equal(await base.evaluate(el => el === document.activeElement), true);
  }
  const fasta = await download(page, page.locator('.download-fasta-btn[data-target="full"]'));
  assert.match(fasta.text, /^>Consensus\nTCCTGGAGGAANNNATAGTGAAGCC/);
  const fullSequence = fasta.text.trimEnd().split('\n').slice(1).join('');
  await page.setViewportSize({ width: 390, height: 844 });
  await page.locator('#consensusEditor summary').click();
  const position = page.getByLabel('FASTA position');
  const marker = page.locator('#full .fasta-selected-base');
  await position.fill('61');
  assert.equal(await marker.textContent(), fullSequence[60]);
  assert.equal(await marker.getAttribute('data-fasta-position'), '61');
  await position.fill(String(fullSequence.length));
  assert.equal(await marker.textContent(), fullSequence.at(-1));
  assert.equal(await marker.evaluate(el => {
    const glyph = el.getBoundingClientRect();
    const bounds = el.closest('pre').getBoundingClientRect();
    return glyph.top >= bounds.top && glyph.bottom <= bounds.bottom;
  }), true);
  await position.fill('12');
  assert.equal(await marker.textContent(), 'N');
  assert.equal(await page.locator('#editBaseEvidence').textContent(), 'Automatic base: N. Forward read: not covered. Reverse read: G, Q14.');
  assert.equal(await page.locator('#full .uncalled-base .fasta-selected-base').count(), 1);
  await page.getByLabel('Use base').selectOption('A');
  await page.getByRole('button', { name: 'Apply base', exact: true }).click();
  await page.getByRole('button', { name: 'Review edited base 12', exact: true }).click();
  assert.match(await page.locator('#traceReviewLabel').textContent(), /consensus base 12 \(A\)\nForward read: not covered\nReverse .ab1: base 386 \(G, Q14\)/);
  await page.getByRole('button', { name: 'Back to result' }).click();
  await page.getByRole('button', { name: 'Restore base', exact: true }).click();
  await page.locator('#qPhred').fill('21');
  assert.equal(await uncalled.first().isDisabled(), true);
  assert.equal(await marker.count(), 0);
}));


test('stalled demo requests time out and unlock the form', () => withPage(async page => {
  await page.clock.install();
  await page.route('**/demo/fwd_control.ab1', () => {});
  await page.goto(`${origin}/sangeranalyst/`);
  await page.getByRole('button', { name: 'Try demo data' }).click();
  assert.equal(await page.locator('#fileF').isDisabled(), true);
  await page.clock.fastForward(61000);
  await status(page, 'Demo files took longer than 60 seconds');
  assert.equal(await page.locator('#fileF').isEnabled(), true);
  assert.equal(await page.getByRole('button', { name: 'Try demo data' }).isEnabled(), true);
}));

test('malformed demo primer preserves the current files and fresh results', () => withPage(async page => {
  await assemble(page);
  await page.locator('#fileF').setInputFiles({
    name: 'original_F.ab1', mimeType: 'application/octet-stream',
    buffer: await readFile(new URL('../../public/demo/fwd_control.ab1', import.meta.url)),
  });
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'Analysis complete.');
  const currentSequence = await page.locator('#strict').textContent();
  const traces = await page.locator('#traceMeta').textContent();
  await page.route('**/demo/primer_rev.fasta', route => route.fulfill({ body: '>bad\nATGC1\n' }));
  await page.getByRole('button', { name: 'Try demo data' }).click();
  await status(page, 'Could not load demo files');
  assert.equal(await page.locator('#fileF').evaluate(input => input.files[0].name), 'original_F.ab1');
  assert.equal(await page.locator('#strict').textContent(), currentSequence);
  assert.equal(await page.locator('#traceMeta').textContent(), traces);
  assert.equal(await page.locator('#staleResultNotice').isVisible(), false);
  assert.equal(await page.locator('.download-fasta-btn[data-target="strict"]').isEnabled(), true);
}));

test('primer fallback is visible beside the final sequence while successful coordinates stay out of view', () => withPage(async page => {
  await assemble(page, {
    ...fixture,
    outputs: { ...fixture.outputs, primer_trim: report.replace(sequence, sequence.slice(0, -4)) + '# Forward primer not found; using fallback.\n' },
    analysis: { primer_outcomes: {
      forward: { status: 'fallback', message: 'No forward primer anchor; full sequence retained.' },
      reverse: { status: 'matched', message: 'Reverse primer matched.' },
    } },
  });
  await page.getByRole('tab', { name: 'Primer trimmed', exact: true }).click();
  assert.equal(await page.locator('#primerOutcome').isVisible(), true);
  assert.match(await page.locator('#primerOutcome').textContent(), /Only the reverse primer was used. The forward primer had no single usable match./);
  assert.equal(await page.locator('#primerTrimReport').isVisible(), true);
}));

test('primer trimming shows only the site used by the analysis', () => withPage(async page => {
  const primerReport = `>trimmed\n${sequence.slice(4)}\n\n# Forward primer anchored span [1 - 4].\n`;
  await assemble(page, {
    ...fixture,
    outputs: { ...fixture.outputs, primer_trim: primerReport },
    summary: { overlap_passed: true, alignment: {
      schema_version: 1, forward: sequence, reverse: sequence, overlap_span: [0, sequence.length],
      outputs: { consensus_full: { span: [0, sequence.length] }, consensus_strict: { span: [0, sequence.length] },
        primer_trim: { span: [4, sequence.length] } },
      primer_sites: { forward: [0, 4] },
      primer_candidates: { forward: [{ span: [0, 4], score: 8 }, { span: [8, 12], score: 8 }] },
    } },
  });
  await page.getByRole('tab', { name: 'Primer trimmed' }).click();
  const map = page.locator('#primerBindingResults');
  assert.ok(await map.evaluate(el => document.getElementById('primerTrim').compareDocumentPosition(el) & Node.DOCUMENT_POSITION_FOLLOWING));
  const sites = map.locator('.primer-map-row:has(.primer-map-segment.primer-binding)');
  assert.deepEqual(await sites.allTextContents(), ['Primer F →1–4']);
  assert.equal(await map.getByRole('button').count(), 0);
  assert.match(await page.locator('#primerTrimReport').textContent(), /^forward\s+5 /m);
  const fasta = await download(page, page.locator('.download-fasta-btn[data-target="primerTrim"]'));
  assert.equal(fasta.text, `>trimmed\n${sequence.slice(4)}\n`);
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth), true);
}, { width: 390, height: 844 }));

test('repeated copy restores its original label', () => withPage(async page => {
  await page.clock.install();
  await page.addInitScript(() => Object.defineProperty(navigator, 'clipboard', { configurable: true, value: { writeText: () => Promise.resolve() } }));
  await assemble(page);
  const button = page.locator('.copy-fasta-btn[data-target="strict"]');
  await button.click();
  await page.waitForFunction(() => document.querySelector('.copy-fasta-btn[data-target="strict"]').textContent === 'Copied!');
  await button.click();
  await page.clock.fastForward(1300);
  assert.match(await button.textContent(), /Copy FASTA/);
  assert.doesNotMatch(await button.textContent(), /Copied!/);
}));


test('primer-trimmed FASTA shows only the retained read alignment', () => withPage(async page => {
  const primerReport = ">trimmed\nACGTRYSWACGT\n\n# Forward primer anchored span [2 - 25], trimmed 5' ---> [25].\n# Reverse primer anchored span [408 - 428], trimmed [408] ---> 3' side.\n\nconsensus        1 ACGT 4\n                  ||||\nprimer_f         1 ACGT 4";
  await assemble(page, {
    ...fixture, warnings: [], outputs: { ...fixture.outputs, primer_trim: primerReport },
    analysis: { primer_outcomes: {
      forward: { status: 'matched', message: 'Forward primer anchored span [2 - 25], trimmed 5′.' },
      reverse: { status: 'matched', message: 'Reverse primer anchored span [408 - 428].' },
    } },
  });
  await page.getByRole('tab', { name: 'Primer trimmed', exact: true }).click();
  assert.equal(await page.locator('#primerTrim').isVisible(), true);
  assert.equal(await page.locator('#primerOutcome').isVisible(), false);
  assert.doesNotMatch(await page.locator('#results').textContent(), /anchored span/);
  assert.match(await page.locator('#primerTrimReport').textContent(), /forward\s+5 ACGTACGTACGT 16/);
  assert.doesNotMatch(await page.locator('#primerTrimReport').textContent(), /forward\s+1 /);
  assert.match(await page.locator('#primerTrimReadAlignment > .coordinate-note').textContent(), /Only the retained sequence/);
  const fasta = await download(page, page.locator('.download-fasta-btn[data-target="primerTrim"]'));
  assert.equal(fasta.text, '>trimmed\nACGTRYSWACGT\n');
  const raw = await download(page, page.locator('.download-btn[data-target="primerTrim"]'));
  assert.equal(raw.text, primerReport);
}));

test('primer binding sites show server alignments and retained coordinates on mobile', () => withPage(async page => {
  const primerReport = `>trimmed
TTGCAAGCTTAGGC

# Forward primer anchored span [1 - 4], trimmed 5' ---> [4].
# Reverse primer anchored span [19 - 22], trimmed [19] ---> 3' side.
# Primer Forward Alignment
consensus       1 ACGT    4
                  || |
primer_f        1 AC-T    3
# Primer Reverse Alignment (using Reverse Complement of primer)
consensus       1 TGCA    4
                  ||||
primer_r_rc     1 TGCA    4
`;
  await assemble(page, { ...fixture, warnings: [], outputs: {
    ...fixture.outputs, consensus_full: '>full\nACGTTTGCAAGCTTAGGCTGCA\n\nforward 1 --GTTTGCAAGCTTAGGCTGCA 20\n            ||||||||||||||||||\nreverse_rc 1 ACGTTTGCAAGCTTAGGCT--- 19\n', primer_trim: primerReport,
  } });
  await page.getByRole('tab', { name: 'Primer trimmed', exact: true }).click();
  assert.equal(await page.getByRole('heading', { name: 'Primer binding sites' }).isVisible(), true);
  assert.match(await page.locator('#primerBindingResults .primer-map').textContent(), /Consensus5–18/);
  assert.deepEqual(await page.locator('#primerBindingResults .primer-map-row').allTextContents(), [
    'Forward →3–22', 'Primer R ←19–22', 'Reverse ←1–19', 'Primer F →1–4', 'Consensus5–18',
  ]);
  assert.equal(await page.locator('#primerBindingResults .map-excluded').count(), 2);
  assert.equal(await page.locator('#primerBindingResults .map-selected').evaluate(el => getComputedStyle(el).borderLeftColor), 'rgb(189, 48, 56)');
  assert.equal(await page.locator('#primerBindingResults .primer-map-axis').textContent(), '22 bp');
  assert.equal(await page.locator('#primerBindingResults .primer-map-axis').evaluate(el => getComputedStyle(el, '::before').borderTopStyle), 'solid');
  const bindings = page.getByRole('region', { name: 'Primer binding sites', exact: true });
  assert.match(await bindings.textContent(), /Full merge\s+19 TGCA 22/);
  assert.equal(await page.getByLabel('Forward primer alignment', { exact: true }).locator('.aln-gap').count(), 2);
  const box = await page.locator('#primerBindingResults .primer-map').boundingBox();
  assert.ok(box.x >= 0 && box.x + box.width <= 390);
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), true);
  await bindings.scrollIntoViewIfNeeded();
  await page.screenshot({ path: '/tmp/sanger-primer-bindings-mobile.png' });
  await page.setViewportSize({ width: 1280, height: 900 });
  await bindings.scrollIntoViewIfNeeded();
  await page.screenshot({ path: '/tmp/sanger-primer-bindings-desktop.png' });
  const fasta = await download(page, page.locator('.download-fasta-btn[data-target="primerTrim"]'));
  assert.equal(fasta.text, '>trimmed\nTTGCAAGCTTAGGC\n');
  const raw = await download(page, page.locator('.download-btn[data-target="primerTrim"]'));
  assert.equal(raw.text, primerReport);
}, { width: 390, height: 844 }));

test('full merge shows read spans and overlap without changing the base alignment', () => withPage(async page => {
  await assemble(page);
  await page.getByRole('tab', { name: 'Full merge', exact: true }).click();
  assert.match(await page.locator('#fullReadCoverage').textContent(), /Forward →1–20Reverse ←1–20Consensus1–2020 bp/);
  assert.equal(await page.locator('#fullReport').textContent(), alignment);
  assert.equal(await page.locator('#fullReadCoverage .map-selected').count(), 1);
  assert.equal(await page.locator('#fullReadCoverage .map-excluded').count(), 0);
  assert.ok(await page.locator('#fullReadCoverage .map-site.map-mixed').count() > 0);
  const contrast = await page.locator('#fullReadCoverage .map-site.map-mixed').first().evaluate(el => {
    const luminance = color => {
      const channels = color.match(/\d+/g).slice(0, 3).map(value => Number(value) / 255)
        .map(value => value <= 0.04045 ? value / 12.92 : ((value + 0.055) / 1.055) ** 2.4);
      return channels.reduce((sum, value, index) => sum + value * [0.2126, 0.7152, 0.0722][index], 0);
    };
    const marker = luminance(getComputedStyle(el).backgroundColor);
    const bar = luminance(getComputedStyle(el.parentElement.querySelector('.primer-map-segment')).backgroundColor);
    return (Math.max(marker, bar) + 0.05) / (Math.min(marker, bar) + 0.05);
  });
  assert.ok(contrast >= 3, `Mixed-base marker contrast was ${contrast}`);
  assert.equal(await page.locator('#fullReadCoverage .primer-map-axis').evaluate(el => getComputedStyle(el, '::before').borderTopStyle), 'solid');
  await page.locator('#fullReadCoverage').scrollIntoViewIfNeeded();
  await page.screenshot({ path: '/tmp/sanger-full-merge-coverage.png' });
}, { width: 390, height: 844 }));

test('high-confidence map brackets the retained overlap and clears boundaries for empty consensus', () => withPage(async page => {
  const full = '>full\nTTACGTACG\n\nforward 1 --ACG-ACG 6\n            ||. |||\nreverse_rc 1 TTACATACG 9\n';
  await assemble(page, { ...fixture, outputs: { consensus_full: full, consensus_strict: '>strict\nACGTACG\n' } });
  assert.match(await page.locator('#strictReadCoverage').textContent(), /Consensus3–9/);
  assert.equal(await page.locator('#strictReadCoverage .map-selected').count(), 1);
  assert.equal(await page.locator('#strictReadCoverage .map-excluded').count(), 1);
  const mapRows = page.locator('#strictReadCoverage .primer-map-row');
  assert.equal(await mapRows.nth(0).locator('.map-site.map-gap').count(), 1);
  assert.equal(await mapRows.nth(1).locator('.map-site.map-gap').count(), 0);
  assert.equal(await mapRows.nth(2).locator('.map-site.map-gap').count(), 0);
  assert.equal(await mapRows.nth(0).locator('.map-site.map-gap').evaluate(el => getComputedStyle(el).backgroundColor), 'rgb(255, 255, 255)');
  assert.equal(await page.locator('#strictReadCoverage .map-excluded').evaluate(el => getComputedStyle(el).backgroundColor), 'rgba(214, 219, 226, 0.12)');
  assert.doesNotMatch(await page.locator('#strictReadCoverage').textContent(), /Vertical lines mark/);
  assert.equal(await page.locator('#strictReadCoverage .map-selected').evaluate(el => getComputedStyle(el).borderLeftStyle), 'solid');
  await page.locator('#strictReadCoverage').scrollIntoViewIfNeeded();
  await page.screenshot({ path: '/tmp/sanger-high-confidence-coverage.png' });
  await page.unroute(api);
  await page.route(api, route => route.fulfill({ json: { ...fixture, outputs: { consensus_full: full, consensus_strict: '>strict\n\n' } }, headers: { 'access-control-allow-origin': '*' } }));
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'Analysis complete.');
  assert.equal(await page.locator('#strictReadCoverage .map-selected').count(), 0);
  assert.match(await page.locator('#strictReadCoverage').textContent(), /No high-confidence region was retained/);
}, { width: 390, height: 844 }));

test('missing server alignment is explained without inventing a local preview', () => withPage(async page => {
  await assemble(page, { outputs: { consensus_strict: `>sequence\n${sequence}\n`, consensus_full: '' }, warnings: [] });
  assert.match(await page.locator('#strictReport').textContent(), /No read alignment was returned/);
  assert.equal(await page.locator('#strictAlignmentStats').textContent(), '');
  assert.equal(await page.locator('#traceSection').isVisible(), true);
}));

test('invalid primer stays visible and receives focus after validation', () => withPage(async page => {
  await demo(page);
  await page.locator('#primerF-text').fill('ACGT1');
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'Forward primer:');
  assert.equal(await page.locator('#primerF-text').evaluate(el => document.activeElement === el), true);
  assert.equal(await page.locator('#analyzeBtn').isEnabled(), true);
}));


test('a missing primer at one end keeps its fallback trimming warning visible', () => withPage(async page => {
  const singlePrimer = {
    ...fixture,
    summary: { ...fixture.summary, overlap_passed: true },
    outputs: { ...fixture.outputs, primer_trim: '>trimmed\nACGTACGTACGT\n\n# Forward primer anchored span [2 - 25].\n# No reverse primer file / empty, falling back to consensus strict trim.\n' },
    analysis: { primer_outcomes: {
      forward: { status: 'matched', message: 'Forward primer anchored span [2 - 25].' },
      reverse: { status: 'omitted', message: 'Reverse primer not supplied.' },
    } },
  };
  await page.route(api, route => route.fulfill({ json: singlePrimer, headers: { 'access-control-allow-origin': '*' } }));
  await demo(page);
  await page.getByRole('button', { name: 'Clear Reverse primer', exact: true }).click();
  await page.getByRole('button', { name: 'Analyze', exact: true }).click();
  await status(page, 'Analysis complete.');
  await page.getByRole('tab', { name: 'Primer trimmed' }).click();
  assert.equal(await page.locator('#primerOutcome').isVisible(), true);
  assert.match(await page.locator('#primerOutcome').textContent(), /Only the forward primer was used. The other end follows the read overlap./);
  assert.doesNotMatch(await page.locator('#results').textContent(), /anchored span/);
}));


test('output tabs isolate panels, support keyboard navigation and hide unavailable primer results', () => withPage(async page => {
  await assemble(page);
  const strict = page.getByRole('tab', { name: 'High confidence', exact: true });
  const full = page.getByRole('tab', { name: 'Full merge', exact: true });
  assert.equal(await strict.getAttribute('aria-selected'), 'true');
  assert.equal(await page.getByRole('tabpanel').count(), 1);
  assert.equal(await page.getByRole('tab', { name: 'Primer trimmed', exact: true }).count(), 0);
  await strict.focus();
  await page.keyboard.press('ArrowRight');
  assert.equal(await full.getAttribute('aria-selected'), 'true');
  assert.equal(await full.evaluate(el => document.activeElement === el), true);
  assert.equal(await page.locator('#full').isVisible(), true);
  assert.equal(await page.locator('#strict').isVisible(), false);
  await page.keyboard.press('ArrowRight');
  assert.equal(await strict.getAttribute('aria-selected'), 'true');
  await page.keyboard.press('End');
  assert.equal(await full.getAttribute('aria-selected'), 'true');
  await page.keyboard.press('Home');
  assert.equal(await strict.getAttribute('aria-selected'), 'true');
  await page.locator('#secPeak').fill('50');
  assert.equal(await page.locator('#staleResultNotice').isVisible(), true);
  await full.click();
  assert.equal(await page.locator('.download-fasta-btn[data-target="full"]').isDisabled(), true);
}));

const secondaryReport = `
# ==== Significant secondary peaks in Forward Chromatogram:
#
# F.ab1_pos    Position  Primary_base  Sec_base  Peak_size(%)
# 31           9         A             G         41
#
#=======================================

# ==== Significant secondary peaks in Reverse Chromatogram:
# Note: R.ab1_pos refers to the Reverse Complement of Reverse .ab1 read position
#
# R.ab1_pos    Position  Primary_base  Sec_base  Peak_size(%)
# 28           9         G             A         37
#
#=======================================
`;

test('secondary-peak table follows each output consensus coordinate system', () => withPage(async page => {
  await assemble(page, {
    outputs: {
      consensus_strict: report + secondaryReport,
      consensus_full: fullReport + secondaryReport.replaceAll('9         ', '29        '),
      primer_trim: '>trimmed\nACGTRYSWACGT\n' + secondaryReport.replaceAll('9         ', '5         '),
    }, warnings: [],
  });
  assert.equal(await page.locator('#sharedPeaks tbody tr').count(), 2);
  assert.match(await page.locator('#sharedPeaks').textContent(), /41%/);
  assert.equal(await page.locator('[role="tabpanel"] .peak-section').count(), 0);
  assert.equal(await page.locator('.shared-peaks').count(), 1);
  assert.equal(await page.locator('#sharedPeaks tbody tr').first().locator('td').nth(1).textContent(), '9');
  assert.match(await page.locator('#peakThreshold').textContent(), /33%/);
  await page.getByRole('tab', { name: 'Full merge', exact: true }).click();
  assert.equal(await page.locator('#sharedPeaks tbody tr').first().locator('td').nth(1).textContent(), '29');
  await page.getByRole('tab', { name: 'Primer trimmed', exact: true }).click();
  assert.equal(await page.locator('#sharedPeaks tbody tr').first().locator('td').nth(1).textContent(), '5');
  assert.equal(await page.locator('#sharedPeaks tbody tr').first().locator('td').first().textContent(), '31');
  assert.equal(await page.getByRole('tabpanel').count(), 1);
  const raw = await download(page, page.locator('.download-btn[data-target="primerTrim"]'));
  assert.match(raw.text, /Significant secondary peaks/);
  assert.equal(await page.locator('#sharedPeaks .peak-table-wrap').evaluate(el => el.scrollWidth <= el.clientWidth), true);
  await page.locator('#results').screenshot({ path: '/tmp/sanger-tabbed-results.png', style: 'astro-dev-toolbar { display: none; }' });
  await page.setViewportSize({ width: 390, height: 844 });
  await page.getByRole('tab', { name: 'Primer trimmed', exact: true }).click();
  assert.equal(await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth), true);
  assert.equal(await page.locator('#sharedPeaks tbody tr').count(), 2);
  assert.equal(await page.locator('.result-tabs').evaluate(el => el.scrollWidth <= el.clientWidth), true);
  await page.locator('#results').screenshot({ path: '/tmp/sanger-tabbed-mobile.png', style: 'astro-dev-toolbar { display: none; }' });
}));

test('complete, partial, unavailable and missing peak reports stay distinct across tabs', () => withPage(async page => {
  const partial = '# Secondary-peak screening partial for "Forward Chromatogram": 8 of 19 read bases screened. No significant secondary peaks in the screened bases.';
  const unavailable = '# Secondary-peak screening unavailable for "Reverse Chromatogram" in this output.';
  await assemble(page, {
    outputs: {
      consensus_strict: report + '# No significant secondary peak in "Forward Chromatogram"\n# No significant secondary peak in "Reverse Chromatogram"',
      consensus_full: fullReport + partial + '\n' + unavailable,
    },
    warnings: [],
  });
  assert.match(await page.locator('#sharedPeaks').textContent(), /Forward: no significant/);
  assert.match(await page.locator('#sharedPeaks').textContent(), /Reverse: no significant/);
  await page.getByRole('tab', { name: 'Full merge', exact: true }).click();
  assert.match(await page.locator('#sharedPeaks').textContent(), /Forward: screened 8 of 19 read bases.*No significant secondary peaks in the screened bases/);
  assert.match(await page.locator('#sharedPeaks').textContent(), /Reverse: secondary peaks could not be screened/);
  assert.equal(await page.locator('.download-fasta-btn[data-target="full"]').isEnabled(), true);
  const raw = await download(page, page.locator('.download-btn[data-target="full"]'));
  assert.ok(raw.text.includes(partial));
  await assemble(page);
  assert.match(await page.locator('#sharedPeaks').textContent(), /were not included/);
}));


test('IUPAC information opens beside the input settings and result highlights have no underlines', () => withPage(async page => {
  await assemble(page);
  assert.equal(await page.locator('#results .base-code-key').count(), 0);
  assert.equal(await page.locator('#peakHeading').textContent(), 'Secondary-peak detection');
  const button = page.getByRole('button', { name: 'IUPAC ambiguity codes', exact: true });
  await button.click();
  assert.equal(await button.textContent(), 'IUPAC ambiguity codes');
  assert.equal(await button.evaluate(el => getComputedStyle(el).textDecorationLine), 'none');
  assert.equal(await button.getAttribute('aria-expanded'), 'true');
  assert.equal(await page.locator('#iupac_tooltip').isVisible(), true);
  assert.match(await page.locator('#iupac_tooltip').textContent(), /A or G/);
  await button.focus();
  await button.press('Enter');
  assert.equal(await page.locator('#iupac_tooltip').isVisible(), false);
  const decorations = await page.locator('#strictReport .aln-mismatch, #strict .amb').evaluateAll(items => items.map(el => getComputedStyle(el).textDecorationLine));
  assert.ok(decorations.length > 0);
  assert.ok(decorations.every(value => value === 'none'));
  await page.locator('#results').screenshot({ path: '/tmp/sanger-column-highlights.png', style: 'astro-dev-toolbar { display: none; }' });
  await page.setViewportSize({ width: 390, height: 844 });
  await button.scrollIntoViewIfNeeded();
  await page.evaluate(() => new Promise(resolve => requestAnimationFrame(resolve)));
  await button.click();
  const popup = await page.locator('#iupac_tooltip').boundingBox();
  assert.ok(popup.x >= 0 && popup.x + popup.width <= 390);
  assert.ok(popup.y >= 0 && popup.y + popup.height <= 844);
}));

test('server peak candidates remain cached and refilter when settings change', () => withPage(async page => {
  let calls = 0;
  await page.route(api, route => { calls++; return route.fulfill({json: fixture, headers:{'access-control-allow-origin':'*'}}); });
  await demo(page);
  assert.equal(await page.locator('#tracePeakInspector').isVisible(), false);
  await page.getByRole('button', {name:'Analyze',exact:true}).click();
  await status(page, 'Analysis complete.');
  assert.equal(await page.locator('#tracePeakSelect option').count(), 2);
  await page.locator('#secPeak').fill('100');
  assert.equal(await page.locator('#tracePeakInspector').isVisible(), false);
  await page.locator('#secPeak').fill('33');
  assert.equal(await page.locator('#tracePeakSelect option').count(), 2);
  await page.locator('#mottCutoff').fill('1');
  assert.equal(await page.locator('#tracePeakSelect option').count(), 4);
  assert.equal(calls, 1);
  assert.equal(await page.locator('#staleResultNotice').isVisible(), true);
  await page.locator('#fileR').setInputFiles([]);
  assert.equal(await page.locator('#tracePeakInspector').isVisible(), false);
}));
