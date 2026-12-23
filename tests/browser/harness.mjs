// Shared setup for browser tests: the development server, one browser, and page helpers.
import { after, before } from 'node:test';
import assert from 'node:assert/strict';
import { spawn } from 'node:child_process';
import { readFile } from 'node:fs/promises';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { chromium } from 'playwright-core';

// Another port runs the tests beside a development server that shows a different checkout.
// The local API accepts 4321 and 8080.
const port = process.env.SANGER_TEST_PORT || '4321';
export const origin = `http://127.0.0.1:${port}`;
export const api = 'http://127.0.0.1:8000/process';
const page = `${origin}/sangeranalyst/`;
let server, browser;

const responds = timeout => fetch(page, { signal: AbortSignal.timeout(timeout) }).then(response => response.ok, () => false);

before(async () => {
  if (!await responds(1000)) {
    const astro = fileURLToPath(new URL('../../node_modules/astro/', import.meta.url));
    const { bin } = JSON.parse(await readFile(join(astro, 'package.json'), 'utf8'));
    server = spawn(process.execPath, [join(astro, bin.astro), 'dev', '--host', '127.0.0.1', '--port', port], { stdio: 'pipe', env: { ...process.env, ASTRO_TELEMETRY_DISABLED: '1' } });
    let output = '';
    for (const stream of [server.stdout, server.stderr]) stream.on('data', chunk => { output += chunk; });
    // The first request also builds the page, which takes a while on a busy machine.
    const deadline = Date.now() + 90_000;
    while (!await responds(30_000)) {
      if (server.exitCode !== null || Date.now() > deadline) throw new Error(`Astro did not start: ${output}`);
      await new Promise(resolve => setTimeout(resolve, 200));
    }
  }
  const executablePath = process.env.PLAYWRIGHT_CHROME_PATH;
  browser = await chromium.launch({ headless: true, ...(executablePath && { executablePath }) });
  console.log(`Browser: Chromium ${browser.version()}`);
});
after(async () => { await browser?.close(); server?.kill('SIGTERM'); });

// Open the app in a clean context and fail on any uncaught page error.
export async function withPage(run, viewport, { open = true } = {}) {
  const context = await browser.newContext({ viewport });
  const tab = await context.newPage();
  const errors = [];
  tab.on('pageerror', error => errors.push(error.message));
  try {
    if (open) await tab.goto(page);
    await run(tab);
    assert.deepEqual(errors, []);
  } finally {
    await context.close();
  }
}

export async function download(tab, button) {
  const [file] = await Promise.all([tab.waitForEvent('download'), button.click()]);
  return { name: file.suggestedFilename(), path: await file.path() };
}
