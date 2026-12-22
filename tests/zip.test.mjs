import test from 'node:test';
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { mkdtemp, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { crc32, createZip } from '../src/scripts/zip.js';

test('CRC-32 matches the published check value', () => {
  assert.equal(crc32(new TextEncoder().encode('123456789')), 0xCBF43926);
  assert.equal(crc32(new Uint8Array()), 0);
});

test('an independent ZIP reader extracts every stored file with its name and time', async () => {
  const directory = await mkdtemp(join(tmpdir(), 'sanger-zip-'));
  try {
    const path = join(directory, 'batch.zip');
    const binary = Uint8Array.from({ length: 70_000 }, (_, i) => (i * 31) % 256);
    await writeFile(path, createZip([
      { path: 'summary.tsv', data: 'sample\tstatus\nMuestra ñ\tassembled\n' },
      { path: 'samples/Muestra_ñ_试样/reads.fasta', data: '>a\nACGT\n' },
      { path: 'empty.txt', data: '' },
      { path: 'binary.dat', data: binary },
    ], new Date(2026, 11, 23, 5, 6, 8)));
    const script = `
import json, sys, zipfile, zlib
with zipfile.ZipFile(sys.argv[1]) as archive:
    print(json.dumps({"bad": archive.testzip(), "files": [
        [i.filename, i.file_size, i.compress_type, list(i.date_time), zlib.crc32(archive.read(i))] for i in archive.infolist()],
        "text": archive.read("summary.tsv").decode()}))`;
    const read = JSON.parse(execFileSync('python3', ['-I', '-c', script, path], { encoding: 'utf8' }));
    assert.equal(read.bad, null);
    assert.equal(read.text, 'sample\tstatus\nMuestra ñ\tassembled\n');
    assert.deepEqual(read.files.map(([name, size]) => [name, size]), [
      ['summary.tsv', 35], ['samples/Muestra_ñ_试样/reads.fasta', 8], ['empty.txt', 0], ['binary.dat', 70_000],
    ]);
    assert.ok(read.files.every(([, , method, time]) => method === 0 && time.join() === '2026,12,23,5,6,8'));
    assert.equal(read.files[3][4], crc32(binary));
  } finally {
    await rm(directory, { recursive: true });
  }
});

test('colliding or unsafe entry names are refused', () => {
  for (const paths of [['a.txt', 'A.txt'], ['/a.txt'], ['../a.txt'], ['a/../b.txt'], ['a//b.txt'], ['a\\b.txt'], ['a/'], ['']]) {
    assert.throws(() => createZip(paths.map(path => ({ path, data: '' }))), /Invalid ZIP entry/, paths.join());
  }
  assert.doesNotThrow(() => createZip([{ path: '.hidden/..name/file..txt', data: '' }]));
});
