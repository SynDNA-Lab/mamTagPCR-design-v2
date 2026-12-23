#!/usr/bin/env node
// Look transcripts up in a flanks/ directory exactly as the page does (range reads), reading the
// files from disk and counting bytes. One id per line on stdin; one JSON answer per line.
//
//   printf 'ENST00000284320\n' | node tools/lookup.mjs static/flanks
import { createInterface } from 'node:readline';
import { open, readFile } from 'node:fs/promises';
import { join } from 'node:path';

import { Flanks } from '../static/core/flanks.js';

const dir = process.argv[2] || 'static/flanks';
const stats = { calls: 0, bytes: 0 };
const readRange = async (url, start, end) => {
  const fh = await open(join(dir, url.split('/').pop()), 'r');
  try {
    const buf = Buffer.alloc(end - start + 1);
    const { bytesRead } = await fh.read(buf, 0, buf.length, start);
    stats.calls += 1; stats.bytes += bytesRead;
    return new Uint8Array(buf.buffer, buf.byteOffset, bytesRead);
  } finally { await fh.close(); }
};
const flanks = new Flanks('flanks/', { readRange, readJson: async (u) => JSON.parse(await readFile(join(dir, u.split('/').pop()), 'utf8')) });
await flanks.init();

for await (const line of createInterface({ input: process.stdin, crlfDelay: Infinity })) {
  if (!line.trim()) continue;
  const before = { ...stats };
  let out;
  try { out = { ok: await flanks.lookup(line.trim()) }; } catch (e) { out = { error: { name: e.name, message: e.message } }; }
  out.reads = { calls: stats.calls - before.calls, bytes: stats.bytes - before.bytes };
  process.stdout.write(JSON.stringify(out) + '\n');
}
