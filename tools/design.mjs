#!/usr/bin/env node
// Command-line access to the design core: one JSON request per line on stdin, one JSON answer
// per line on stdout ({"ok": ...} or {"error": {name, message}}). This is how the pytest gate,
// the divergence registry and scripts drive exactly the code the page runs.
//
//   echo '{"op":"design","body":{"target":"...","genename":"X"}}' | node tools/design.mjs
//   op: design | raw | records | csv | xlsx | attribute | rank | search | seq | data
import { createInterface } from 'node:readline';
import { readFile } from 'node:fs/promises';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

import * as api from '../static/core/api.js';
import { attribute } from '../static/core/attribution.js';
import { loadData } from '../static/core/data.js';
import { rank } from '../static/core/crrna.js';
import { search } from '../static/core/pam.js';
import * as seq from '../static/core/sequence.js';

const root = join(dirname(fileURLToPath(import.meta.url)), '..', 'static', 'data');
const data = await loadData(async (f) => JSON.parse(await readFile(join(root, f), 'utf8')));

async function handle({ op, body, fmt, args }) {
  switch (op) {
    case 'design': return api.designJson(body, data);
    case 'raw': return api.runDesign(body, data); // rows with their hit, penalty, attribution objects
    case 'records': return api.records(body, data);
    case 'csv': return (await api.exportFile(body, 'csv', data)).text;
    case 'xlsx': return Buffer.from((await api.exportFile(body, 'xlsx', data)).bytes).toString('base64');
    case 'attribute': {
      const [pam, slot, selected, opts, rules] = args; // optional rules: replaces the rule table
      return attribute(pam, slot, selected, opts, rules ?? data.rules);
    }
    case 'rank': return rank(...args);
    case 'search': { const [target, selected, opts] = args; return search(target, selected, opts, data.variants); }
    case 'seq': return seq[fmt](...(fmt === 'unpack2bit' ? [Uint8Array.from(args[0]), args[1]] : args));
    case 'data': return data;
    default: throw new Error(`unknown op ${op}`);
  }
}

const rl = createInterface({ input: process.stdin, crlfDelay: Infinity });
for await (const line of rl) {
  if (!line.trim()) continue;
  let out;
  try { out = { ok: await handle(JSON.parse(line)) }; }
  catch (e) { out = { error: { name: e.name, message: e.message } }; }
  process.stdout.write(JSON.stringify(out, (k, v) => (v instanceof Set || v instanceof Uint8Array ? [...v] : v)) + '\n');
}
