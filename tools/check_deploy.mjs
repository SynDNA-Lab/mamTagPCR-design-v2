#!/usr/bin/env node
// Check that a deployed site serves the flank tables the way the page needs (HTTP Range, no
// compression) and that the static parts are in place.
//
//   node tools/check_deploy.mjs https://pcr-tagging.example.org/
//
// Exit status 0 = everything the page depends on works; 1 = at least one check failed. A missing
// flanks/ directory is reported but is not a failure: the page then runs against Ensembl only.
const base = (process.argv[2] || 'http://127.0.0.1:8000/').replace(/\/?$/, '/');
let failed = 0;
const ok = (m) => console.log(`  ok    ${m}`);
const bad = (m) => { failed += 1; console.log(`  FAIL  ${m}`); };
const note = (m) => console.log(`  note  ${m}`);
const get = (path, headers = {}) => fetch(base + path, { headers: { 'Accept-Encoding': 'gzip', ...headers } });

console.log(`checking ${base}`);
for (const [path, type] of [['index.html', /html/], ['app.js', /javascript/], ['core/design.js', /javascript/], ['style.css', /css/], ['data/cas12a_variants.json', /json/]]) {
  const r = await get(path);
  if (!r.ok) bad(`${path}: HTTP ${r.status}`);
  else if (!type.test(r.headers.get('content-type') || '')) bad(`${path}: content-type ${r.headers.get('content-type')} (ES modules need a JavaScript type)`);
  else ok(`${path}`);
}

const idx = await get('flanks/index.json');
if (!idx.ok) {
  note(`flanks/index.json: HTTP ${idx.status} -> the page will use Ensembl only (supported; run "make flanks" for the offline fallback)`);
} else {
  const index = await idx.json();
  ok(`flanks/index.json lists ${index.species.length} species: ${index.species.map((s) => `${s.slug} ${s.release}`).join(', ')}`);
  for (const sp of index.species) {
    for (const [file, start, end] of [[sp.rec, 0, 120], [sp.keys, 0, 8191]]) {
      const want = Math.min(end, (file === sp.rec ? sp.count * 121 : sp.count * 8) - 1) - start + 1;
      const r = await get(`flanks/${file}`, { Range: `bytes=${start}-${end}` });
      const body = new Uint8Array(await r.arrayBuffer());
      if (r.status !== 206) bad(`${file}: Range answered HTTP ${r.status}, not 206 (the whole file would be downloaded per lookup; see deploy/nginx-static.conf)`);
      else if (r.headers.get('content-encoding')) bad(`${file}: served with Content-Encoding ${r.headers.get('content-encoding')} (gzip must be off for flanks/)`);
      else if (body.length !== want) bad(`${file}: got ${body.length} bytes for a ${want}-byte range`);
      else ok(`${file}: 206, ${body.length} bytes, ${r.headers.get('content-range')}`);
    }
  }
}
process.exit(failed ? 1 : 0);
