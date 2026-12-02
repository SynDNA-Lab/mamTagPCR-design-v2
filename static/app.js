/* Mammalian PCR tagging -- oligo design tool frontend.
 * Plain ES modules, no build step and no server logic: the design runs in the browser
 * (core/*.js, the same modules the test gate drives under Node), transcripts come from Ensembl
 * directly or from the bundled tables in flanks/ (range requests). This file only collects the
 * form, renders the answer and draws the duplex from typed segments.
 * User-derived text is only ever inserted with textContent, never as HTML. */
import { MAX_ARM, MAX_EXT, MAX_PS, designJson, exportFile } from './core/api.js';
import { loadData } from './core/data.js';
import { EnsemblClient } from './core/ensembl.js';
import { Flanks } from './core/flanks.js';
import { DEFAULT_EXT } from './core/pam.js';
import { SOURCES, lookupTarget } from './core/target.js';

(() => {
  'use strict';

  const $ = (sel, root = document) => root.querySelector(sel);
  const $$ = (sel, root = document) => Array.from(root.querySelectorAll(sel));
  const STOPS = ['TAA', 'TAG', 'TGA'];
  const COMP = { A: 'T', C: 'G', G: 'C', T: 'A' };
  const TABS = ['what', 'tool', 'templates', 'pcr', 'about', 'impressum'];

  function h(tag, props, ...kids) {
    const n = document.createElement(tag);
    for (const [k, v] of Object.entries(props || {})) {
      if (v === false || v == null) continue;
      if (k === 'class') n.className = v;
      else if (k === 'text') n.textContent = v;
      else if (k.startsWith('on')) n.addEventListener(k.slice(2), v);
      else n.setAttribute(k, v === true ? '' : v);
    }
    for (const kid of kids.flat()) {
      if (kid == null || kid === false) continue;
      n.append(kid.nodeType ? kid : document.createTextNode(String(kid)));
    }
    return n;
  }
  const clear = (n) => { n.replaceChildren(); return n; };

  /* ---- optional Google Analytics: a no-op unless the page was rendered with a GA id ---- */
  function track(name, params) {
    try { if (typeof window.gtag === 'function') window.gtag('event', name, params || {}); } catch (_) { /* analytics must never break the tool */ }
  }
  document.addEventListener('change', (e) => {
    const t = e.target.closest && e.target.closest('[data-track]');
    if (t) track(t.dataset.track);
  });
  document.addEventListener('click', (e) => {
    const t = e.target.closest && e.target.closest('button[data-track], a[data-track]');
    if (t) track(t.dataset.track);
  });

  /* ----------------------------------------------------------------- theme */
  function syncThemeButtons() {
    const cur = document.documentElement.dataset.theme;
    for (const b of $$('[data-theme-set]')) b.setAttribute('aria-pressed', String(b.dataset.themeSet === cur));
  }
  for (const b of $$('[data-theme-set]')) {
    b.addEventListener('click', () => { window.pcrtagSetTheme(b.dataset.themeSet); syncThemeButtons(); });
  }
  syncThemeButtons();

  /* ------------------------------------------------------------------ tabs */
  function showTab() {
    const want = location.hash.replace('#', '');
    const tab = TABS.includes(want) ? want : 'what';
    for (const t of TABS) $('#tab-' + t).hidden = t !== tab;
    for (const a of $$('#tabs a')) {
      if (a.dataset.tab === tab) a.setAttribute('aria-current', 'page'); else a.removeAttribute('aria-current');
    }
    if (tab === 'templates') loadTemplates();
  }
  window.addEventListener('hashchange', () => { showTab(); window.scrollTo(0, 0); });

  /* ---------------------------------------------------------------- state */
  const state = { nameTouched: false, config: null, data: null, target: '', row: null, design: null, timer: null, templates: false, flanksReady: null, siteReady: null, transcriptSource: 'auto' };

  const cleanSeq = (s) => s.replace(/\s+/g, '').toUpperCase();
  function targetProblem(s) {
    if (!s) return '';
    const bad = [...new Set(s.replace(/[ACGT]/g, ''))];
    if (bad.length) return 'The sequence contains non-ACGT character(s): ' + bad.join(', ') + '. Please use A, C, G and T only.';
    if (s.length !== 403) return `Please provide a sequence of 403 nt (got ${s.length}) or retrieve your target by providing the Ensembl transcript ID.`;
    return '';
  }
  const revcomp = (s) => [...s].reverse().map((c) => COMP[c] || 'N').join('');

  /* --------------------------------------------------------------- config */
  const ensembl = new EnsemblClient();
  const flanks = new Flanks('flanks/'); // optional: without it the page runs against Ensembl only

  async function readJson(name) {
    const r = await fetch('data/' + name);
    if (!r.ok) throw new Error(`Could not load ${name} (HTTP ${r.status})`);
    return r.json();
  }

  /** What the form needs, derived from the static data tables. */
  function buildConfig(data) {
    return {
      variants: data.variants.variants,
      defaults: data.variants.defaults,
      limits: { arm: MAX_ARM, ext: MAX_EXT, ps: MAX_PS, default_ext: DEFAULT_EXT },
      direct_repeats: Object.fromEntries(Object.entries(data.rules.direct_repeats).map(([k, v]) => [k, v.rna])),
      example: data.example,
    };
  }

  /** Optional site settings (config.json next to index.html):
   *  - ga_measurement_id: analytics stay off unless set; nothing is loaded and no cookie is set otherwise.
   *  - transcript_source: "auto" (default: a current bundled table answers without a REST lookup) or
   *    "ensembl-first" (ask Ensembl first, use the bundled table only when Ensembl is unreachable). */
  async function applySiteConfig() {
    let cfg = {};
    try { const r = await fetch('config.json'); if (r.ok) cfg = await r.json(); } catch (_) { /* no config: defaults */ }
    const src = cfg.transcript_source ?? 'auto';
    if (src === 'auto' || src === 'ensembl-first') state.transcriptSource = src;
    else console.warn(`config.json: unknown transcript_source ${JSON.stringify(src)} (use ${SOURCES.slice(0, 2).join(' or ')}); using "auto"`);
    const id = cfg.ga_measurement_id;
    if (typeof id === 'string' && /^G-[A-Z0-9]+$/.test(id)) {
      document.head.append(h('script', { async: true, src: 'https://www.googletagmanager.com/gtag/js?id=' + id }));
      window.dataLayer = window.dataLayer || [];
      window.gtag = function () { window.dataLayer.push(arguments); };
      window.gtag('js', new Date());
      window.gtag('config', id);
    }
  }

  function buildVariants(cfg) {
    const box = $('#variants');
    const dr = cfg.direct_repeats;
    for (const v of cfg.variants) {
      const id = 'v-' + v.id;
      const input = h('input', { type: 'checkbox', id, value: v.id, name: 'inp_cpf', 'data-track': 'inp_cpf' });
      input.checked = cfg.defaults.includes(v.id);
      const text = h('span', {});
      if (v.id === 'Other') {
        text.append('Other (user-defined)');
      } else {
        text.append(v.name + ' – ');
        text.append(h('a', { href: `https://www.addgene.org/${v.addgene}/`, target: '_blank', rel: 'noopener', text: 'Addgene: ' + v.plasmid }));
        const extra = [];
        if (v.also) extra.push('also recognizes ' + v.also + ' PAMs');
        if (v.dr_family && dr[v.dr_family]) extra.push('direct repeat: ' + dr[v.dr_family]);
        if (extra.length) text.append(h('span', { class: 'v-extra' }, ', ' + extra.join(', ')));
      }
      box.append(h('label', { for: id }, input, text));
      input.addEventListener('change', onForm);
    }
  }

  /* ------------------------------------------------------- target handling */
  function setTarget(seq, summary) {
    state.target = seq;
    $('#target-summary').textContent = summary || '';
    renderSearchSpace();
    scheduleDesign();
  }

  function onTargetInput() {
    const s = cleanSeq($('#inp-target').value);
    const problem = targetProblem(s);
    $('#target-feedback').textContent = problem;
    $('#inp-target').setAttribute('aria-invalid', problem ? 'true' : 'false');
    setTarget(problem ? '' : s, s && !problem ? `${s.length} nt, ${gc(s)}% GC` : '');
    if (problem) hideResults();
  }
  const gc = (s) => Math.round(([...s].filter((c) => c === 'G' || c === 'C').length / s.length) * 1000) / 10;

  function showInputMethod() {
    const m = $('input[name=inputmethod]:checked').value;
    $('#ens-block').hidden = m !== 'ensembl';
    // the sequence box stays visible in both modes: a retrieved sequence is shown (and editable) there
  }

  async function getEnsembl() {
    const id = $('#inp-ensembl').value.trim();
    const fb = $('#ens-feedback');
    fb.className = 'feedback';
    if (!id) { fb.textContent = 'Please enter an Ensembl transcript ID.'; fb.classList.add('error'); return; }
    if (/^ENS[A-Z]*G\d/i.test(id)) {
      fb.textContent = 'You have entered an Ensembl gene ID. Please choose a transcript of this gene from the Ensembl website.';
      fb.classList.add('error'); return;
    }
    const btn = $('#btn-ens'); btn.disabled = true; fb.textContent = 'Retrieving sequence…';
    try {
      await Promise.all([state.flanksReady, state.siteReady]); // the 5 KB index and config.json; instant once loaded
      const t = await lookupTarget(id, { ensembl, flanks, source: state.transcriptSource });
      $('#inp-target').value = t.sequence;
      $('#target-feedback').textContent = '';
      const where = t.source === 'ensembl' ? 'Ensembl REST' : 'bundled table';
      const rel = t.release ? `, Ensembl release ${t.release}` : '';
      fb.textContent = `${t.gene_name} \u00b7 `;
      fb.append(h('a', { href: 'https://www.ensembl.org/id/' + encodeURIComponent(t.transcript_id), target: '_blank', rel: 'noopener', text: t.transcript_id }),
        ` \u00b7 ${t.species.replace('_', ' ')} \u00b7 source: ${where}${rel}`);
      fb.classList.add(t.note ? 'error' : 'ok');
      if (t.note) fb.append(h('br'), t.note);
      // STEP 2 follows the transcript, unless the user has typed a name of their own
      if (!state.nameTouched || !$('#genename').value.trim()) {
        $('#genename').value = t.suggested_name;
        state.nameTouched = false;
      }
      setTarget(t.sequence, `${t.sequence.length} nt, ${gc(t.sequence)}% GC`);
    } catch (e) {
      fb.textContent = e.message; fb.classList.add('error');
    } finally { btn.disabled = false; }
  }

  function loadExample() {
    const ex = state.config.example;
    $('input[name=inputmethod][value=sequence]').checked = true; showInputMethod();
    $('#inp-target').value = ex.target;
    $('#genename').value = ex.genename;
    state.nameTouched = false;
    $('#inp-ensembl').value = ex.transcript;
    $('#target-feedback').textContent = '';
    setTarget(ex.target, `${ex.target.length} nt, ${gc(ex.target)}% GC – ${ex.genename} (${ex.transcript})`);
  }

  /* ------------------------------------------------- search-space panels (legacy layout) */
  // The legacy window (aroundstop, appfunctions.R:20): 10 nt + 17 + STOP + 17 + 10 nt = 57 nt, both
  // strands, the +/-17 nt PAM search window in teal and the stop codon in red/bold.
  const SS = { lo: 200 - 27, hi: 203 + 27, window: 17 };

  /** Two lines (direct / reverse strand): a 5'/3' mark at the left, the sequence in coloured runs, and the
   *  "direct / reverse strand" label at the right. Both labels stick to the edges of a scrolled box. */
  function strandPair(t, lo, hi, classOf) {
    const line = (bottom) => {
      const seq = h('span', { class: 'ssseq' });
      let cls = null, run = '';
      const flush = () => { if (run) seq.append(h('span', { class: cls || undefined, text: run })); run = ''; };
      for (let i = lo; i < hi; i++) {
        const c = classOf(i);
        if (c !== cls) { flush(); cls = c; }
        run += bottom ? (COMP[t[i]] || 'N') : t[i];
      }
      flush();
      return h('div', { class: 'ssline' },
        h('span', { class: 'sslab-l', text: bottom ? "3'" : "5'" }), seq,
        h('span', { class: 'sslab-r', text: bottom ? '- reverse strand' : '- direct strand' }));
    };
    return [line(false), line(true)];
  }

  function renderSearchSpace() {
    const box = $('#searchspace');
    const t = state.target;
    if (!t) { box.hidden = true; return; }
    box.hidden = false;
    const inStop = (i) => i >= 200 && i < 203;
    const teal = (i) => (i >= 200 - SS.window && i < 200) || (i >= 203 && i < 203 + SS.window);
    clear($('#searchspace-seq')).append(...strandPair(t, SS.lo, SS.hi, (i) => (inStop(i) ? 'ss-stop' : teal(i) ? 'ss-teal' : null)));
    $('#stopwarning').textContent = STOPS.includes(t.slice(200, 203))
      ? '' : 'Warning! The insertion site (marked in red) is not a stop codon.';
  }

  /** The extended search space (legacy esearchspace): the extension after the stop codon in violet-red. */
  function renderExtSpace(ext) {
    const t = state.target;
    if (!t) return;
    const hi = Math.min(403, 203 + ext + 27);
    clear($('#ext-space')).append(...strandPair(t, SS.lo, hi,
      (i) => (i >= 200 && i < 203 ? 'ss-stop' : i >= 203 && i < 203 + ext ? 'ss-ext' : null)));
  }

  /* ------------------------------------------------------------- the design */
  function readForm() {
    const variants = $$('#variants input:checked').map((i) => i.value);
    const body = {
      target: state.target,
      genename: $('#genename').value.trim() || 'GENE',
      variants,
      five_ha: +$('#fiveha').value,
      three_ha: +$('#threeha').value,
      phospho: $('#phospho').checked,
      n_ps: +$('#n-ps').value,
      ext: $('#use-ext').checked ? +$('#ext-n').value : state.config.limits.default_ext,
    };
    if (variants.includes('Other')) {
      body.custom_pam = $('#inp-pam').value.trim();
      body.custom_dr = $('#inp-dr').value.trim();
      body.custom_name = $('#inp-name').value.trim() || 'Other';
    }
    return body;
  }

  function formProblems(body) {
    const lim = state.config.limits, out = {};
    if (!/^[\w.\-]+$/.test(body.genename)) out.name = 'The name may contain letters, digits, ".", "_" and "-" only.';
    for (const [k, v] of [['arm', body.five_ha], ['arm', body.three_ha]]) {
      if (!Number.isInteger(v) || v < 1 || v > lim.arm) out[k] = `Homology arms must be between 1 and ${lim.arm} nt.`;
    }
    if ($('#use-ext').checked && (!Number.isInteger(body.ext) || body.ext < 1 || body.ext > lim.ext)) {
      out.ext = `The extended search space must be a whole number of nucleotides between 1 and ${lim.ext}.`;
    }
    if (body.variants.includes('Other')) {
      if (!/^[ACGTRYSWKMBDHVN]{1,12}$/i.test(body.custom_pam || '')) out.other = 'Please enter the PAM of the user-defined variant (IUPAC codes).';
      else if (!/^[ACGUT]{11,}$/i.test(body.custom_dr || '')) out.other = 'Please enter the direct repeat: at least 11 nt of A, C, G, U.';
    }
    return out;
  }

  function showProblems(p) {
    $('#name-feedback').textContent = p.name || '';
    $('#arm-feedback').textContent = p.arm || '';
    $('#other-feedback').textContent = p.other || '';
    $('#ext-n').setAttribute('aria-invalid', p.ext ? 'true' : 'false');
    if (!p.ext) $('#ext-feedback').textContent = '';
  }

  /** An invalid extension size must not take the results (and with them the very field that needs fixing)
   *  away: the computation is aborted, the message sits next to the field, and the tables stay up, dimmed,
   *  with a note that they are from the last valid setting. */
  function markStale(on, message = '') {
    $('#results').classList.toggle('stale', on);
    for (const id of ['dl-csv', 'dl-xlsx']) $('#' + id).disabled = on;
    if (on) $('#ext-feedback').textContent = message;
  }

  function scheduleDesign() {
    clearTimeout(state.timer);
    state.timer = setTimeout(runDesign, 250);
  }
  function onForm() {
    $('#other-fields').hidden = !$('#v-Other').checked;
    $('#ps-row').style.opacity = $('#phospho').checked ? '1' : '.5';
    $('#n-ps').disabled = !$('#phospho').checked;
    $('#ext-n').disabled = !$('#use-ext').checked;
    $('#n-ps-out').textContent = $('#n-ps').value;
    scheduleDesign();
  }

  async function runDesign() {
    if (!state.config) return;
    if (!state.target) { hideResults(); return; }
    const body = readForm();
    const problems = formProblems(body);
    showProblems(problems);
    const keys = Object.keys(problems);
    if (problems.ext && state.design) { // the extension size is wrong: abort, but keep the output (and the field that needs fixing)
      markStale(true, `${problems.ext} The tables below are from the last valid setting (${state.body.ext} nt) and are not updated until this is corrected.`);
      return;
    }
    markStale(false);
    if (keys.length) { hideResults(); return; }
    try {
      const d = designJson(body, state.data); // synchronous: a few milliseconds, no server round trip
      state.design = d; state.body = body; state.row = null;
      $('#busy').textContent = '';
      track('compute');
      renderResults();
    } catch (e) {
      $('#busy').textContent = '';
      hideResults();
      $('#target-feedback').textContent = e.message;
    }
  }

  function hideResults() {
    $('#results').hidden = true; $('#duplex-panel').hidden = true; state.design = null;
    $('#results').classList.remove('stale');
  }

  /* --------------------------------------------------------------- results */
  /* ---- oligo parts, coloured as in the legacy app (segments come from core/segments.js) ---- */
  const RNA = (x) => x.replaceAll('T', 'U');

  function coloured(seq, segments) {
    const f = document.createDocumentFragment();
    for (const sg of segments) f.append(h('span', { class: 'o-' + sg.kind, text: seq.slice(sg.start, sg.end) }));
    return f;
  }

  /** "Sequence: <coloured parts joined by +>", the legacy column-header legend, shown as a key line above a table. */
  function keyLine(parts) {
    const p = h('p', { class: 'key' }, h('strong', {}, 'Sequence: '));
    parts.forEach(([cls, text], i) => { if (i) p.append(' + '); p.append(cls ? h('span', { class: cls, text }) : text); });
    return p;
  }
  const keyM1 = (b) => keyLine([['o-arm5', `5'-homology: ${b.five_ha} bases before the insertion site, direct orientation`], ['o-primer', 'primer binding forward oligo']]);
  const keyM2 = (b) => keyLine([
    ['o-arm3', `3'-homology: ${b.three_ha} bases after the insertion site, reverse orientation`], ['o-polIII', 'Pol III terminator'],
    ['o-spacer', 'crRNA spacer encoding sequence'], ['o-dr', 'crRNA direct repeat encoding sequence'], ['o-side', 'primer binding reverse oligo']]);
  const keyM2star = () => keyLine([
    [null, '10 nt'], ['o-polya', 'Poly(A)-site'], ['o-polya-stop', '3xSTOP'], ['o-polIII', 'Pol III terminator'],
    ['o-spacer', 'crRNA spacer encoding sequence'], ['o-dr', 'crRNA direct repeat encoding sequence'], ['o-side', 'M2* primer binding side']]);
  const keySeamlessFixed = (b) => keyLine([
    ['o-arm5', `M1: 5'-homology (${b.five_ha} nt)`], ['o-primer', 'primer binding'], ['o-arm3', `M3: 3'-homology (${b.three_ha} nt)`],
    ['o-side', 'primer binding side'], ['o-m4', 'M4: generic']]);

  function copyButton(text) {
    return h('button', { type: 'button', class: 'copy secondary', 'aria-label': 'Copy sequence', onclick: async (e) => {
      try { await navigator.clipboard.writeText(text); e.target.textContent = 'Copied'; }
      catch (_) { e.target.textContent = 'Copy failed'; }
      setTimeout(() => { e.target.textContent = 'Copy'; }, 1500);
    } }, 'Copy');
  }

  /** rows: [{ name, sequence, length, segments }] */
  function simpleTable(rows) {
    return h('div', { class: 'scroll' }, h('table', { class: 'data' },
      h('thead', {}, h('tr', {}, ['Suggested name', 'Sequence', 'Length'].map((c) => h('th', { scope: 'col' }, c)))),
      h('tbody', {}, rows.map((r) => h('tr', {},
        h('td', { text: r.name }), h('td', { class: 'seq' }, coloured(r.sequence, r.segments), copyButton(r.sequence)),
        h('td', { class: 'num', text: r.length + ' nt' }))))));
  }

  /** The crRNA column: the direct repeat orange and underlined, then the spacer orange (legacy). */
  function crrnaCell(r) {
    const n = r.direct_repeat.length;
    return h('td', { class: 'crrna' }, h('span', { class: 'o-dr', text: r.crrna.slice(0, n) }), h('span', { class: 'o-spacer', text: r.crrna.slice(n) }));
  }

  const crrnaHead = () => h('th', { scope: 'col', class: 'crrna-head' }, h('span', { class: 'o-spacer' }, 'crRNA ('),
    h('span', { class: 'o-dr' }, 'direct repeat'), h('span', { class: 'o-spacer' }, ' + spacer)'));

  function m2Table(rows, ext) {
    if (!rows.length) return null;
    const body = rows.map((r) => {
      const tr = h('tr', { class: 'pick' + (r.starred ? ' starred' : ''), tabindex: '0', 'aria-selected': 'false' },
        h('td', { class: 'num' }, String(r.rank), r.starred ? h('span', { class: 'star', title: 'Not recommended: potential Pol III terminator (4 or more A-s in the crRNA encoding sequence)' }, '*') : ''),
        h('td', { class: 'name', text: r.name }),
        h('td', { class: 'seq' }, coloured(r.sequence, r.segments), copyButton(r.sequence)),
        h('td', { class: 'num', text: r.length + ' nt' }),
        crrnaCell(r),
        h('td', { class: 'cpf', text: r.cpf }), h('td', { class: 'mono', text: r.pam }), h('td', { text: r.window }));
      const pick = () => selectRow(r, tr, ext);
      tr.addEventListener('click', (e) => { if (e.target.tagName !== 'BUTTON') pick(); });
      tr.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { if (e.target === tr) { e.preventDefault(); pick(); } } });
      return tr;
    });
    const head = h('tr', {}, ['Rank', 'Suggested name', 'Sequence', 'Length'].map((c) => h('th', { scope: 'col' }, c)), crrnaHead(),
      ['Cas12a (Cpf1)', 'PAM', 'Strand'].map((c) => h('th', { scope: 'col' }, c)));
    return h('div', { class: 'scroll' }, h('table', { class: 'data' }, h('thead', {}, head), h('tbody', {}, body)));
  }

  /** Text with every '*' as a red star, matching the star in the Rank column. */
  function withStars(text) {
    return text.split('*').flatMap((part, i, all) => (i < all.length - 1 ? [part, h('span', { class: 'star', text: '*' })] : [part]));
  }

  /** A table of M2 rows with its colour key above it, or the "no PAM" note. */
  function m2Section(rows, ext, key, emptyText) {
    const t = m2Table(rows, ext);
    return t ? [key, t] : [h('p', { class: 'empty', text: emptyText })];
  }

  function renderResults() {
    const d = state.design, ext = $('#use-ext').checked, b = state.body;
    $('#results').hidden = false;
    const method = $('input[name=method]:checked').value;
    $('#out-fueller').hidden = method !== 'fueller';
    $('#out-seamless').hidden = method !== 'seamless';

    // notes: server warnings, skipped sites
    const notes = clear($('#notes'));
    for (const w of d.warnings) notes.append(h('p', { class: 'notice warn', text: w }));
    if (ext && d.skipped.length) {
      const room = Math.max(...d.skipped.map((s) => s.available));
      notes.append(h('p', { class: 'notice warn', text: `${d.skipped.length} extended-space site(s) were left out: a 3'-homology arm of ${b.three_ha} nt would run past the 403-nt target window (at most ${room} nt available there). Use a shorter arm to include them.` }));
    }

    // fueller
    clear($('#m1-table')).append(keyM1(b), simpleTable([d.m1]));
    clear($('#m2-table')).append(...m2Section(d.confined, false, keyM2(b), 'No PAM sites found in the +/- 17 nt search space.'));
    clear($('#rank-note')).append(
      h('p', {}, 'M2 tagging oligos are ranked according to the following criteria:'),
      h('ol', {},
        h('li', {}, ...withStars('no potential Pol III terminator encoded in the oligo (reverse oligos containing 4 or more A-s in the crRNA encoding sequence, direct repeat included, are marked with an * – these are not recommended for gene tagging)')),
        h('li', {}, 'quality of PAM site'),
        h('li', {}, 'position of Cas12a cleavage site compared to STOP codon')),
      h('p', {}, ...withStars('The use of oligos marked with an * is not recommended, as they can lead to decreased tag efficiency.')));
    $('#out-fueller').dataset.empty = d.confined.length ? '0' : '1';

    // extended
    $('#ext-intro').hidden = ext;
    $('#ext-out').hidden = !ext;
    if (ext) {
      renderExtSpace(b.ext);
      clear($('#ext-table')).append(...m2Section(d.extended, true, keyM2(b), `No PAM sites found in the extended search space of ${b.ext} nt.`));
    }
    $('#nextstep').textContent = (!d.confined.length && !d.extended.length)
      ? 'If still zero oligos are predicted, you are interested in one of the rare genes without a PAM site nearby (< 0.5%). Go ahead and keep on increasing the search space, or watch out for new Cas12a (Cpf1) variants (STEP 3).'
      : '';

    // seamless: the generic M1/M3/M4 oligos, then the M2* rows (selectable like M2: same 3'-arm)
    clear($('#seamless-fixed')).append(keySeamlessFixed(b), simpleTable(d.seamless_fixed));
    clear($('#seamless-m2')).append(...m2Section(d.seamless_m2, false, keyM2star(), 'No PAM sites found in the +/- 17 nt search space.'));

    // keep the diagram in sync with the visible method: show its first row by default
    const seamless = method === 'seamless';
    const list = seamless ? d.seamless_m2 : (d.confined.length ? d.confined : (ext ? d.extended : []));
    const first = list[0];
    if (first) {
      const rowEl = $(seamless ? '#seamless-m2 tbody tr.pick' : '#out-fueller tbody tr.pick, #ext-table tbody tr.pick');
      selectRow(first, rowEl, !seamless && !d.confined.includes(first));
    } else $('#duplex-panel').hidden = true;
    $('#schematic').dataset.method = method;
    // the seamless export has only the confined search space, so its extension control is moot
    $('#ext-controls').hidden = seamless;
  }

  /* ------------------------------------------- the selected oligo: both strands around its PAM site */
  function selectRow(r, tr, isExt) {
    state.row = r;
    for (const x of $$('tr.pick')) x.setAttribute('aria-selected', 'false');
    if (tr) tr.setAttribute('aria-selected', 'true');
    renderDuplex(r, isExt);
  }

  /** Centre the scrollable diagram on the cut site (the 5' and 3' arms extend to both sides). */
  function centreDuplex() {
    const box = $('#duplex'), cut = box.querySelector('[data-cut]');
    if (cut && box.clientWidth) box.scrollLeft = Math.max(0, cut.offsetLeft - box.clientWidth / 2);
  }

  /**
   * The strands are character rows on a shared 1ch grid -- bars, arrow row, top strand, bottom strand,
   * arrow row -- so nothing is positioned outside its row and nothing can be clipped.
   * Cas12a cuts the two strands at different places (the PAM strand 18 nt, the other strand 23 nt after the
   * PAM), which gives the 5-nt overhang. Each strand is therefore drawn with a one-character gap exactly at
   * ITS OWN cut, with the arrow in that gap: top strand at the left cut (▼), bottom strand at the right cut
   * (▲). Between the cuts the strands are offset by that one character; outside they line up again.
   * Conventions: PAM teal (violet-red in the extended space), target orange, stop codon bold, overhang
   * underlined, the 5'/3' homology arm shaded behind the nucleotides on both strands.
   */
  function renderDuplex(r, isExt) {
    const t = state.target, a = r.annotation, [lo, hi] = a.view;
    const seg = Object.fromEntries(a.segments.map((x) => [x.kind, x]));
    const left = Math.min(a.cut_pam_strand, a.cut_other_strand), right = Math.max(a.cut_pam_strand, a.cut_other_strand);
    const W = hi - lo + 1; // one extra column per strand: its gap
    const colTop = (i) => (i - lo) + (i >= left ? 1 : 0) + 1; // grid columns are 1-based; top strand: gap at the left cut
    const colBot = (i) => (i - lo) + (i >= right ? 1 : 0) + 1; // bottom strand: gap at the right cut
    const gapTop = left - lo + 1, gapBot = right - lo + 1;
    const inSeg = (x, i) => i >= x.start && i < x.end;
    const grid = (...kids) => h('div', { class: 'dgrid', style: `grid-template-columns: repeat(${W}, 1ch)` }, ...kids);
    const cell = (col, text, cls, extra = {}) => h('span', { class: 'dc ' + (cls || ''), style: `grid-column: ${col}; grid-row: 1`, text, ...extra });
    const row = (label, g, cls = '', rlabel = '', rcls = '') => h('div', { class: 'drow ' + cls },
      h('span', { class: 'dlab', text: label }), g, h('span', { class: 'drlab ' + rcls, text: rlabel }));

    const strand = (bottom) => {
      const pamHere = (seg.pam.strand === '-') === bottom;
      const col = bottom ? colBot : colTop;
      const shade = (kind) => { // the homology arm, shaded behind the nucleotides (and over the strand's gap, if inside)
        const x = seg[kind];
        return h('span', { class: 'dshade dshade-' + kind, style: `grid-column: ${col(x.start)} / ${col(x.end - 1) + 1}; grid-row: 1` });
      };
      const cells = [shade('homology5'), shade('homology3')];
      for (let i = lo; i < hi; i++) {
        const cls = [];
        if (inSeg(seg.stop, i)) cls.push('o-stop');
        if (pamHere && inSeg(seg.pam, i)) cls.push('o-pam', isExt ? 'ext' : 'conf');
        else if (pamHere && inSeg(seg.spacer, i)) cls.push('o-target');
        if (i >= left && i < right) cls.push('o-overhang');
        cells.push(cell(col(i), bottom ? (COMP[t[i]] || 'N') : t[i], cls.join(' ')));
      }
      return grid(...cells);
    };
    const bar = (kind) => {
      const x = seg[kind];
      return h('span', { class: 'dbar dbar-' + kind, style: `grid-column: ${colTop(x.start)} / ${colTop(x.end - 1) + 1}` });
    };
    const seamless = $('input[name=method]:checked').value === 'seamless';
    const arm3 = `3'HA ${state.body.three_ha} nt${seamless ? ' (M3)' : ''}`;

    // Every row has the same fixed 5'/3' column at the left and the same fixed label column at the right
    // (opaque, always in view), so no bar, arrow or nucleotide ever slides over a label or makes it wrap.
    const wrap = h('div', { class: 'dwrap' },
      row('', grid(bar('homology5')), 'drow-bar', `5'HA ${state.body.five_ha} nt`, 'drlab-arm5'),
      row('', grid(bar('homology3')), 'drow-bar', arm3, 'drlab-arm3'),
      row('', grid(cell(gapTop, '\u25BC', 'darr', { 'data-cut': '' })), 'drow-arrow'),
      row("5'", strand(false), '', '- direct strand'),
      row("3'", strand(true), '', '- reverse strand'),
      row('', grid(cell(gapBot, '\u25B2', 'darr')), 'drow-arrow'));
    clear($('#duplex')).append(wrap);

    const rel = (i) => (i - 200 >= 0 ? '+' : '−') + Math.abs(i - 200);
    $('#so-name').textContent = r.name;
    $('#duplex-caption').textContent = `${r.cpf} · PAM ${r.pam} (${r.window}) · showing ${rel(lo)} to ${rel(hi - 1)} nt relative to the first base of the stop codon`;
    $('#k-arm').textContent = seamless ? "3'-homology arm (carried by M3)" : "3'-homology arm (carried by M2)";
    $('#duplex-panel').hidden = false;
    requestAnimationFrame(centreDuplex);
  }

  /* ------------------------------------------------------------ downloads */
  async function download(fmt) {
    const fb = $('#dl-feedback'); fb.textContent = '';
    if (!state.design) return;
    const body = { ...state.body, method: $('input[name=method]:checked').value, extended: $('#use-ext').checked };
    try {
      const f = await exportFile(body, fmt, state.data);
      const blob = new Blob([f.text ?? f.bytes], { type: f.mediaType });
      const a = h('a', { href: URL.createObjectURL(blob), download: f.filename });
      document.body.append(a); a.click(); a.remove();
      setTimeout(() => URL.revokeObjectURL(a.href), 5000);
    } catch (e) { fb.textContent = e.message; }
  }

  /* ------------------------------------------------------------ templates */
  async function loadTemplates() {
    if (state.templates) return;
    state.templates = true;
    try {
      const d = state.data.templates;
      const link = (tpl, id, name) => h('a', { href: tpl.replace('{id}', id), target: '_blank', rel: 'noopener', text: name });
      const sel = ['markerless', 'zeocin', 'puromycin'];
      const tbl = $('#template-table');
      tbl.append(
        h('thead', {},
          h('tr', {}, h('th', { rowspan: 2, scope: 'col' }, 'Tag, reference'), h('th', { colspan: 3, scope: 'colgroup' }, 'bp'),
            h('th', { colspan: 3, scope: 'colgroup' }, 'Addgene'), h('th', { colspan: 3, scope: 'colgroup' }, 'plasmids.eu')),
          h('tr', {}, [0, 1, 2].flatMap(() => ['Markerless', 'Zeocin', 'Puromycin'].map((c) => h('th', { scope: 'col' }, c))))),
        h('tbody', {}, d.templates.map((t) => h('tr', {},
          h('td', {}, h('a', { href: t.reference, target: '_blank', rel: 'noopener', text: t.tag })),
          sel.map((s) => h('td', { class: 'num', text: String(t.size_bp[s]) })),
          sel.map((s) => h('td', {}, link(d.addgene_url, t.addgene[s].id, t.addgene[s].name))),
          sel.map((s) => h('td', {}, link(d.plasmids_eu_url, t.plasmids_eu[s].id, t.plasmids_eu[s].name)))))));
    } catch (e) {
      state.templates = false;
      $('#template-table').append(h('tbody', {}, h('tr', {}, h('td', { class: 'error', text: e.message }))));
    }
  }

  /* ----------------------------------------------------------------- init */
  async function init() {
    showTab();
    try {
      state.data = await loadData(readJson);
      state.config = buildConfig(state.data);
    } catch (e) {
      $('#busy').textContent = 'The data tables could not be loaded: ' + e.message;
      return;
    }
    state.siteReady = applySiteConfig();
    state.flanksReady = flanks.init().then((ok) => { // bundled tables are optional; loaded in the background
      if (!ok) $('#offline-note').textContent = 'The bundled offline tables are not installed: transcripts are retrieved from Ensembl only.';
    });
    buildVariants(state.config);
    $('#fiveha').max = $('#threeha').max = state.config.limits.arm;
    $('#ext-n').max = state.config.limits.ext;
    $('#n-ps').max = state.config.limits.ps;

    for (const r of $$('input[name=inputmethod]')) r.addEventListener('change', showInputMethod);
    $('#btn-ens').addEventListener('click', getEnsembl);
    $('#inp-ensembl').addEventListener('keydown', (e) => { if (e.key === 'Enter') getEnsembl(); });
    $('#btn-example').addEventListener('click', loadExample);
    $('#inp-target').addEventListener('input', onTargetInput);
    $('#genename').addEventListener('input', () => { state.nameTouched = true; });
    for (const id of ['genename', 'fiveha', 'threeha', 'phospho', 'n-ps', 'use-ext', 'ext-n', 'inp-pam', 'inp-dr', 'inp-name']) {
      $('#' + id).addEventListener('input', onForm);
    }
    for (const r of $$('input[name=method]')) r.addEventListener('change', () => { if (state.design) renderResults(); });
    $('#so-toggle').addEventListener('click', () => {
      const body = $('#so-body'), open = body.hidden;
      body.hidden = !open;
      $('#so-toggle').textContent = open ? 'Hide' : 'Show';
      $('#so-toggle').setAttribute('aria-expanded', String(open));
      if (open) requestAnimationFrame(centreDuplex);
    });
    $('#dl-csv').addEventListener('click', () => download('csv'));
    $('#dl-xlsx').addEventListener('click', () => download('xlsx'));
    showInputMethod();
    onForm();
  }
  init();
})();
