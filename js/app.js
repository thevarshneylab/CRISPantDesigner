import { LindelModel } from './lindel.js?v=7';
import WEIGHTS_B64 from '../model/lindel_weights.js';
import { SPECIES, lookupGene, findSpeciesWithSymbol, symbolResolves, findOrtholog, pickTranscript, cdsLengthOf, buildTranscriptModel, defaultDomainSelection, revcomp } from './ensembl.js?v=7';
import { enumerateGuides, scoreGuide, rankGuides, suggestPairs, toCSV, RULES, T7_PROMOTER, SCAFFOLD_OVERLAP,
         NUCLEASES, DEFAULT_NUCLEASE, isValidPam, contextPamChecker } from './rules.js?v=7';

const $ = (id) => document.getElementById(id);
const el = (t, c, x) => { const n = document.createElement(t); if (c) n.className = c; if (x != null) n.textContent = x; return n; };
const SVGNS = 'http://www.w3.org/2000/svg';
const ns = (t, a) => { const n = document.createElementNS(SVGNS, t); for (const k in a) n.setAttribute(k, a[k]); return n; };

const state = {
  lindel: null, gene: null, transcripts: [], transcript: null, model: null,
  domains: [], selected: new Set(), guides: [], ranked: [], pairs: [],
  filter: 'AB', manual: null, route: 'synthetic', sel: null, expanded: null, rows: [],
  nuclease: DEFAULT_NUCLEASE, run: 0,
};

/* ------------------------------------------------------------------- boot */

/*
 * index.html and this module must ship together: the page is a fixed set of
 * element ids that this file writes into. A browser holding a cached copy of
 * one and a fresh copy of the other used to die on the first missing element
 * with a bare TypeError and no explanation, so the version is asserted here
 * and any mismatch is reported in plain words instead.
 *
 * Bump UI_VERSION and the ?v= on the script tag in index.html together
 * whenever the page's structure changes.
 */
const UI_VERSION = '7';

function domProblem() {
  const required = [
    'status', 'gene-name', 'gene-facts', 'integrity', 'sumstrip', 'domains',
    'dom-dd', 'dom-sum', 'map', 'pairs', 'pairs-wrap', 'guide-rows', 'table-count',
    'design-form', 'manual-form', 'species', 'gene', 'transcript', 'transcript-row', 'failbox', 'results',
    'go', 'panel-manual', 'scroll', 'export-csv', 'copy-oligos',
    'sheet', 'sheet-title', 'sheet-text', 'sheet-close', 'sheet-copy',
  ].filter((id) => !document.getElementById(id));
  const stale = document.body.dataset.ui !== UI_VERSION;
  return (required.length || stale) ? { required, stale } : null;
}

function reportStale(p) {
  const msg = 'This page and its script are out of step'
    + (p.stale ? ` (page ${document.body.dataset.ui || 'unversioned'}, script ${UI_VERSION})` : '')
    + ', which almost always means your browser cached one of them. Reload with Ctrl+Shift+R, or Cmd+Shift+R on a Mac.';
  const bar = document.createElement('div');
  bar.setAttribute('role', 'alert');
  bar.style.cssText = 'position:fixed;inset:0 0 auto 0;z-index:999;padding:14px 18px;'
    + 'background:#b3261e;color:#fff;font:500 14px/1.5 ui-sans-serif,system-ui,sans-serif';
  bar.textContent = msg;
  document.body.prepend(bar);
  console.error(msg, p.required.length ? `Missing elements: ${p.required.join(', ')}` : '');
}

async function boot() {
  const problem = domProblem();
  if (problem) { reportStale(problem); return; }

  const sp = $('species');
  for (const s of SPECIES) sp.append(new Option(s.label.replace(/ — .*/, ''), s.id));
  sp.value = 'danio_rerio';
  sp.title = 'Species';

  $('design-form').addEventListener('submit', (e) => { e.preventDefault(); runGene(); });
  $('manual-form').addEventListener('submit', (e) => { e.preventDefault(); runManual(); });
  $('transcript').addEventListener('change', reanalyseTranscript);
  $('export-csv').addEventListener('click', exportCSV);
  $('copy-oligos').addEventListener('click', copyOligos);
  $('sheet-close').addEventListener('click', () => { $('sheet').hidden = true; });
  $('sheet-copy').addEventListener('click', copyFromSheet);

  bindSeg('[data-filter]', 'filter', () => { renderTable(); });
  bindSeg('[data-route]', 'route', () => { if (state.model) analyse(); });

  const nsel = $('nuclease');
  for (const n of NUCLEASES) nsel.append(new Option(n.label, n.id));
  nsel.append(new Option('Custom PAM…', 'custom'));
  nsel.value = DEFAULT_NUCLEASE.id;
  nsel.addEventListener('change', onNuclease);
  $('custom-pam').addEventListener('change', onNuclease);
  for (const b of document.querySelectorAll('[data-mode]')) b.addEventListener('click', () => setMode(b.dataset.mode));

  document.addEventListener('keydown', onKey);
  window.addEventListener('resize', () => { if (state.guides.length) renderMap(); });

  try {
    const prereq = await fetch('model/lindel_prereq.json')
      .then((r) => { if (!r.ok) throw new Error(`prereq ${r.status}`); return r.json(); });
    const bin = atob(WEIGHTS_B64);
    const bytes = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    state.lindel = new LindelModel(bytes.buffer, prereq);
  } catch (err) {
    status(`Could not load the Lindel model (${err.message}). Reload to try again.`, 'error');
    return;
  }
  runGene();
}

function bindSeg(sel, key, after) {
  for (const b of document.querySelectorAll(sel)) {
    b.addEventListener('click', () => {
      state[key] = b.dataset[key];
      for (const o of document.querySelectorAll(sel)) o.setAttribute('aria-pressed', String(o.dataset[key] === state[key]));
      after();
    });
  }
}

function setMode(mode) {
  for (const b of document.querySelectorAll('[data-mode]')) b.setAttribute('aria-selected', String(b.dataset.mode === mode));
  $('panel-manual').hidden = mode !== 'manual';
  $('design-form').hidden = mode !== 'gene';
  if (mode === 'manual') $('scroll').scrollTop = 0;
}

function status(msg, kind) { const n = $('status'); n.textContent = msg; n.dataset.kind = kind || ''; }

/* ------------------------------------------------------------- failures */
/*
 * A failed lookup used to show up only in the small status line while the
 * previous gene's map and table stayed on screen, so it read as if nothing
 * had happened. Failures now take over the pane: the results are hidden,
 * the stale map is cleared, and the reason is stated at full size.
 */
function failure(err, ctx = {}) {
  const raw = String(err && err.message ? err.message : err);
  const box = $('failbox');
  box.innerHTML = '';

  let title = 'That did not work';
  const msg = el('p', 'msg');
  const hints = [];
  const sym = ctx.symbol || '';
  const species = ($('species').selectedOptions[0] || {}).textContent || ctx.species || 'this species';

  const notFound = /no valid lookup found for symbol/i.test(raw) || /\b404\b/.test(raw);
  const noCoding = /no protein-coding transcript/i.test(raw);
  const offline  = /could not reach|network|failed to fetch/i.test(raw);

  if (notFound) {
    title = 'Gene not found';
    msg.append('Ensembl has no gene called ', Object.assign(el('b'), { textContent: sym || '—' }),
               ` in ${species}.`);
    hints.push(['Check the spelling, and the species — it is set to ', species, '.']);
    hints.push(['An Ensembl gene or transcript ID works in this box too, if you have one.']);
    hints.push(['Not in Ensembl at all? Switch to ', 'Paste', ' and give the coding sequence directly.']);
  } else if (noCoding) {
    title = 'No protein-coding transcript';
    msg.textContent = raw;
    hints.push(['Ensembl lists this gene, but not a coding transcript for ', species,
                '. It may be a pseudogene or non-coding, or annotated only in another species.']);
  } else if (offline) {
    title = 'Could not reach Ensembl';
    msg.textContent = 'The request to rest.ensembl.org did not complete.';
    hints.push(['Check your connection and press ', 'Design', ' again.']);
    hints.push(['Ensembl also has short outages; if it persists, try again in a few minutes.']);
  } else {
    msg.textContent = raw;
  }
  box.append(el('h2', '', title), msg);

  if (hints.length) {
    const ul = el('ul');
    for (const parts of hints) {
      const li = el('li');
      parts.forEach((t, i) => li.append(i % 2 ? Object.assign(el('b'), { textContent: t }) : t));
      ul.append(li);
    }
    box.append(ul);
  }

  box.hidden = false;
  $('results').hidden = true;
  clearGeneBar();
  status(raw, 'error');
  $('scroll').scrollTop = 0;

  if (notFound && sym) offerAlternatives(sym, $('species').value, box);
}

/*
 * A symbol that misses here usually either lost or gained a trailing digit in
 * a nomenclature update, or exists under the same name in another species and
 * the wrong one is selected. Check both and offer what actually resolves —
 * every suggestion shown here has been verified against Ensembl first, so it
 * never sends the user to a second dead end.
 */
async function offerAlternatives(symbol, current, box) {
  const line = el('p', 'msg looking', `Looking for ${symbol} elsewhere in Ensembl…`);
  box.append(line);

  // Nomenclature moved inconsistently gene by gene, so this is a guess and is
  // verified below before being offered.
  const alt = /\d$/.test(symbol) ? symbol.replace(/\d+$/, '') : `${symbol}1`;
  let altOk = false, hits = [];
  try {
    [altOk, hits] = await Promise.all([
      alt && alt !== symbol ? symbolResolves(current, alt) : false,
      findSpeciesWithSymbol(symbol, current),
    ]);
  } catch { line.remove(); return; }
  if (box.querySelector('.looking') !== line) return;   // a newer failure replaced this one

  // The gene may simply go by another name here. Ask a species that has it.
  let orth = null;
  if (hits.length) {
    try { orth = await findOrtholog(hits[0].id, symbol, current); } catch { /* no homology */ }
    if (box.querySelector('.looking') !== line) return;
  }

  const row = el('div', 'swap');
  const orthName = orth ? orth.name.toLowerCase() : null;
  if (orth && orthName !== symbol.toLowerCase()) {
    const b = el('button', 'btn primary', `${orth.name} — the ${speciesLabel()} gene`);
    b.type = 'button';
    b.addEventListener('click', () => { $('gene').value = orth.name; runGene(); });
    row.append(b);
  }
  if (altOk && alt.toLowerCase() !== orthName) {   // the ortholog may be the same gene
    const b = el('button', 'btn', alt);
    b.type = 'button';
    b.addEventListener('click', () => { $('gene').value = alt; runGene(); });
    row.append(b);
  }
  for (const sp of hits) {
    const b = el('button', 'btn', `${symbol} in ${sp.label.split(' — ')[0]}`);
    b.type = 'button';
    b.addEventListener('click', () => { $('species').value = sp.id; runGene(); });
    row.append(b);
  }

  if (!row.children.length) {
    line.textContent = `${symbol} is not under that name in any other species here either.`;
    return;
  }
  line.textContent = orth ? `${speciesLabel()} calls this gene something else:`
    : altOk && hits.length ? 'A near match exists, here and elsewhere:'
    : altOk ? `${alt} does exist in ${speciesLabel()}:`
    : `${symbol} does exist in ${hits.length === 1 ? 'another species' : `${hits.length} other species`}:`;
  box.append(row);
}

function speciesLabel() {
  return (($('species').selectedOptions[0] || {}).textContent || '').split(' — ')[0];
}

function clearFailure() { $('failbox').hidden = true; $('results').hidden = false; }

/* Drop the previous gene's identity and map so a failure never leaves the
   wrong gene named at the top of the page. */
function clearGeneBar() {
  $('gene-name').textContent = '—';
  $('gene-facts').innerHTML = '';
  $('map').innerHTML = '';
  $('integrity').hidden = true;
  $('dom-dd').hidden = true;
  $('transcript-row').hidden = true;
  state.model = null; state.guides = []; state.ranked = []; state.pairs = [];
  state.sel = null; state.expanded = null;
}

/* ------------------------------------------------------------- data paths */

async function runGene() {
  const species = $('species').value, symbol = $('gene').value.trim();
  if (!symbol) { failure(new Error('Enter a gene symbol to design against.')); return; }
  $('go').disabled = true;
  status(`Looking up ${symbol}…`, 'busy');
  try {
    const { gene, transcripts } = await lookupGene(species, symbol);
    state.gene = gene; state.transcripts = transcripts; state.manual = null;
    const chosen = pickTranscript(transcripts);
    const sel = $('transcript');
    sel.innerHTML = '';
    for (const t of transcripts.slice().sort((a, b) => cdsLengthOf(b) - cdsLengthOf(a))) {
      sel.append(new Option(`${t.id}${t.is_canonical === 1 ? ' ✓' : ''} · ${Math.floor(cdsLengthOf(t) / 3) - 1} aa`, t.id));
    }
    sel.value = chosen.id;
    $('transcript-row').hidden = transcripts.length < 2;
    await reanalyseTranscript();
  } catch (err) {
    failure(err, { symbol });
  } finally { $('go').disabled = false; }
}

async function reanalyseTranscript() {
  const t = state.transcripts.find((x) => x.id === $('transcript').value);
  if (!t) return;
  status('Fetching sequence and domains…', 'busy');
  try {
    const model = await buildTranscriptModel(t);
    state.transcript = t; state.model = model; state.domains = model.domains;
    state.selected = new Set(defaultDomainSelection(model.domains));
    renderHeader(); renderDomains(); analyse();
  } catch (err) { failure(err, { symbol: $('gene').value.trim() }); }
}

function runManual() {
  const raw = $('manual-seq').value.replace(/^>.*$/gm, '').replace(/[^A-Za-z]/g, '').toUpperCase();
  if (!/^[ACGT]+$/.test(raw)) { failure(new Error('The sequence must contain only A, C, G and T.')); return; }
  if (raw.length < 120) { failure(new Error('Paste at least 120 bp of coding sequence.')); return; }

  const L = raw.length;
  const cdsIdx = new Int32Array(L); for (let i = 0; i < L; i++) cdsIdx[i] = i;
  const doms = [];
  for (const line of $('manual-domains').value.split('\n')) {
    const m = line.match(/^\s*([^,\t]+)[,\t]\s*(\d+)\s*[-,\t]\s*(\d+)\s*$/);
    if (m) doms.push({ key: `manual:${doms.length}`, source: 'manual', accession: '', interpro: '', name: m[1].trim(), start: +m[2], end: +m[3], preferred: true });
  }
  state.model = {
    seq: raw, rc: revcomp(raw), L, strand: 1, tStart: 1, tEnd: L, chrom: 'pasted',
    exons: [{ lo: 0, hi: L - 1, number: 1 }], cdsIdx, exonAt: new Int32Array(L).fill(1),
    cdsLo: 0, cdsHi: L - 1, cdsLength: L, proteinLength: Math.floor(L / 3),
    toGenomic: (x) => x + 1, integrity: { ok: true, inFrame: L % 3 === 0 }, domains: doms,
  };
  state.gene = { display_name: $('manual-name').value.trim() || 'pasted sequence', description: '' };
  state.transcript = { id: 'pasted CDS' };
  state.domains = doms; state.selected = new Set(doms.map((d) => d.key)); state.manual = true;
  $('transcript-row').hidden = true;
  renderHeader(); renderDomains(); analyse();
}

/* --------------------------------------------------------------- nuclease */

/** The nuclease the controls currently describe, or null if a custom PAM is unusable. */
function currentNuclease() {
  const v = $('nuclease').value;
  if (v !== 'custom') return NUCLEASES.find((n) => n.id === v) || DEFAULT_NUCLEASE;
  const pam = $('custom-pam').value.trim().toUpperCase();
  if (!isValidPam(pam)) return null;
  // A custom PAM assumes the usual Cas9 geometry: 20 nt spacer, cut 3 nt from the PAM.
  return { id: 'custom', pam, spacer: 20, label: `Custom — ${pam}` };
}

function onNuclease() {
  const custom = $('nuclease').value === 'custom';
  $('custom-pam').hidden = !custom;
  if (custom && !$('custom-pam').value.trim()) { $('custom-pam').focus(); return; }
  const n = currentNuclease();
  if (!n) {
    status('That PAM is not usable. Write it in IUPAC codes, 2–8 long — NGG, NRN, NNGRRT.', 'error');
    return;
  }
  state.nuclease = n;
  renderNucleaseNote();
  if (state.model) analyse();
}

/*
 * The rules in this tool were derived with SpCas9 and NGG. The Lindel window is
 * defined by the cut, so the prediction itself still applies to any Cas9 that
 * cuts 3 nt from its PAM — but the Lindel > 75 threshold was calibrated on
 * SpCas9 data, and that is worth saying out loud rather than burying.
 */
function renderNucleaseNote() {
  const n = state.nuclease;
  const box = $('nuclease-note');
  if (n.pam === 'NGG' && n.spacer === 20) { box.hidden = true; return; }
  box.innerHTML = '';
  box.append(
    el('b', null, `${n.label}. `),
    document.createTextNode(
      `Lin et al. derived these rules with SpCas9 (NGG). The cut still sits 3 nt from the PAM, so Lindel's `
      + `window is unchanged and its prediction applies — but the Lindel ≥ ${RULES.LINDEL_STRONG} threshold was `
      + `calibrated on SpCas9 data, so treat the tiers as a guide rather than the published rule. `
      + `Off-target risk also rises with a relaxed PAM: check the shortlist in CRISPOR.`));
  box.hidden = false;
}

/* ---------------------------------------------------------------- analyse */

async function analyse() {
  const t0 = performance.now();
  const token = ++state.run;                 // a newer run supersedes this one
  const guides = enumerateGuides(state.model, state.nuclease);
  const pamOk = contextPamChecker(state.nuclease);

  // A relaxed PAM such as NRN matches eight times as many sites as NGG. Scoring
  // them in one pass locks the page for seconds, so yield between chunks.
  const CHUNK = 300;
  for (let i = 0; i < guides.length; i++) {
    const g = guides[i];
    const p = state.lindel.predict(g.context, pamOk);
    g.lindel = p.error ? 0 : p.frameshift * 100;
    g.outcomes = p.error ? [] : state.lindel.topClasses(p.classes, 6);
    if (i % CHUNK === CHUNK - 1 && i + 1 < guides.length) {
      status(`scoring ${i + 1} of ${guides.length} sites…`, '');
      await new Promise((r) => setTimeout(r, 0));
      if (state.run !== token) return;
    }
  }
  if (state.run !== token) return;
  const selected = state.domains.filter((d) => state.selected.has(d.key));
  for (const g of guides) scoreGuide(g, selected, state.route);
  state.guides = guides;
  state.ranked = rankGuides(guides);
  state.pairs = suggestPairs(guides);
  state.sel = null; state.expanded = null;

  renderSummary(); renderMap(); renderPairs(); renderTable();
  const nA = guides.filter((g) => g.tier === 'A').length;
  const pam = state.nuclease.pam;
  status(`${guides.length} ${pam} sites · ${Math.round(performance.now() - t0)} ms`, nA ? 'ok' : 'warn');
}

/* -------------------------------------------------------------- rendering */

function renderHeader() {
  clearFailure();
  const m = state.model;
  $('gene-name').textContent = state.gene.display_name;
  const f = $('gene-facts');
  f.innerHTML = '';
  const add = (k, v) => { const s = el('span'); s.append(el('b', null, k), document.createTextNode(v)); f.append(s); };
  add('aa', String(m.proteinLength));
  add('cds', `${m.cdsLength} nt`);
  add('exons', String(m.exons.filter((e) => e.hi >= m.cdsLo && e.lo <= m.cdsHi).length));
  if (!state.manual) add('locus', `${m.chrom}:${m.tStart.toLocaleString()}–${m.tEnd.toLocaleString()} ${m.strand === 1 ? '+' : '−'}`);
  if (!state.manual) add('tx', state.transcript.id);

  const w = $('integrity');
  if (!state.manual && !m.integrity.ok) {
    w.hidden = false;
    w.innerHTML = `<b>Gene model mismatch.</b> The CDS rebuilt from exon coordinates (${m.integrity.rebuiltLength} nt) does not match Ensembl's CDS (${m.integrity.cdsLength} nt). Amino-acid positions and domain assignments for this transcript may be wrong — try another transcript before ordering.`;
  } else if (!m.integrity.inFrame) {
    w.hidden = false;
    w.innerHTML = '<b>Frame warning.</b> This CDS length is not a multiple of 3, so amino-acid positions are approximate.';
  } else w.hidden = true;
}

function renderDomains() {
  const box = $('domains'), dd = $('dom-dd');
  box.innerHTML = '';
  dd.hidden = false;
  if (!state.domains.length) {
    $('dom-sum').textContent = 'No domains';
    box.append(el('p', 'dd-note', state.manual
      ? 'Add domains above as "name, start-end" to apply rules 1 and 2.'
      : 'Ensembl returned no protein domains for this translation. Guides are ranked on Lindel score and position in the CDS only — rules 1 and 2 cannot be applied.'));
    return;
  }
  for (const d of state.domains) {
    const row = el('label', 'dom-row');
    const cb = el('input'); cb.type = 'checkbox'; cb.checked = state.selected.has(d.key);
    cb.addEventListener('change', () => {
      if (cb.checked) state.selected.add(d.key); else state.selected.delete(d.key);
      analyse(); renderDomSummary();
    });
    row.append(cb);
    const main = el('div', 'dom-main');
    const top = el('div', 'dom-top');
    top.append(el('span', `src${d.preferred ? ' key' : ''}`, d.source), el('span', 'dom-name', d.name));
    main.append(top, el('div', 'dom-sub', `${d.start}–${d.end} aa · N-half ${d.start}–${Math.round(d.start + (d.end - d.start) / 2)}${d.interpro ? ` · ${d.interpro}` : ''}`));
    row.append(main);
    box.append(row);
  }
  box.append(el('p', 'dd-note', 'Overlapping annotations of the same domain are collapsed to one, preferring SMART. Disorder and low-complexity predictions are left out.'));
  renderDomSummary();
}

function renderDomSummary() {
  const sel = state.domains.filter((d) => state.selected.has(d.key));
  $('dom-sum').textContent = sel.length === 0 ? 'No domain selected'
    : sel.length === 1 ? `${sel[0].name} ${sel[0].start}–${sel[0].end}`
    : `${sel.length} domains`;
}

function renderSummary() {
  const t = { A: 0, B: 0, C: 0, D: 0, X: 0 };
  for (const g of state.guides) t[g.tier]++;
  const best = state.ranked[0];
  const s = $('sumstrip');
  s.innerHTML = '';
  const stat = (v, k, tone) => { const d = el('div', `stat${tone ? ' ' + tone : ''}`); d.append(el('div', 'stat-v', v), el('div', 'stat-k', k)); s.append(d); };
  stat(String(t.A), 'tier A', t.A ? 'good' : 'warn');
  stat(String(t.B), 'tier B');
  stat(best ? best.lindel.toFixed(0) : '—', 'best Lindel', best && best.lindel >= RULES.LINDEL_STRONG ? 'good' : 'warn');
  stat(String(state.guides.length), `${state.nuclease.pam} sites`);
  const msg = t.A >= 2 ? 'Two independent tier-A guides are available. The paper reached up to 100% penetrance with two guides while keeping dysmorphic embryos under 5%.'
    : t.A === 1 ? 'One guide meets every rule. Pair it with the best tier-B guide, or inject it alone — a single well-chosen guide was often enough.'
    : t.B ? 'No guide clears all the rules. The tier-B sites below are the closest; each names the rule it misses.'
    : 'Nothing here clears the thresholds. Try a different domain, a paralog, or switch to the synthetic route if you are on T7.';
  s.append(el('div', 'advice', msg));
}

const TIER_FILL = { A: 'var(--tier-a)', B: 'var(--tier-b)', C: 'var(--tier-c)' };

function renderMap() {
  const m = state.model, host = $('map');
  host.innerHTML = '';
  const W = Math.max(560, host.clientWidth || 900), H = 112;
  const padL = 10, padR = 10, span = Math.max(1, m.proteinLength);
  const x = (aa) => padL + ((aa - 1) / span) * (W - padL - padR);

  const svg = ns('svg', { viewBox: `0 0 ${W} ${H}`, width: '100%', height: String(H), role: 'img' });
  svg.setAttribute('aria-label', `${state.gene.display_name}: ${m.proteinLength} amino acids, ${state.guides.length} candidate guide sites.`);

  // exon track
  const yE = 62, hE = 15;
  svg.append(ns('rect', { x: padL, y: yE, width: W - padL - padR, height: hE, rx: 2.5, fill: 'var(--track)' }));
  let i = 0;
  for (const ex of m.exons) {
    const lo = Math.max(ex.lo, m.cdsLo), hi = Math.min(ex.hi, m.cdsHi);
    if (hi < lo) continue;
    const a = m.cdsIdx[lo], b = m.cdsIdx[hi];
    if (a < 0 || b < 0) continue;
    const aa1 = Math.floor(a / 3) + 1, aa2 = Math.floor(b / 3) + 1;
    svg.append(ns('rect', { x: x(aa1), y: yE, width: Math.max(1, x(aa2) - x(aa1)), height: hE, fill: i % 2 ? 'var(--exon-b)' : 'var(--exon-a)' }));
    i++;
  }

  // domains: N-terminal half solid in the accent, C-terminal half tinted
  const yD = 82, hD = 12;
  for (const d of state.domains) {
    if (!state.selected.has(d.key)) continue;
    const mid = d.start + (d.end - d.start) / 2;
    svg.append(ns('rect', { x: x(d.start), y: yD, width: Math.max(2, x(mid) - x(d.start)), height: hD, fill: 'var(--accent)' }));
    svg.append(ns('rect', { x: x(mid), y: yD, width: Math.max(1, x(d.end) - x(mid)), height: hD, fill: 'var(--accent-soft)' }));
    svg.append(ns('rect', { x: x(d.start), y: yD, width: Math.max(2, x(d.end) - x(d.start)), height: hD, fill: 'none', stroke: 'var(--accent)', 'stroke-width': 1 }));
    if (x(d.end) - x(d.start) > 70) {
      const tx = ns('text', { x: x(d.start) + 4, y: yD + 9, class: 'dlabel' });
      tx.textContent = d.name.length > 26 ? d.name.slice(0, 25) + '…' : d.name;
      svg.append(tx);
    }
  }

  // guide markers, one row per tier, best drawn last
  const rows = { C: 44, B: 29, A: 14 };
  const shown = state.guides.filter((g) => rows[g.tier] !== undefined)
    .sort((a, b) => ({ C: 0, B: 1, A: 2 }[a.tier] - { C: 0, B: 1, A: 2 }[b.tier]));
  for (const g of shown) {
    const gx = x(g.aaPos), gy = rows[g.tier];
    const tri = ns('path', {
      d: `M${gx - 4},${gy} L${gx + 4},${gy} L${gx},${gy + 8} Z`,
      fill: TIER_FILL[g.tier], stroke: 'var(--surface)', 'stroke-width': 0.7,
      class: `gmark${state.sel === g ? ' sel' : ''}`, tabindex: '0', role: 'button',
    });
    const tt = ns('title', {});
    tt.textContent = `${g.protospacer} ${g.pam} (${g.strandRel}) · tier ${g.tier} · Lindel ${g.lindel.toFixed(0)} · aa ${g.aaPos}${g.domain ? ` · ${g.domainHalf}-half of ${g.domain.name}` : ''}`;
    tri.append(tt);
    tri.addEventListener('click', () => select(g, { scroll: true, expand: true }));
    tri.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); select(g, { scroll: true, expand: true }); } });
    svg.append(tri);
  }

  // axis
  const step = niceStep(m.proteinLength);
  for (let aa = step; aa < m.proteinLength; aa += step) {
    svg.append(ns('line', { x1: x(aa), y1: yE, x2: x(aa), y2: yE + hE, stroke: 'var(--surface)', 'stroke-dasharray': '2 3' }));
    const tx = ns('text', { x: x(aa), y: yE - 4, class: 'axis', 'text-anchor': 'middle' });
    tx.textContent = String(aa); svg.append(tx);
  }
  const a = ns('text', { x: padL, y: yE - 4, class: 'axis' }); a.textContent = 'N';
  const b = ns('text', { x: W - padR, y: yE - 4, class: 'axis', 'text-anchor': 'end' }); b.textContent = `C · ${m.proteinLength} aa`;
  svg.append(a, b);
  host.append(svg);
}

function niceStep(n) {
  const raw = n / 8, pow = Math.pow(10, Math.floor(Math.log10(raw)));
  for (const mu of [1, 2, 2.5, 5, 10]) if (raw <= mu * pow) return Math.max(10, Math.round(mu * pow));
  return Math.max(10, Math.round(10 * pow));
}

function renderPairs() {
  const wrap = $('pairs-wrap'), host = $('pairs');
  host.innerHTML = '';
  wrap.hidden = !state.pairs.length;
  if (!state.pairs.length) return;
  state.pairs.forEach((p, i) => {
    const c = el('div', `pair${i === 0 ? ' best' : ''}`);
    const h = el('div', 'pair-h');
    h.append(el('span', 'pair-t', i === 0 ? 'Recommended' : `Alternative ${i}`), el('span', 'pair-s', `${p.spacing} bp apart`));
    c.append(h);
    for (const g of [p.a, p.b]) {
      const r = el('div', 'pg');
      r.append(tierTag(g.tier));
      const s = el('code', 'seq');
      s.append(document.createTextNode(g.protospacer), el('span', 'pam', g.pam));
      r.append(s, el('span', 'pair-s', `aa ${g.aaPos}`));
      r.addEventListener('click', () => select(g, { scroll: true, expand: true }));
      c.append(r);
    }
    c.append(el('div', 'pair-w', p.reasons.join(' · ')));
    host.append(c);
  });
}

function tierTag(t) { return el('span', `tier ${t}`, t); }

function visible() {
  if (state.filter === 'AB') return state.ranked.filter((g) => g.tier === 'A' || g.tier === 'B');
  if (state.filter === 'ABC') return state.ranked.filter((g) => ['A', 'B', 'C'].includes(g.tier));
  return state.ranked;
}

/** Short flag chips; the full sentences live in the expanded detail row. */
function chipsFor(g) {
  const out = [];
  if (!g.domain) out.push(['no domain', 'w']);
  else if (g.domainHalf === 'C') out.push(['C-half', 'w']);
  if (g.lindel < RULES.LINDEL_STRONG) out.push([`Lindel<${RULES.LINDEL_STRONG}`, 'w']);
  if (g.cdsFraction > RULES.CDS_TAIL_WARN) out.push(["3' end", 'w']);
  if (state.route === 't7' && g.t7Subs === 2) out.push(['no 5′G', 'w']);
  if (g.polyT) out.push(['TTTT', 'w']);
  if (g.spansJunction) out.push(['junction', '']);
  if (!out.length) out.push(['clears every rule', 'ok']);
  return out;
}

function renderTable() {
  const tb = $('guide-rows');
  tb.innerHTML = '';
  const rows = visible().slice(0, 400);
  state.rows = rows;
  $('table-count').textContent = `${visible().length} of ${state.guides.length} shown`;
  if (!rows.length) {
    const tr = el('tr'), td = el('td', null, 'Nothing in this filter.');
    td.colSpan = 10; td.style.color = 'var(--muted)'; tr.append(td); tb.append(tr);
    return;
  }
  rows.forEach((g, i) => {
    const tr = el('tr', 'g');
    tr.dataset.i = String(i);
    tr.append(el('td', 'mono', String(i + 1)));
    const tdT = el('td'); tdT.append(tierTag(g.tier)); tr.append(tdT);
    const tdS = el('td');
    const code = el('code', 'seq');
    code.append(document.createTextNode(g.protospacer), el('span', 'pam', g.pam));
    tdS.append(code); tr.append(tdS);
    tr.append(el('td', 'mono', g.strandRel));
    const tdL = el('td');
    const lin = el('span', 'lin');
    const bar = el('i'); bar.style.width = `${Math.max(4, Math.min(92, g.lindel * 0.92))}px`;
    bar.dataset.s = String(g.lindel >= RULES.LINDEL_STRONG);
    lin.append(bar, el('span', 'mono', g.lindel.toFixed(0)));
    tdL.append(lin); tr.append(tdL);
    tr.append(el('td', 'mono', String(g.score)));
    tr.append(el('td', 'mono', String(g.aaPos)));
    tr.append(el('td', 'mono', String(g.exon)));
    const tdD = el('td');
    if (g.domain) {
      tdD.append(document.createTextNode(g.domain.name.length > 22 ? g.domain.name.slice(0, 21) + '…' : g.domain.name));
      tdD.append(el('span', `half-${g.domainHalf}`, ` ${g.domainHalf}`));
    } else { const s = el('span', null, '—'); s.style.color = 'var(--muted)'; tdD.append(s); }
    tr.append(tdD);
    const tdF = el('td');
    const chips = el('div', 'chips');
    for (const [txt, cls] of chipsFor(g)) chips.append(el('span', `chip ${cls}`, txt));
    tdF.append(chips); tr.append(tdF);
    tr.addEventListener('click', () => select(g, { toggle: true }));
    tb.append(tr);
  });
  if (state.sel && rows.includes(state.sel)) paintSelection();
}

/* ---------------------------------------------------- selection + details */

/**
 * Move the cursor to a guide.
 *
 * `expand` forces the detail open (clicking a map marker or a pair), `toggle`
 * flips it (clicking the row, or Enter). With neither, the detail pane simply
 * follows the cursor if one was already open, so you can arrow through guides
 * and read each one without reopening it.
 */
function select(g, { scroll = false, expand = false, toggle = false } = {}) {
  if (!state.rows.includes(g)) {
    state.filter = 'all';
    for (const o of document.querySelectorAll('[data-filter]')) o.setAttribute('aria-pressed', String(o.dataset.filter === 'all'));
    renderTable();
  }
  const same = state.sel === g;
  state.sel = g;
  if (expand) state.expanded = g;
  else if (toggle) state.expanded = (same && state.expanded === g) ? null : g;
  else if (state.expanded) state.expanded = g;

  paintSelection();
  renderMap();
  if (scroll) {
    const tr = document.querySelector(`#guide-rows tr.g[data-i="${state.rows.indexOf(g)}"]`);
    if (tr) tr.scrollIntoView({ behavior: 'smooth', block: 'center' });
  }
}

function paintSelection() {
  for (const d of document.querySelectorAll('#guide-rows tr.det')) d.remove();
  for (const tr of document.querySelectorAll('#guide-rows tr.g')) {
    const g = state.rows[+tr.dataset.i];
    tr.classList.toggle('sel', g === state.sel);
    if (g === state.expanded) tr.after(detailRow(g));
  }
}

function detailRow(g) {
  const tr = el('tr', 'det');
  const td = el('td'); td.colSpan = 10;
  const box = el('div', 'det-in');

  const left = el('div');
  left.append(el('div', 'det-h', 'Target context · 60 bp, cut marked'));
  const ctx = el('div', 'ctx');
  const c = g.context;
  ctx.append(el('span', 'up', c.slice(0, 13)));
  ctx.append(el('span', 'pr', c.slice(13, 30)));
  ctx.append(el('span', 'cut'));
  ctx.append(el('span', 'pr', c.slice(30, 33)));
  ctx.append(el('span', 'pm', c.slice(33, 36)));
  ctx.append(el('span', 'dn', c.slice(36)));
  left.append(ctx);

  const notes = el('ul', 'notes');
  for (const n of (g.notes.length ? g.notes : ['Clears every rule that applies on this route.'])) notes.append(el('li', null, n));
  left.append(notes);

  const ol = el('div', 'oligo');
  ol.append(el('div', 'det-h', state.route === 't7'
    ? `T7 IVT template · ${T7_PROMOTER} + GG-N18 + ${SCAFFOLD_OVERLAP}`
    : 'Order as a synthetic guide · 20 nt protospacer'));
  ol.append(el('code', null, state.route === 't7' ? g.ivtOligo : g.protospacer));
  left.append(ol);

  const right = el('div');
  right.append(el('div', 'det-h', 'Predicted repair outcomes · Lindel'));
  const out = el('div', 'out');
  const top = g.outcomes || [];
  const max = top.length ? top[0].freq : 1;
  for (const o of top) {
    const r = el('div', 'out-r');
    r.append(el('span', null, outcomeLabel(o.cls)));
    const bar = el('i'); bar.style.width = `${Math.max(2, (o.freq / max) * 100)}%`;
    const holder = el('span'); holder.append(bar);
    r.append(holder, el('span', null, `${(o.freq * 100).toFixed(1)}%`));
    out.append(r);
  }
  if (!top.length) out.append(el('div', 'dom-sub', 'No prediction available.'));
  right.append(out);
  right.append(el('div', 'pair-w', `Frameshift total ${g.lindel.toFixed(1)}% · GC ${g.gc}% · cut at ${(g.cdsFraction * 100).toFixed(0)}% of the CDS · exon ${g.exon}${state.manual ? '' : ` · cut ${state.model.chrom}:${g.cutGenomic.toLocaleString()}`}`));

  box.append(left, right);
  td.append(box); tr.append(td);
  return tr;
}

/** Lindel class ids look like "-5+5" (deletion start+length), "1+AC" or "3". */
function outcomeLabel(cls) {
  let m = /^(-?\d+)\+(\d+)$/.exec(cls);
  if (m) return `Δ${m[2]} @ ${m[1]}`;
  m = /^(\d+)\+([ACGT]+)$/.exec(cls);
  if (m) return `+${m[2]}`;
  if (cls === '3') return '+≥3 nt';
  return cls;
}

function onKey(e) {
  if (e.key === 'Escape') { $('sheet').hidden = true; return; }
  const typing = /^(INPUT|TEXTAREA|SELECT)$/.test(e.target.tagName);
  if (e.key === '/' && !typing) { e.preventDefault(); $('gene').focus(); $('gene').select(); return; }
  if (typing || !state.rows.length) return;
  if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
    e.preventDefault();
    const i = state.sel ? state.rows.indexOf(state.sel) : -1;
    const n = Math.max(0, Math.min(state.rows.length - 1, i + (e.key === 'ArrowDown' ? 1 : -1)));
    select(state.rows[n], { scroll: true });
  } else if (e.key === 'Enter' && state.sel) {
    e.preventDefault();
    select(state.sel, { toggle: true });
  }
}

/* ----------------------------------------------------------------- export */

function exportCSV() {
  if (!state.model) return;
  const csv = toCSV(visible(), {
    gene: state.gene.display_name, species: state.manual ? 'pasted' : $('species').value,
    transcript: state.transcript.id, chrom: state.model.chrom,
    proteinLength: state.model.proteinLength, cdsLength: state.model.cdsLength,
  });
  sheet(`${state.gene.display_name.replace(/\W+/g, '_')}_gRNA_LinRules.csv`, csv);
}

function copyOligos() {
  const rows = visible().slice(0, 20);
  if (!rows.length) return;
  const t7 = state.route === 't7';
  const text = rows.map((g, i) =>
    `>${state.gene.display_name}_g${i + 1}|tier${g.tier}|aa${g.aaPos}|Lindel${g.lindel.toFixed(0)}\n${t7 ? g.ivtOligo : g.protospacer}`).join('\n');
  sheet(t7 ? `T7 IVT templates · ${T7_PROMOTER} + GG-N18 + ${SCAFFOLD_OVERLAP}` : 'Synthetic gRNA protospacers · 20 nt', text);
}

function sheet(title, text) {
  $('sheet-title').textContent = title;
  $('sheet-text').value = text;
  $('sheet').hidden = false;
  $('sheet-text').focus(); $('sheet-text').select();
}

async function copyFromSheet() {
  const b = $('sheet-copy');
  try { await navigator.clipboard.writeText($('sheet-text').value); b.textContent = 'Copied'; }
  catch { b.textContent = 'Select and copy'; }
  setTimeout(() => { b.textContent = 'Copy'; }, 1800);
}

boot().catch((err) => {
  console.error(err);
  const n = $('status');
  if (n) { n.textContent = `Something went wrong starting up: ${err.message}`; n.dataset.kind = 'error'; }
});
