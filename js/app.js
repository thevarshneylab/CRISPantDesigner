import { LindelModel } from './lindel.js';
import WEIGHTS_B64 from '../model/lindel_weights.js';
import { SPECIES, lookupGene, pickTranscript, cdsLengthOf, buildTranscriptModel, defaultDomainSelection, revcomp } from './ensembl.js';
import { enumerateGuides, scoreGuide, rankGuides, suggestPairs, toCSV, RULES, T7_PROMOTER, SCAFFOLD_OVERLAP } from './rules.js';

const $ = (id) => document.getElementById(id);
const el = (tag, cls, text) => { const n = document.createElement(tag); if (cls) n.className = cls; if (text != null) n.textContent = text; return n; };

const state = {
  lindel: null,
  gene: null, transcripts: [], transcript: null, model: null,
  domains: [], selected: new Set(), guides: [], ranked: [], pairs: [],
  filter: 'AB', manual: null, route: 'synthetic',
};

const ROUTE_NOTE = {
  synthetic: 'The paper recommends synthetic guides: T7 forces the 5′-GG(N)<sub>18</sub>NGG rule, which rules out most targets. Rule 5 is off.',
  t7: 'Rule 5 is on: targets need at least one G in the first two bases, and a TTTT run is excluded because it stops T7.',
};

/* ------------------------------------------------------------------ boot */

async function boot() {
  const sel = $('species');
  for (const s of SPECIES) sel.append(new Option(s.label, s.id));
  sel.value = 'danio_rerio';

  $('design-form').addEventListener('submit', (e) => { e.preventDefault(); runGene(); });
  $('manual-form').addEventListener('submit', (e) => { e.preventDefault(); runManual(); });
  $('transcript').addEventListener('change', () => reanalyseTranscript());
  $('export-csv').addEventListener('click', exportCSV);
  $('copy-oligos').addEventListener('click', copyOligos);
  for (const b of document.querySelectorAll('[data-filter]')) {
    b.addEventListener('click', () => { state.filter = b.dataset.filter; syncFilterButtons(); renderTable(); });
  }
  for (const b of document.querySelectorAll('[data-mode]')) {
    b.addEventListener('click', () => setMode(b.dataset.mode));
  }
  for (const b of document.querySelectorAll('[data-route]')) {
    b.addEventListener('click', () => {
      state.route = b.dataset.route;
      for (const o of document.querySelectorAll('[data-route]')) o.setAttribute('aria-pressed', String(o.dataset.route === state.route));
      $('route-note').innerHTML = ROUTE_NOTE[state.route];
      if (state.model) analyse();
    });
  }

  status('Loading the Lindel repair-outcome model…', 'busy');
  try {
    const prereq = await fetch('model/lindel_prereq.json')
      .then((r) => { if (!r.ok) throw new Error(`prereq ${r.status}`); return r.json(); });
    const bin = atob(WEIGHTS_B64);
    const bytes = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    state.lindel = new LindelModel(bytes.buffer, prereq);
  } catch (err) {
    status(`Could not load the Lindel model (${err.message}). Reload the page to try again.`, 'error');
    return;
  }
  status('Model ready.', 'ok');
  runGene();  // open on a worked example from the paper
}

function setMode(mode) {
  for (const b of document.querySelectorAll('[data-mode]')) b.setAttribute('aria-selected', String(b.dataset.mode === mode));
  $('panel-gene').hidden = mode !== 'gene';
  $('panel-manual').hidden = mode !== 'manual';
}

function status(msg, kind) {
  const n = $('status');
  n.textContent = msg;
  n.dataset.kind = kind || '';
}

/* ----------------------------------------------------------- gene pathway */

async function runGene() {
  const species = $('species').value;
  const symbol = $('gene').value.trim();
  if (!symbol) { status('Enter a gene symbol.', 'error'); return; }
  setBusy(true);
  status(`Looking up ${symbol} in Ensembl…`, 'busy');
  try {
    const { gene, transcripts } = await lookupGene(species, symbol);
    state.gene = gene; state.transcripts = transcripts; state.manual = null;
    const chosen = pickTranscript(transcripts);
    const sel = $('transcript');
    sel.innerHTML = '';
    for (const t of transcripts.slice().sort((a, b) => cdsLengthOf(b) - cdsLengthOf(a))) {
      const aa = Math.floor(cdsLengthOf(t) / 3) - 1;
      sel.append(new Option(`${t.id}${t.is_canonical === 1 ? '  (canonical)' : ''} — ${aa} aa`, t.id));
    }
    sel.value = chosen.id;
    $('transcript-row').hidden = false;
    await reanalyseTranscript();
  } catch (err) {
    status(err.message, 'error');
    $('results').hidden = true;
  } finally { setBusy(false); }
}

async function reanalyseTranscript() {
  const t = state.transcripts.find((x) => x.id === $('transcript').value);
  if (!t) return;
  setBusy(true);
  status(`Fetching sequence and domain annotation for ${t.id}…`, 'busy');
  try {
    const model = await buildTranscriptModel(t);
    state.transcript = t; state.model = model;
    state.domains = model.domains;
    state.selected = new Set(defaultDomainSelection(model.domains));
    renderGeneHeader();
    renderDomainPicker();
    analyse();
  } catch (err) {
    status(err.message, 'error');
  } finally { setBusy(false); }
}

/* --------------------------------------------------------- manual pathway */

function runManual() {
  const raw = $('manual-seq').value.replace(/^>.*$/gm, '').replace(/[^A-Za-z]/g, '').toUpperCase();
  if (!/^[ACGT]+$/.test(raw)) { status('The sequence must contain only A, C, G and T.', 'error'); return; }
  if (raw.length < 120) { status('Paste at least 120 bp of coding sequence.', 'error'); return; }
  if (raw.length % 3 !== 0) status(`Heads up: ${raw.length} bp is not a multiple of 3, so the reading frame may be off.`, 'warn');

  const L = raw.length;
  const cdsIdx = new Int32Array(L); for (let i = 0; i < L; i++) cdsIdx[i] = i;
  const model = {
    seq: raw, rc: revcomp(raw), L, strand: 1, tStart: 1, tEnd: L, chrom: 'pasted',
    exons: [{ lo: 0, hi: L - 1, number: 1, gStart: 1, gEnd: L }],
    cdsIdx, exonAt: new Int32Array(L).fill(1), cdsLo: 0, cdsHi: L - 1,
    cdsLength: L, proteinLength: Math.floor(L / 3),
    toGenomic: (x) => x + 1,
    integrity: { ok: true, manual: true },
    domains: [],
  };
  const doms = [];
  for (const line of $('manual-domains').value.split('\n')) {
    const m = line.match(/^\s*([^,\t]+)[,\t]\s*(\d+)\s*[-,\t]\s*(\d+)\s*$/);
    if (m) doms.push({ key: `manual:${doms.length}`, source: 'manual', accession: '', interpro: '', name: m[1].trim(), start: +m[2], end: +m[3], preferred: true });
  }
  model.domains = doms;
  state.gene = { display_name: $('manual-name').value.trim() || 'pasted sequence', description: '' };
  state.transcript = { id: 'pasted CDS' };
  state.model = model; state.domains = doms;
  state.selected = new Set(doms.map((d) => d.key));
  state.manual = true;
  $('transcript-row').hidden = true;
  renderGeneHeader();
  renderDomainPicker();
  analyse();
}

/* ----------------------------------------------------------- the analysis */

function analyse() {
  const m = state.model;
  const t0 = performance.now();
  const guides = enumerateGuides(m);
  for (const g of guides) {
    const p = state.lindel.predict(g.context);
    g.lindel = p.error ? 0 : p.frameshift * 100;
    g.outcomes = p.error ? [] : state.lindel.topClasses(p.classes, 5);
  }
  const selected = state.domains.filter((d) => state.selected.has(d.key));
  for (const g of guides) scoreGuide(g, selected, state.route);
  state.guides = guides;
  state.ranked = rankGuides(guides);
  state.pairs = suggestPairs(guides);
  const ms = Math.round(performance.now() - t0);

  $('results').hidden = false;
  renderSummary(ms);
  renderMap();
  renderPairs();
  syncFilterButtons();
  renderTable();
  const nA = guides.filter((g) => g.tier === 'A').length;
  status(`Scored ${guides.length} NGG sites in ${ms} ms — ${nA} meet every rule.`, nA ? 'ok' : 'warn');
}

/* -------------------------------------------------------------- rendering */

function renderGeneHeader() {
  const m = state.model, g = state.gene;
  $('gene-name').textContent = g.display_name;
  $('gene-desc').textContent = (g.description || '').replace(/\s*\[Source:.*$/, '') || (state.manual ? 'Pasted coding sequence' : '');
  const facts = $('gene-facts');
  facts.innerHTML = '';
  const add = (k, v) => { const d = el('div', 'fact'); d.append(el('dt', null, k), el('dd', null, v)); facts.append(d); };
  add('Transcript', state.transcript.id);
  add('Protein', `${m.proteinLength} aa`);
  add('CDS', `${m.cdsLength} nt`);
  add('Coding exons', String(m.exons.filter((e) => e.hi >= m.cdsLo && e.lo <= m.cdsHi).length));
  if (!state.manual) add('Locus', `${m.chrom}:${m.tStart.toLocaleString()}–${m.tEnd.toLocaleString()} (${m.strand === 1 ? '+' : '−'})`);

  const warn = $('integrity');
  if (!state.manual && !m.integrity.ok) {
    warn.hidden = false;
    warn.textContent = `The CDS rebuilt from exon coordinates (${m.integrity.rebuiltLength} nt) does not match Ensembl's CDS (${m.integrity.cdsLength} nt). Amino-acid positions and domain assignments for this transcript may be wrong — check another transcript before ordering.`;
  } else if (!state.manual && !m.integrity.inFrame) {
    warn.hidden = false;
    warn.textContent = 'This CDS length is not a multiple of 3 (an incomplete Ensembl annotation). Amino-acid positions are approximate.';
  } else warn.hidden = true;
}

function renderDomainPicker() {
  const box = $('domains');
  box.innerHTML = '';
  if (!state.domains.length) {
    box.append(el('p', 'muted', state.manual
      ? 'No domains entered. Add them above as "name, start-end" to apply the domain rules.'
      : 'Ensembl returned no protein domains for this translation. Guides are ranked on Lindel score and position in the CDS only — rules 1 and 2 cannot be applied.'));
    return;
  }
  for (const d of state.domains) {
    const id = `dom-${btoa(d.key).replace(/\W/g, '')}`;
    const row = el('label', 'domain-row');
    const cb = el('input'); cb.type = 'checkbox'; cb.id = id; cb.checked = state.selected.has(d.key);
    cb.addEventListener('change', () => {
      if (cb.checked) state.selected.add(d.key); else state.selected.delete(d.key);
      analyse();
    });
    row.append(cb);
    const body = el('span', 'domain-body');
    const title = el('span', 'domain-title');
    title.append(el('span', `src src-${d.preferred ? 'key' : 'other'}`, d.source), el('span', 'domain-name', d.name));
    body.append(title, el('span', 'domain-range', `${d.start}–${d.end} aa · N-half ${d.start}–${Math.round(d.start + (d.end - d.start) / 2)}`));
    row.append(body);
    if (d.interpro) {
      const a = el('a', 'ipr', d.interpro);
      a.href = `https://www.ebi.ac.uk/interpro/entry/InterPro/${d.interpro}/`;
      a.target = '_blank'; a.rel = 'noopener';
      a.addEventListener('click', (e) => e.stopPropagation());
      row.append(a);
    }
    box.append(row);
  }
}

function renderSummary(ms) {
  const tiers = { A: 0, B: 0, C: 0, D: 0, X: 0 };
  for (const g of state.guides) tiers[g.tier]++;
  const best = state.ranked[0];
  const tiles = $('tiles');
  tiles.innerHTML = '';
  const tile = (label, value, sub, tone) => {
    const d = el('div', `tile${tone ? ` tone-${tone}` : ''}`);
    d.append(el('div', 'tile-value', value), el('div', 'tile-label', label));
    if (sub) d.append(el('div', 'tile-sub', sub));
    tiles.append(d);
  };
  tile('Meet every rule', String(tiers.A), 'tier A', tiers.A ? 'good' : 'warn');
  tile('Usable with a caveat', String(tiers.B), 'tier B');
  tile('Sites scored', String(state.guides.length), `${ms} ms`);
  tile('Best Lindel', best ? best.lindel.toFixed(0) : '—', `threshold ${RULES.LINDEL_STRONG}`, best && best.lindel >= RULES.LINDEL_STRONG ? 'good' : 'warn');

  const adv = $('advice');
  adv.innerHTML = '';
  if (tiers.A >= 2) adv.append(el('p', null, 'Two independent tier-A guides are available. The paper reached up to 100% phenotypic penetrance with two guides while keeping dysmorphic embryos under 5%.'));
  else if (tiers.A === 1) adv.append(el('p', null, 'One guide meets every rule. Pair it with the best tier-B guide below, or inject it alone — a single well-chosen guide was often enough in the paper.'));
  else if (tiers.B) adv.append(el('p', null, 'No guide clears all five rules. The tier-B guides below are the closest; each one names the rule it misses so you can judge the trade-off.'));
  else adv.append(el('p', null, 'Nothing in this transcript clears the thresholds. Consider a different domain, a paralog, or a synthetic guide that is not bound by the 5\'-GG requirement.'));
}

const TIER_COLOR = { A: 'var(--tier-a)', B: 'var(--tier-b)', C: 'var(--tier-c)', D: 'var(--tier-d)', X: 'var(--tier-x)' };

function renderMap() {
  const m = state.model;
  const host = $('map');
  host.innerHTML = '';
  const W = Math.max(640, host.clientWidth || 900), H = 196;
  const padL = 14, padR = 14;
  const span = Math.max(1, m.proteinLength);
  const x = (aa) => padL + ((aa - 1) / span) * (W - padL - padR);

  const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
  svg.setAttribute('width', '100%'); svg.setAttribute('height', String(H));
  svg.setAttribute('role', 'img');
  svg.setAttribute('aria-label', `Map of ${state.gene.display_name}: ${m.proteinLength} amino acids, ${state.domains.filter(d=>state.selected.has(d.key)).length} selected domains and ${state.guides.length} candidate guide sites.`);
  const ns = (tag, attrs) => { const n = document.createElementNS('http://www.w3.org/2000/svg', tag); for (const k in attrs) n.setAttribute(k, attrs[k]); return n; };

  // Exon track, alternating shading, drawn in protein coordinates.
  const yE = 118, hE = 22;
  svg.append(ns('rect', { x: padL, y: yE, width: W - padL - padR, height: hE, rx: 3, fill: 'var(--track)' }));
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
  svg.append(ns('rect', { x: padL, y: yE, width: W - padL - padR, height: hE, rx: 3, fill: 'none', stroke: 'var(--line)' }));

  // Domain blocks: N-terminal half solid, C-terminal half hatched back.
  const yD = 150, hD = 20;
  for (const d of state.domains) {
    if (!state.selected.has(d.key)) continue;
    const mid = d.start + (d.end - d.start) / 2;
    svg.append(ns('rect', { x: x(d.start), y: yD, width: Math.max(2, x(mid) - x(d.start)), height: hD, fill: 'var(--domain-n)' }));
    svg.append(ns('rect', { x: x(mid), y: yD, width: Math.max(1, x(d.end) - x(mid)), height: hD, fill: 'var(--domain-c)' }));
    svg.append(ns('rect', { x: x(d.start), y: yD, width: Math.max(2, x(d.end) - x(d.start)), height: hD, fill: 'none', stroke: 'var(--domain-line)' }));
    const label = ns('text', { x: x(d.start) + 4, y: yD + 14, class: 'dlabel' });
    label.textContent = d.name.length > 28 ? d.name.slice(0, 27) + '…' : d.name;
    if (x(d.end) - x(d.start) > 60) svg.append(label);
  }

  // Guide markers, best tiers drawn last so they sit on top.
  const rows = { A: 96, B: 78, C: 60 };
  const shown = state.guides.filter((g) => rows[g.tier] !== undefined);
  shown.sort((a, b) => ({ C: 0, B: 1, A: 2 }[a.tier] - { C: 0, B: 1, A: 2 }[b.tier]));
  for (const g of shown) {
    const gx = x(g.aaPos), gy = rows[g.tier];
    const tri = ns('path', {
      d: `M${gx - 5},${gy} L${gx + 5},${gy} L${gx},${gy + 10} Z`,
      fill: TIER_COLOR[g.tier], stroke: 'var(--bg)', 'stroke-width': 0.8,
      class: 'guide-mark', tabindex: '0', role: 'button',
    });
    const tt = ns('title', {});
    tt.textContent = `${g.protospacer} ${g.pam} (${g.strandRel}) · tier ${g.tier} · Lindel ${g.lindel.toFixed(0)} · aa ${g.aaPos}${g.domain ? ` in ${g.domain.name} (${g.domainHalf}-half)` : ''}`;
    tri.append(tt);
    tri.addEventListener('click', () => focusGuide(g));
    tri.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); focusGuide(g); } });
    svg.append(tri);
  }

  // Axis.
  const step = niceStep(m.proteinLength);
  for (let aa = step; aa < m.proteinLength; aa += step) {
    svg.append(ns('line', { x1: x(aa), y1: yE, x2: x(aa), y2: yE + hE, stroke: 'var(--line)', 'stroke-dasharray': '2 3' }));
    const tx = ns('text', { x: x(aa), y: yE - 5, class: 'axis', 'text-anchor': 'middle' });
    tx.textContent = String(aa);
    svg.append(tx);
  }
  const n1 = ns('text', { x: padL, y: yE - 5, class: 'axis' }); n1.textContent = 'N';
  const n2 = ns('text', { x: W - padR, y: yE - 5, class: 'axis', 'text-anchor': 'end' }); n2.textContent = `C · ${m.proteinLength} aa`;
  svg.append(n1, n2);

  host.append(svg);
}

function niceStep(n) {
  const raw = n / 8;
  const pow = Math.pow(10, Math.floor(Math.log10(raw)));
  for (const mult of [1, 2, 2.5, 5, 10]) if (raw <= mult * pow) return Math.max(10, Math.round(mult * pow));
  return Math.max(10, Math.round(10 * pow));
}

function renderPairs() {
  const host = $('pairs');
  host.innerHTML = '';
  if (!state.pairs.length) {
    host.append(el('p', 'muted', `No two tier-A or tier-B guides sit at least ${RULES.MIN_PAIR_SPACING} bp apart. Inject the top single guide instead — closely spaced pairs were a recurring cause of low penetrance in the paper.`));
    return;
  }
  state.pairs.forEach((p, idx) => {
    const card = el('div', 'pair');
    const head = el('div', 'pair-head');
    head.append(el('span', 'pair-rank', idx === 0 ? 'Recommended pair' : `Alternative ${idx}`));
    head.append(el('span', 'pair-space', `${p.spacing} bp between cuts`));
    card.append(head);
    const grid = el('div', 'pair-guides');
    for (const g of [p.a, p.b]) {
      const c = el('div', 'pair-guide');
      c.append(tierBadge(g.tier));
      const s = el('code', 'seq');
      s.append(el('span', 'proto', g.protospacer), el('span', 'pam', g.pam));
      c.append(s);
      c.append(el('span', 'pair-meta', `aa ${g.aaPos} · Lindel ${g.lindel.toFixed(0)} · exon ${g.exon} · ${g.strandRel} strand`));
      c.addEventListener('click', () => focusGuide(g));
      grid.append(c);
    }
    card.append(grid);
    card.append(el('p', 'pair-why', p.reasons.join(' · ')));
    host.append(card);
  });
}

function tierBadge(t) {
  const b = el('span', `badge tier-${t}`, t === 'X' ? 'excluded' : `tier ${t}`);
  return b;
}

function syncFilterButtons() {
  for (const b of document.querySelectorAll('[data-filter]')) b.setAttribute('aria-pressed', String(b.dataset.filter === state.filter));
}

function visibleGuides() {
  if (state.filter === 'AB') return state.ranked.filter((g) => g.tier === 'A' || g.tier === 'B');
  if (state.filter === 'ABC') return state.ranked.filter((g) => ['A', 'B', 'C'].includes(g.tier));
  return state.ranked;
}

function renderTable() {
  const tb = $('guide-rows');
  tb.innerHTML = '';
  const rows = visibleGuides();
  $('table-count').textContent = `${rows.length} of ${state.guides.length} sites`;
  if (!rows.length) {
    const tr = el('tr'); const td = el('td', 'muted', 'Nothing in this filter.'); td.colSpan = 9; tr.append(td); tb.append(tr);
    return;
  }
  rows.slice(0, 300).forEach((g, i) => {
    const tr = el('tr');
    tr.id = `row-${g.id}`;
    tr.append(el('td', 'num', String(i + 1)));
    const tdTier = el('td'); tdTier.append(tierBadge(g.tier)); tr.append(tdTier);
    const tdSeq = el('td');
    const code = el('code', 'seq');
    code.append(el('span', 'proto', g.protospacer), el('span', 'pam', g.pam));
    tdSeq.append(code);
    if (g.t7Subs && state.route === 't7') {
      const sub = el('div', 'ivt-note', `T7 template: ${g.ivtTarget} (${g.t7Subs} base${g.t7Subs > 1 ? 's' : ''} changed)`);
      tdSeq.append(sub);
    }
    tr.append(tdSeq);
    tr.append(el('td', 'num strandcell', g.strandRel));
    const tdL = el('td', 'num');
    tdL.append(meter(g.lindel));
    tr.append(tdL);
    tr.append(el('td', 'num', String(g.score)));
    tr.append(el('td', 'num', `${g.aaPos}`));
    const tdDom = el('td');
    if (g.domain) {
      tdDom.append(el('div', 'dom-cell', g.domain.name));
      tdDom.append(el('div', `half half-${g.domainHalf}`, g.domainHalf === 'N' ? 'N-terminal half' : 'C-terminal half'));
    } else tdDom.append(el('span', 'muted', '—'));
    tr.append(tdDom);
    const tdN = el('td', 'notes');
    if (g.notes.length) for (const n of g.notes) tdN.append(el('div', 'note', n));
    else tdN.append(el('span', 'note note-ok', 'clears every rule'));
    tr.append(tdN);
    tb.append(tr);
  });
  if (rows.length > 300) {
    const tr = el('tr'); const td = el('td', 'muted', `Showing the top 300. Export the CSV for all ${rows.length}.`); td.colSpan = 9; tr.append(td); tb.append(tr);
  }
}

function meter(v) {
  const wrap = el('span', 'meter');
  const bar = el('span', 'meter-bar');
  bar.style.width = `${Math.max(2, Math.min(100, v))}%`;
  bar.dataset.strong = String(v >= RULES.LINDEL_STRONG);
  wrap.append(bar, el('span', 'meter-num', v.toFixed(0)));
  return wrap;
}

function focusGuide(g) {
  if (!visibleGuides().includes(g)) { state.filter = 'all'; syncFilterButtons(); renderTable(); }
  const row = $(`row-${g.id}`);
  if (!row) return;
  row.scrollIntoView({ behavior: 'smooth', block: 'center' });
  row.classList.add('flash');
  setTimeout(() => row.classList.remove('flash'), 1600);
}

/* ----------------------------------------------------------------- export */

function exportCSV() {
  const rows = visibleGuides();
  const csv = toCSV(rows, {
    gene: state.gene.display_name, species: state.manual ? 'pasted' : $('species').value,
    transcript: state.transcript.id, chrom: state.model.chrom,
    proteinLength: state.model.proteinLength, cdsLength: state.model.cdsLength,
  });
  const name = `${state.gene.display_name.replace(/\W+/g, '_')}_gRNA_LinRules.csv`;
  // Downloads are blocked in this frame, so hand the file over as text to copy.
  showCopySheet(`${name}`, csv);
}

function copyOligos() {
  const rows = visibleGuides().slice(0, 20);
  if (!rows.length) return;
  const text = rows.map((g, i) =>
    `>${state.gene.display_name}_g${i + 1}|tier${g.tier}|aa${g.aaPos}|Lindel${g.lindel.toFixed(0)}\n${g.ivtOligo}`).join('\n');
  showCopySheet(`T7 IVT template oligos (${T7_PROMOTER} + GG-N18 + ${SCAFFOLD_OVERLAP})`, text);
}

function showCopySheet(title, text) {
  $('sheet-title').textContent = title;
  $('sheet-text').value = text;
  $('sheet').hidden = false;
  $('sheet-text').focus();
  $('sheet-text').select();
}

function setBusy(b) {
  $('go').disabled = b;
  document.body.dataset.busy = String(b);
}

/* ------------------------------------------------------------------- init */

$('sheet-close').addEventListener('click', () => { $('sheet').hidden = true; });
$('sheet-copy').addEventListener('click', async () => {
  try { await navigator.clipboard.writeText($('sheet-text').value); $('sheet-copy').textContent = 'Copied'; }
  catch { $('sheet-copy').textContent = 'Select the text and copy it'; }
  setTimeout(() => { $('sheet-copy').textContent = 'Copy'; }, 2000);
});
document.addEventListener('keydown', (e) => { if (e.key === 'Escape') $('sheet').hidden = true; });
window.addEventListener('resize', () => { if (state.guides.length) renderMap(); });

boot();
