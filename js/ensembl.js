/*
 * ensembl.js — Ensembl REST client and transcript coordinate model.
 *
 * Everything the designer needs comes from four calls to rest.ensembl.org:
 *   1. /lookup/symbol         gene -> transcripts, exons, translation bounds
 *   2. /sequence/id?type=genomic   the unspliced locus, in transcript orientation
 *   3. /sequence/id?type=cds       the spliced CDS, used only as an integrity check
 *   4. /overlap/translation        protein domains (SMART, Pfam, ... with InterPro ids)
 *
 * Guides must be enumerated on genomic sequence, not on the spliced CDS: Cas9
 * cuts DNA, so protospacers legitimately run across exon/intron boundaries and
 * a CDS-only search would both miss those and invent sites that do not exist.
 */

const BASE = 'https://rest.ensembl.org';

export const SPECIES = [
  { id: 'danio_rerio', label: 'Zebrafish — Danio rerio' },
  { id: 'homo_sapiens', label: 'Human — Homo sapiens' },
  { id: 'mus_musculus', label: 'Mouse — Mus musculus' },
  { id: 'rattus_norvegicus', label: 'Rat — Rattus norvegicus' },
  { id: 'xenopus_tropicalis', label: 'Frog — Xenopus tropicalis' },
  { id: 'oryzias_latipes', label: 'Medaka — Oryzias latipes' },
  { id: 'gallus_gallus', label: 'Chicken — Gallus gallus' },
  { id: 'drosophila_melanogaster', label: 'Fly — Drosophila melanogaster' },
  { id: 'caenorhabditis_elegans', label: 'Worm — C. elegans' },
];

/** Domain sources worth targeting, in the order the paper's SMART/DIOPT workflow implies. */
export const DOMAIN_SOURCES = ['Smart', 'Pfam', 'PROSITE_profiles', 'PROSITE_patterns', 'Prints', 'Superfamily', 'Gene3D', 'CDD', 'Panther', 'PIRSF', 'TIGRfam', 'SFLD', 'Hamap'];
const PREFERRED = new Set(['Smart', 'Pfam', 'PROSITE_profiles']);

/* Ensembl returns these alongside real domains. They are disorder, coil,
 * low-complexity and signal/transmembrane predictions, not functional domains,
 * and targeting them is not what rule 1 means. */
const NOT_A_DOMAIN = new Set([
  'seg', 'mobidblite', 'coil', 'ncoils', 'coils', 'signalp', 'signalp_euk',
  'tmhmm', 'phobius', 'low_complexity', 'transmembrane_helices', 'cleavage_site_signalp',
]);

/* When several sources annotate the same domain, show this one. The paper
 * annotated functional domains with SMART, so SMART wins. */
const REP_PRIORITY = ['Smart', 'Pfam', 'PROSITE_profiles'];

async function get(path) {
  const url = `${BASE}${path}${path.includes('?') ? ';' : '?'}content-type=application/json`;
  let res;
  try {
    res = await fetch(url, { headers: { Accept: 'application/json' } });
  } catch (e) {
    throw new Error('Could not reach rest.ensembl.org. Check your network connection, then try again.');
  }
  if (res.status === 429) throw new Error('Ensembl is rate-limiting this browser. Wait a few seconds and try again.');
  if (!res.ok) {
    let msg = `Ensembl returned ${res.status}`;
    try { const b = await res.json(); if (b && b.error) msg = b.error; } catch (_) { /* keep status */ }
    throw new Error(msg);
  }
  return res.json();
}

const COMP = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N' };
export const revcomp = (s) => { let o = ''; for (let i = s.length - 1; i >= 0; i--) o += COMP[s[i]] || 'N'; return o; };

/** Look up a gene by symbol (or by a stable ENS... id) and return its transcripts. */
/**
 * The ortholog of `symbol` in `target`, looked up from a species that does
 * have it, which turns "not in this species" into the gene the user actually
 * wanted whenever the two species simply use different names for it.
 */
export async function findOrtholog(source, symbol, target) {
  const d = await get(`/homology/symbol/${source}/${encodeURIComponent(symbol.trim())}`
    + `?target_species=${target}&type=orthologues&format=condensed`);
  const h = (((d.data || [])[0] || {}).homologies || [])[0];
  if (!h || !h.id) return null;
  try {
    const g = await get(`/lookup/id/${h.id}`);
    return { id: h.id, name: g.display_name || h.id, one2one: h.type === 'ortholog_one2one' };
  } catch { return { id: h.id, name: h.id, one2one: h.type === 'ortholog_one2one' }; }
}

/** Does this symbol resolve for this species? Used to check a suggestion
 *  before it is offered, so the page never recommends a second dead end. */
export async function symbolResolves(species, symbol) {
  try { await get(`/lookup/symbol/${species}/${encodeURIComponent(symbol.trim())}`); return true; }
  catch { return false; }
}

/**
 * Where else does this symbol exist? Run when a lookup finds nothing, so a
 * dead end can name the species that do have the gene instead of only
 * saying no. Deliberately omits expand=1: this only needs to know whether
 * the symbol resolves, not the transcripts behind it.
 */
export async function findSpeciesWithSymbol(symbol, exclude) {
  const q = symbol.trim();
  if (!q) return [];
  const candidates = SPECIES.filter((s) => s.id !== exclude);
  const found = await Promise.all(candidates.map(async (s) => {
    try { await get(`/lookup/symbol/${s.id}/${encodeURIComponent(q)}`); return s; }
    catch { return null; }
  }));
  return found.filter(Boolean);
}

export async function lookupGene(species, query) {
  const q = query.trim();
  const isId = /^(?:ENS[A-Z]*[GT]?\d{6,}|FBgn\d{7,}|FBtr\d{7,}|WBGene\d{8,})/i.test(q);
  const path = isId
    ? `/lookup/id/${encodeURIComponent(q)}?expand=1`
    : `/lookup/symbol/${encodeURIComponent(species)}/${encodeURIComponent(q)}?expand=1`;
  const g = await get(path);

  if (g.object_type === 'Transcript') {
    const full = await get(`/lookup/id/${g.id}?expand=1`);
    return { gene: { id: full.Parent, display_name: full.display_name || q, description: '' }, transcripts: [full] };
  }
  const transcripts = (g.Transcript || []).filter((t) => t.biotype === 'protein_coding' && t.Translation);
  if (!transcripts.length) throw new Error(`${g.display_name || q} has no protein-coding transcript in Ensembl for this species.`);
  return {
    gene: { id: g.id, display_name: g.display_name || q, description: g.description || '', seq_region_name: g.seq_region_name },
    transcripts,
  };
}

/** Ensembl's canonical transcript if flagged, otherwise the longest CDS. */
export function pickTranscript(transcripts) {
  const canonical = transcripts.find((t) => t.is_canonical === 1);
  if (canonical) return canonical;
  return transcripts.slice().sort((a, b) => cdsLengthOf(b) - cdsLengthOf(a))[0];
}

export function cdsLengthOf(t) {
  if (!t.Translation) return 0;
  const { start: cs, end: ce } = t.Translation;
  let n = 0;
  for (const ex of t.Exon || []) n += Math.max(0, Math.min(ex.end, ce) - Math.max(ex.start, cs) + 1);
  return n;
}

/**
 * Build the coordinate model for a transcript.
 *
 * "local" coordinates index the genomic sequence as returned by Ensembl, which
 * is already reverse-complemented for minus-strand transcripts. Local index
 * therefore always increases in the 5'->3' direction of the transcript.
 */
export async function buildTranscriptModel(transcript) {
  const t = transcript;
  const [genomic, cds, features] = await Promise.all([
    get(`/sequence/id/${t.id}?type=genomic`),
    get(`/sequence/id/${t.id}?type=cds`),
    get(`/overlap/translation/${t.Translation.id}?feature=protein_feature`),
  ]);

  const seq = (genomic.seq || '').toUpperCase();
  const tStart = t.start, tEnd = t.end, strand = t.strand;
  const L = seq.length;
  const toLocal = (g) => (strand === 1 ? g - tStart : tEnd - g);
  const toGenomic = (x) => (strand === 1 ? tStart + x : tEnd - x);

  // Exons in transcript order, in local coordinates.
  const exons = (t.Exon || []).map((ex) => {
    const a = toLocal(ex.start), b = toLocal(ex.end);
    return { id: ex.id, lo: Math.min(a, b), hi: Math.max(a, b), gStart: ex.start, gEnd: ex.end };
  }).sort((a, b) => a.lo - b.lo);
  exons.forEach((ex, i) => { ex.number = i + 1; });

  const ca = toLocal(t.Translation.start), cb = toLocal(t.Translation.end);
  const cdsLo = Math.min(ca, cb), cdsHi = Math.max(ca, cb);

  // local offset -> CDS index (0-based), and -> exon number
  const cdsIdx = new Int32Array(L).fill(-1);
  const exonAt = new Int32Array(L).fill(0);
  let n = 0;
  let rebuilt = '';
  for (const ex of exons) {
    for (let x = ex.lo; x <= ex.hi && x < L; x++) {
      exonAt[x] = ex.number;
      if (x >= cdsLo && x <= cdsHi) { cdsIdx[x] = n++; rebuilt += seq[x]; }
    }
  }

  const cdsSeq = (cds.seq || '').toUpperCase();
  const checksOut = rebuilt.length === cdsSeq.length && rebuilt === cdsSeq;

  // Ensembl CDS includes the stop codon; protein length excludes it.
  const cdsLength = n;
  const proteinLength = Math.floor(cdsLength / 3) - (cdsLength % 3 === 0 ? 1 : 0);

  const domains = parseDomains(features, proteinLength);

  return {
    transcript: t, seq, rc: revcomp(seq), L, strand, tStart, tEnd,
    chrom: t.seq_region_name,
    exons, cdsIdx, exonAt, cdsLo, cdsHi, cdsLength, proteinLength,
    toLocal, toGenomic,
    integrity: {
      ok: checksOut,
      rebuiltLength: rebuilt.length,
      cdsLength: cdsSeq.length,
      inFrame: cdsLength % 3 === 0,
    },
    domains,
  };
}

/** Normalise Ensembl protein_feature records into domain blocks worth targeting. */
function parseDomains(features, proteinLength) {
  const out = [];
  for (const f of features || []) {
    const src = f.type || f.logic_name || '';
    if (NOT_A_DOMAIN.has(src.toLowerCase())) continue;
    const norm = DOMAIN_SOURCES.find((s) => s.toLowerCase() === src.toLowerCase()) || src;
    if (!f.start || !f.end || f.end <= f.start) continue;
    out.push({
      key: `${norm}:${f.id || f.description}:${f.start}-${f.end}`,
      source: norm,
      accession: f.id || '',
      interpro: f.interpro || '',
      name: f.description || f.id || norm,
      start: f.start,
      end: Math.min(f.end, proteinLength || f.end),
      preferred: PREFERRED.has(norm),
    });
  }
  out.sort((a, b) => (b.preferred - a.preferred) || a.start - b.start || (b.end - b.start) - (a.end - a.start));
  return out;
}

/**
 * Default domain selection: one block per actual domain.
 *
 * SMART, Pfam and PROSITE routinely annotate the same domain with slightly
 * different bounds (noto's homeodomain comes back three times as 132-192,
 * 134-196 and 135-191). Selecting all three would give the same domain three
 * different midpoints and so three different answers to the first-half rule.
 * Domains are therefore clustered by reciprocal overlap and one representative
 * is kept per cluster. Tandem repeats of the same domain do not overlap, so
 * they stay separate.
 */
export function defaultDomainSelection(domains) {
  const preferred = domains.filter((d) => d.preferred);
  if (!preferred.length) {
    const widest = domains.slice().sort((a, b) => (b.end - b.start) - (a.end - a.start))[0];
    return widest ? [widest.key] : [];
  }

  const sameDomain = (a, b) => {
    const ov = Math.min(a.end, b.end) - Math.max(a.start, b.start) + 1;
    if (ov <= 0) return false;
    return ov / Math.min(a.end - a.start + 1, b.end - b.start + 1) > 0.5;
  };

  const clusters = [];
  for (const d of preferred) {
    const c = clusters.find((x) => x.members.some((m) => sameDomain(m, d)));
    if (c) { c.members.push(d); } else { clusters.push({ members: [d] }); }
  }

  return clusters.map((c) => {
    for (const p of REP_PRIORITY) {
      const m = c.members.find((x) => x.source === p);
      if (m) return m.key;
    }
    return c.members[0].key;
  });
}
