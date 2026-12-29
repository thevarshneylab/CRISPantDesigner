/*
 * rules.js — guide enumeration and the Lin et al. 2025 selection rules.
 *
 * Lin S-J, Huang K, Petree C, Qin W, Varshney P, Varshney GK.
 * "Optimizing gRNA selection for high-penetrance F0 CRISPR screening for
 *  interrogating disease gene function." Nucleic Acids Res 2025;53:gkaf180.
 *
 * Rules encoded here, with the evidence each rests on:
 *
 *  R1  Target an annotated functional domain. Inside-domain guides gave higher
 *      and less variable penetrance than outside-domain guides (Fig 1F).
 *  R2  "First-half domain rule": target the N-terminal half of the domain.
 *      C-terminal-half guides were variable (noto_9, rx3_9, rtf1_5-8, hars_3-6,
 *      gars1_3; Fig 1A-D).
 *  R3  Lindel > 75. Guides above threshold gave high KO scores, below it low
 *      (Fig 2A,B); high-penetrance guides averaged Lindel 75 +/- 11 (Fig 1G).
 *      FORECasT >= 70 is offered by the paper as an alternative check.
 *  R4  Stay clear of the 3' end of the CDS (slc45a2_13/_14 failed there).
 *  R5  For T7 in vitro transcription obey 5'-GG(N)18NGG-3'. The paper selected
 *      targets with at least one G in the first two 5' bases and replaced the
 *      other with G; that consistently gave >80% penetrance. Needing two
 *      substitutions falls outside the tested rule - use a synthetic guide.
 *  R6  One or two guides per gene suffice. When using two, keep the cut sites
 *      apart: low penetrance tracked with closely spaced pairs at 14, 21, 47,
 *      61, 75 and 96 bp (Fig 1B,C).
 *
 *  Efficiency scores (Doench, Chari, Wang, CRISPRscan) did NOT correlate with
 *  penetrance and are deliberately not used for ranking (Fig 2C).
 */

export const RULES = {
  LINDEL_STRONG: 75,     // R3, primary threshold
  LINDEL_ACCEPTABLE: 65, // relaxed tier when nothing clears 75
  LINDEL_FLOOR: 50,
  CDS_TAIL_WARN: 0.85,   // R4
  CDS_TAIL_REJECT: 0.90,
  MIN_PAIR_SPACING: 100, // R6, above the 96 bp worst case in the paper
  GOOD_PAIR_SPACING: 150,
};

export const T7_PROMOTER = 'TTAATACGACTCACTATA';
export const SCAFFOLD_OVERLAP = 'GTTTTAGAGCTAGAA';

/*
 * Nucleases. PAM and spacer length for each follow CRISPOR's own enzyme table
 * (crispor.py, pamDesc), so a guide designed here is described the same way
 * CRISPOR describes it when you paste it there for an off-target search.
 *
 * Only Cas9-type nucleases with a 3' PAM and a blunt cut 3 nt from the PAM are
 * offered. That geometry is what Lindel was built around, so its repair
 * prediction still applies when the PAM changes. Cas12a and its relatives are
 * deliberately absent: a 5' PAM and a staggered cut far from it put the break
 * in a different sequence context, and neither Lindel nor the Lin et al.
 * thresholds carry over.
 */
export const NUCLEASES = [
  { id: 'spcas9',   pam: 'NGG',    spacer: 20, label: 'SpCas9 — NGG',             note: 'The nuclease the rules were derived with.' },
  { id: 'spg',      pam: 'NGN',    spacer: 20, label: 'SpG — NGN' },
  { id: 'spry_nrn', pam: 'NRN',    spacer: 20, label: 'SpRY — NRN (high efficiency)' },
  { id: 'spry_nyn', pam: 'NYN',    spacer: 20, label: 'SpRY — NYN (low efficiency)' },
  { id: 'ispymac',  pam: 'NAA',    spacer: 20, label: 'iSpyMacCas9 — NAA' },
  { id: 'xcas9',    pam: 'NGK',    spacer: 20, label: 'xCas9 — NGK' },
  { id: 'vqr',      pam: 'NGA',    spacer: 20, label: 'SpCas9-VQR — NGA' },
  { id: 'vrer',     pam: 'NGCG',   spacer: 20, label: 'SpCas9-VRER — NGCG' },
  { id: 'sccas9',   pam: 'NNG',    spacer: 20, label: 'ScCas9 (S. canis) — NNG' },
  { id: 'sacas9',   pam: 'NNGRRT', spacer: 21, label: 'SaCas9 — NNGRRT' },
  { id: 'sakkh',    pam: 'NNNRRT', spacer: 21, label: 'KKH SaCas9 — NNNRRT' },
  { id: 'nme2',     pam: 'NNNNCC', spacer: 24, label: 'Nme2Cas9 — NNNNCC' },
];

export const DEFAULT_NUCLEASE = NUCLEASES[0];

/** IUPAC nucleotide codes, so a PAM can be written as NRN, NNGRRT or NGK. */
const IUPAC = {
  A: 'A', C: 'C', G: 'G', T: 'T',
  R: 'AG', Y: 'CT', S: 'CG', W: 'AT', K: 'GT', M: 'AC',
  B: 'CGT', D: 'AGT', H: 'ACT', V: 'ACG', N: 'ACGT',
};

export const PAM_PATTERN = /^[ACGTRYSWKMBDHVN]{2,8}$/;

export function isValidPam(pam) {
  return typeof pam === 'string' && PAM_PATTERN.test(pam.trim().toUpperCase());
}

/**
 * Compile a PAM into a test. Returns (s, i) => does the PAM sit at offset i?
 * A per-position byte table keeps this cheap: a permissive PAM such as NRN is
 * tried at every base of the gene on both strands.
 */
export function compilePam(pam) {
  const tables = [...pam.trim().toUpperCase()].map((c) => {
    const t = new Uint8Array(128);
    for (const ch of IUPAC[c]) t[ch.charCodeAt(0)] = 1;
    return t;
  });
  const n = tables.length;
  return (s, i) => {
    for (let k = 0; k < n; k++) {
      const c = s.charCodeAt(i + k);       // NaN past the end, and NaN < 128 is false
      if (!(c < 128) || !tables[k][c]) return false;
    }
    return true;
  };
}

/**
 * Enumerate every protospacer whose cut site lands inside the CDS.
 *
 * Lindel needs 60 nt with the blunt cut at index 30. That window is defined by
 * the cut, not by the protospacer, so it is the same whatever the PAM is: only
 * where the cut falls relative to the protospacer start moves, and for every
 * nuclease here the cut is 3 nt from the PAM.
 */
/**
 * A test for the PAM inside a Lindel 60-mer, where the PAM always starts at
 * index 33. Hand this to LindelModel.predict so its framing check follows the
 * nuclease in use instead of assuming NGG.
 */
export function contextPamChecker(nuclease = DEFAULT_NUCLEASE) {
  const at = compilePam(nuclease.pam);
  return (ctx) => at(ctx, 33);
}

export function enumerateGuides(model, nuclease = DEFAULT_NUCLEASE) {
  const { seq, rc, L, cdsIdx, exonAt, cdsLength } = model;
  const S = nuclease.spacer;
  const P = nuclease.pam.length;
  const pamAt = compilePam(nuclease.pam);
  const span = S + P - 1;                   // the footprint, for the exon test
  const guides = [];

  const push = (strandRel, protospacer, pam, context, cutLocal, rawIdx) => {
    const cdsPos = cdsIdx[cutLocal];
    if (cdsPos < 0) return;                       // cut falls in an intron or UTR
    const aaPos = Math.floor(cdsPos / 3) + 1;
    guides.push({
      id: `${strandRel}${model.toGenomic(cutLocal)}`,
      strandRel, protospacer, pam, context,
      cutLocal, rawIdx,
      cutGenomic: model.toGenomic(cutLocal),
      cdsPos, aaPos,
      cdsFraction: cdsPos / Math.max(1, cdsLength),
      exon: exonAt[cutLocal],
      spansJunction: !spansOneExon(exonAt, cutLocal, strandRel, rawIdx, L, span),
    });
  };

  // The cut sits S-3 into the protospacer, so the 60-mer runs from cut-30 to
  // cut+30. Both bounds below keep that window, and the PAM, inside the model.
  const lo = Math.max(0, 33 - S);
  const hi = L - S - Math.max(27, P);

  for (let p = lo; p <= hi; p++) {
    if (!pamAt(seq, p + S)) continue;
    const cut = p + S - 3;
    const ctx = seq.slice(cut - 30, cut + 30);
    if (!/^[ACGT]{60}$/.test(ctx)) continue;
    push('+', seq.slice(p, p + S), seq.slice(p + S, p + S + P), ctx, cut, p);
  }

  // Antisense guides: enumerate on the reverse complement, map the cut back.
  // rc index j is local index L-1-j, so the cut between rc j=q+S-4 and q+S-3
  // sits between local L-q-S+2 and L-q-S+3; the transcript-3' side is the latter.
  for (let q = lo; q <= hi; q++) {
    if (!pamAt(rc, q + S)) continue;
    const cut = q + S - 3;
    const ctx = rc.slice(cut - 30, cut + 30);
    if (!/^[ACGT]{60}$/.test(ctx)) continue;
    push('-', rc.slice(q, q + S), rc.slice(q + S, q + S + P), ctx, L - q - S + 3, q);
  }

  guides.sort((a, b) => a.cdsPos - b.cdsPos);
  return guides;
}

/** True when the whole protospacer-plus-PAM target lies within one exon. */
function spansOneExon(exonAt, cutLocal, strandRel, rawIdx, L, span) {
  const lo = strandRel === '+' ? rawIdx : L - 1 - (rawIdx + span);
  const hi = strandRel === '+' ? rawIdx + span : L - 1 - rawIdx;
  const e = exonAt[cutLocal];
  for (let x = Math.max(0, lo); x <= Math.min(L - 1, hi); x++) if (exonAt[x] !== e) return false;
  return true;
}

/* ------------------------------------------------------------ rule scoring */

/**
 * @param {object} g guide
 * @param {Array} selectedDomains domains the user is targeting
 * @param {'synthetic'|'t7'} route how the guide will be made. The paper
 *   recommends synthetic guides precisely because T7 forces the 5'-GG rule and
 *   so narrows the pool of usable targets, so rule 5 is applied only for T7.
 */
export function scoreGuide(g, selectedDomains, route = 'synthetic') {
  const notes = [];
  const isT7 = route === 't7';

  // R5 - T7 initiation.
  const first2 = g.protospacer.slice(0, 2);
  const gCount = (first2.match(/G/g) || []).length;
  g.t7Subs = 2 - gCount;
  g.ivtTarget = 'GG' + g.protospacer.slice(2);
  g.ivtOligo = T7_PROMOTER + g.ivtTarget + SCAFFOLD_OVERLAP;

  // T7 terminates on runs of T; a TTTT inside the protospacer kills transcription.
  g.polyT = /T{4,}/.test(g.protospacer);
  g.gc = Math.round(100 * ((g.protospacer.match(/[GC]/g) || []).length) / g.protospacer.length);
  g.homopolymer = /([ACGT])\1{4,}/.test(g.protospacer);

  // R1/R2 - domain position.
  g.domain = null; g.domainHalf = null;
  for (const d of selectedDomains) {
    if (g.aaPos >= d.start && g.aaPos <= d.end) {
      g.domain = d;
      g.domainHalf = g.aaPos <= d.start + (d.end - d.start) / 2 ? 'N' : 'C';
      break;
    }
  }

  // Component weights. Lindel dominates because it is the only predictor the
  // paper found to track penetrance; position encodes R1 and R2.
  let posW;
  if (g.domain && g.domainHalf === 'N') posW = 1;
  else if (g.domain) posW = 0.5;
  else if (g.cdsFraction < 0.5) posW = 0.3;
  else posW = 0.05;

  const t7W = !isT7 ? 1 : g.t7Subs === 0 ? 1 : g.t7Subs === 1 ? 0.8 : 0.3;

  let ctxW = 1;
  if (g.polyT && isT7) ctxW = 0;
  else if (g.polyT) ctxW = 0.85;
  if (g.gc < 25 || g.gc > 85) ctxW = Math.min(ctxW, 0.5);
  if (g.homopolymer) ctxW = Math.min(ctxW, 0.7);

  g.score = Math.round(0.55 * g.lindel + 25 * posW + 10 * t7W + 10 * ctxW);

  // Tier.
  const tailOK = g.cdsFraction <= RULES.CDS_TAIL_WARN;
  const t7OK = !isT7 || g.t7Subs <= 1;
  if (g.polyT && isT7) {
    g.tier = 'X'; notes.push('TTTT in protospacer terminates T7 transcription');
  } else if (g.cdsFraction > RULES.CDS_TAIL_REJECT) {
    g.tier = 'X'; notes.push(`cut at ${Math.round(g.cdsFraction * 100)}% of the CDS — too close to the stop codon to reliably disrupt the protein`);
  } else if (g.domain && g.domainHalf === 'N' && g.lindel >= RULES.LINDEL_STRONG && t7OK && tailOK) {
    g.tier = 'A';
  } else if (g.domain && ((g.domainHalf === 'N' && g.lindel >= RULES.LINDEL_ACCEPTABLE) || (g.domainHalf === 'C' && g.lindel >= RULES.LINDEL_STRONG))) {
    g.tier = 'B';
  } else if ((g.domain && g.lindel >= RULES.LINDEL_FLOOR) || (!g.domain && g.lindel >= RULES.LINDEL_STRONG && tailOK)) {
    g.tier = 'C';
  } else {
    g.tier = 'D';
  }

  // Human-readable rule notes.
  if (!g.domain) notes.push('outside every selected functional domain (rule 1)');
  else if (g.domainHalf === 'C') notes.push(`C-terminal half of ${g.domain.name} — the paper saw variable penetrance here (rule 2)`);
  if (g.lindel < RULES.LINDEL_STRONG) notes.push(`Lindel ${g.lindel.toFixed(0)} is below the 75 threshold (rule 3)`);
  if (g.cdsFraction > RULES.CDS_TAIL_WARN && g.cdsFraction <= RULES.CDS_TAIL_REJECT) notes.push(`cut at ${Math.round(g.cdsFraction * 100)}% of the CDS — near the 3' end (rule 4)`);
  if (isT7 && g.t7Subs === 2) notes.push('no G in the first two bases — outside the 5\'-GG rule for T7; order this one synthetic instead (rule 5)');
  if (isT7 && g.t7Subs === 1) notes.push('one 5\' base substituted to G for T7 transcription (rule 5)');
  if (g.polyT && !isT7) notes.push('TTTT in the protospacer — fine for a synthetic guide, but it would stop T7 transcription');
  if (g.homopolymer) notes.push('homopolymer run of 5 or more');
  if (g.gc < 25) notes.push(`GC ${g.gc}% is low`);
  if (g.gc > 85) notes.push(`GC ${g.gc}% is high`);
  if (g.spansJunction) notes.push('target spans an exon/intron junction — present in genomic DNA, so it cuts, but confirm the boundary');
  g.notes = notes;
  return g;
}

export const TIER_ORDER = { A: 0, B: 1, C: 2, D: 3, X: 4 };

export function rankGuides(guides) {
  return guides.slice().sort((a, b) => (TIER_ORDER[a.tier] - TIER_ORDER[b.tier]) || (b.score - a.score) || (b.lindel - a.lindel));
}

/* ------------------------------------------------------------- pair design */

/**
 * Propose two-guide combinations under rule 6. Spacing is measured between cut
 * sites in genomic coordinates, which is what the paper reports.
 */
export function suggestPairs(guides, limit = 3) {
  const pool = rankGuides(guides.filter((g) => g.tier === 'A' || g.tier === 'B')).slice(0, 14);
  const pairs = [];
  for (let i = 0; i < pool.length; i++) {
    for (let j = i + 1; j < pool.length; j++) {
      const a = pool[i], b = pool[j];
      const spacing = Math.abs(a.cutGenomic - b.cutGenomic);
      if (spacing < RULES.MIN_PAIR_SPACING) continue;
      let bonus = 0;
      const reasons = [];
      if (a.exon !== b.exon) { bonus += 6; reasons.push('different exons'); }
      if (a.domain && b.domain && a.domain.key !== b.domain.key) { bonus += 5; reasons.push('different domains'); }
      if (a.tier === 'A' && b.tier === 'A') { bonus += 6; reasons.push('both tier A'); }
      if (spacing >= RULES.GOOD_PAIR_SPACING) { bonus += 4; reasons.push(`${spacing} bp apart`); }
      else reasons.push(`${spacing} bp apart — above the paper's failures but tight`);
      pairs.push({ a, b, spacing, reasons, score: (a.score + b.score) / 2 + bonus });
    }
  }
  pairs.sort((x, y) => y.score - x.score);
  return pairs.slice(0, limit);
}

/* ------------------------------------------------------------------ export */

export function toCSV(guides, meta) {
  const head = [
    'rank', 'tier', 'composite_score', 'lindel_frameshift', 'protospacer', 'pam',
    'strand_vs_transcript', 'chrom', 'cut_genomic', 'cds_position', 'aa_position',
    'pct_of_cds', 'exon', 'domain', 'domain_source', 'domain_aa', 'domain_half',
    'gc_pct', 't7_substitutions', 'ivt_target_GGN18', 'ivt_oligo_53nt', 'flags',
  ];
  const rows = guides.map((g, i) => [
    i + 1, g.tier, g.score, g.lindel.toFixed(1), g.protospacer, g.pam,
    g.strandRel, meta.chrom ?? '', g.cutGenomic, g.cdsPos + 1, g.aaPos,
    (100 * g.cdsFraction).toFixed(1), g.exon,
    g.domain ? g.domain.name : '', g.domain ? g.domain.source : '',
    g.domain ? `${g.domain.start}-${g.domain.end}` : '',
    g.domainHalf ?? '', g.gc, g.t7Subs, g.ivtTarget, g.ivtOligo,
    g.notes.join('; '),
  ]);
  const esc = (v) => { const s = String(v ?? ''); return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s; };
  const header = [
    `# gRNA design — Lin et al. 2025 NAR gkaf180 rules`,
    `# gene,${meta.gene}`, `# species,${meta.species}`, `# transcript,${meta.transcript}`,
    `# protein_length_aa,${meta.proteinLength}`, `# cds_length_nt,${meta.cdsLength}`,
    `# generated,${new Date().toISOString()}`,
    `# NOTE: off-target sites are not evaluated here — confirm the chosen guides in CRISPOR.`,
  ].join('\n');
  return `${header}\n${head.join(',')}\n${rows.map((r) => r.map(esc).join(',')).join('\n')}\n`;
}
