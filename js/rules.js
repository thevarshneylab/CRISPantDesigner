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

const PAM_OK = (c1, c2) => c1 === 'G' && c2 === 'G';

/**
 * Enumerate every NGG protospacer whose cut site lands inside the CDS.
 *
 * The 60 bp Lindel context is laid out as 13 nt upstream + 20 nt protospacer +
 * 3 nt PAM + 24 nt downstream, putting the blunt cut at index 30.
 */
export function enumerateGuides(model) {
  const { seq, rc, L, cdsIdx, exonAt, cdsLength } = model;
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
      spansJunction: !spansOneExon(exonAt, cutLocal, strandRel, rawIdx, L),
    });
  };

  // Transcript-sense guides.
  for (let p = 13; p + 47 <= L; p++) {
    if (!PAM_OK(seq[p + 21], seq[p + 22])) continue;
    const ctx = seq.slice(p - 13, p + 47);
    if (!/^[ACGT]{60}$/.test(ctx)) continue;
    push('+', seq.slice(p, p + 20), seq.slice(p + 20, p + 23), ctx, p + 17, p);
  }

  // Antisense guides: enumerate on the reverse complement, map the cut back.
  // rc index j corresponds to local index L-1-j, so a cut between rc j=q+16 and
  // q+17 sits between local L-q-18 and L-q-17; the transcript-3' side is L-q-17.
  for (let q = 13; q + 47 <= L; q++) {
    if (!PAM_OK(rc[q + 21], rc[q + 22])) continue;
    const ctx = rc.slice(q - 13, q + 47);
    if (!/^[ACGT]{60}$/.test(ctx)) continue;
    push('-', rc.slice(q, q + 20), rc.slice(q + 20, q + 23), ctx, L - q - 17, q);
  }

  guides.sort((a, b) => a.cdsPos - b.cdsPos);
  return guides;
}

/** True when the whole 23 nt target lies within a single exon. */
function spansOneExon(exonAt, cutLocal, strandRel, rawIdx, L) {
  const lo = strandRel === '+' ? rawIdx : L - 1 - (rawIdx + 22);
  const hi = strandRel === '+' ? rawIdx + 22 : L - 1 - rawIdx;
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
  g.gc = Math.round(100 * ((g.protospacer.match(/[GC]/g) || []).length) / 20);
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
    'rank', 'tier', 'composite_score', 'lindel_frameshift', 'protospacer_20nt', 'pam',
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
