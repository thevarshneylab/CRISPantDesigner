/*
 * PAM engine: IUPAC matching, and the claim the whole feature rests on —
 * that changing the PAM moves nothing about the Lindel window except where
 * the protospacer sits inside it.
 *
 *   node test/pam.test.mjs
 */
import { enumerateGuides, compilePam, isValidPam, NUCLEASES, DEFAULT_NUCLEASE } from '../js/rules.js';

const COMP = { A:'T', C:'G', G:'C', T:'A' };
const rcs = (s) => [...s].reverse().map((c) => COMP[c]).join('');
// xorshift32, deterministic so a failure reproduces. An LCG is wrong here:
// its low bits have period 4, so `seed % 4` yields a sequence with no GG in it.
let seed = 20250101;
const rnd = (n) => Array.from({ length: n }, () => {
  seed ^= seed << 13; seed ^= seed >>> 17; seed ^= seed << 5; seed |= 0;
  return 'ACGT'[(seed >>> 8) & 3];
}).join('');

function mockModel(seq) {
  const L = seq.length;
  const cdsIdx = new Int32Array(L); for (let i = 0; i < L; i++) cdsIdx[i] = i;
  return { seq, rc: rcs(seq), L, cdsIdx, exonAt: new Int32Array(L).fill(1), cdsLength: L,
           exons: [{ lo:0, hi:L-1, number:1 }], toGenomic: (x) => 1000 + x };
}

let fail = 0;
const ok = (c, m) => { if (!c) { console.log('  FAIL:', m); fail++; } else console.log('  ok  ', m); };

console.log('IUPAC codes');
const cases = [
  ['NGG','AGG',true], ['NGG','AGA',false],
  ['NRN','AGC',true],  ['NRN','AAC',true],  ['NRN','ACC',false], ['NRN','ATC',false],
  ['NYN','ACC',true],  ['NYN','ATC',true],  ['NYN','AGC',false], ['NYN','AAC',false],
  ['NAA','TAA',true],  ['NAA','TAG',false],
  ['NGK','AGG',true],  ['NGK','AGT',true],  ['NGK','AGA',false],
  ['NNGRRT','CCGAAT',true], ['NNGRRT','CCGACT',false],
  ['NNNRRT','CCCGGT',true], ['NNNRRT','CCCGGA',false],
  ['NGCG','AGCG',true], ['NGCG','AGCA',false],
];
for (const [pam, s, want] of cases) ok(compilePam(pam)(s, 0) === want, `${pam} vs ${s} -> ${want}`);
ok(compilePam('NGG')('AG', 0) === false, 'a PAM running off the end does not match');

console.log('PAM validation');
ok(isValidPam('NGG') && isValidPam('nrn') && isValidPam('NNGRRT'), 'accepts real PAMs');
ok(!isValidPam('') && !isValidPam('N') && !isValidPam('NXG') && !isValidPam('NGGGGGGGGG'),
   'rejects empty, too short, bad letters, too long');

console.log('the 60-mer layout holds for every nuclease, both strands');
const m = mockModel(rnd(4000));
for (const nuc of NUCLEASES) {
  const S = nuc.spacer, P = nuc.pam.length;
  const gs = enumerateGuides(m, nuc);
  ok(gs.length > 0, `${nuc.pam} finds guides (${gs.length})`);
  const bad = gs.filter((g) =>
    g.context.length !== 60 ||
    g.protospacer.length !== S ||
    g.pam.length !== P ||
    g.context.slice(33 - S, 33) !== g.protospacer ||
    g.context.slice(33, 33 + P) !== g.pam);
  ok(bad.length === 0, `${nuc.pam}: protospacer at ctx[${33-S}..33], PAM at ctx[33..${33+P}] for all ${gs.length}`);
  const strands = new Set(gs.map((g) => g.strandRel));
  ok(strands.has('+') && strands.has('-'), `${nuc.pam}: both strands enumerated`);
  ok(gs.every((g) => compilePam(nuc.pam)(g.pam, 0)), `${nuc.pam}: every reported PAM really matches`);
}

console.log('PAM set relationships');
const cuts = (nuc) => new Set(enumerateGuides(m, nuc).map((g) => `${g.strandRel}${g.cutLocal}`));
const ngg = cuts(NUCLEASES.find((n) => n.pam === 'NGG'));
const ngn = cuts(NUCLEASES.find((n) => n.pam === 'NGN'));
const nrn = cuts(NUCLEASES.find((n) => n.pam === 'NRN'));
const nyn = cuts(NUCLEASES.find((n) => n.pam === 'NYN'));
ok([...ngg].every((x) => ngn.has(x)), 'every NGG site is an NGN site');
ok([...ngg].every((x) => nrn.has(x)), 'every NGG site is an SpRY NRN site');
ok([...nrn].every((x) => !nyn.has(x)), 'NRN and NYN are disjoint (R and Y partition the bases)');
ok(nrn.size + nyn.size === cuts({ pam: 'NNN', spacer: 20 }).size, 'NRN + NYN together are exactly NNN');
ok(ngn.size > ngg.size, `NGN is more permissive than NGG (${ngn.size} vs ${ngg.size})`);

console.log('spacer length is honoured');
{
  const sa = NUCLEASES.find((n) => n.id === 'sacas9');
  const gs = enumerateGuides(m, sa);
  ok(gs.every((g) => g.protospacer.length === 21), 'SaCas9 protospacers are 21 nt');
  ok(gs.every((g) => g.context.slice(12, 33) === g.protospacer), 'SaCas9 protospacer sits at ctx[12..33]');
  const nme = enumerateGuides(m, NUCLEASES.find((n) => n.id === 'nme2'));
  ok(nme.every((g) => g.protospacer.length === 24 && g.context.slice(9, 33) === g.protospacer),
     'Nme2Cas9 protospacers are 24 nt at ctx[9..33]');
}

console.log('default is unchanged');
ok(DEFAULT_NUCLEASE.pam === 'NGG' && DEFAULT_NUCLEASE.spacer === 20, 'default nuclease is SpCas9 NGG/20');
{
  const a = enumerateGuides(m).map((g) => g.id).join(',');
  const b = enumerateGuides(m, DEFAULT_NUCLEASE).map((g) => g.id).join(',');
  ok(a === b, 'calling with no nuclease is identical to passing SpCas9');
}

console.log(fail ? `\n${fail} FAILED` : '\nPASS');
process.exit(fail ? 1 : 0);
