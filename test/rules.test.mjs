/*
 * Rule-engine checks: tiering, the first-half domain rule, the T7 5'-GG rule
 * and pair spacing, on hand-built guides.
 *
 *   node test/rules.test.mjs
 */
import { scoreGuide, suggestPairs, RULES } from '../js/rules.js';

let fail = 0;
const ok = (c, m) => { if (!c) { console.log('  FAIL:', m); fail++; } else console.log('  ok  ', m); };

const DOM = [{ key: 'd1', name: 'Homeodomain', source: 'Smart', start: 100, end: 200, preferred: true }];
// midpoint of a 100-200 domain is 150, so aa<=150 is the N-terminal half
const guide = (o) => scoreGuide({
  protospacer: 'GGACGTACGTACGTACGTAC', pam: 'TGG', lindel: 80, aaPos: 120,
  cdsFraction: 0.4, exon: 1, cutGenomic: 1000, spansJunction: false, ...o,
}, DOM, o.route || 'synthetic');

console.log('tiering');
ok(guide({}).tier === 'A', 'in-domain N-half, Lindel 80 -> tier A');
ok(guide({ aaPos: 180 }).tier === 'B', 'C-terminal half demotes to B (rule 2)');
ok(guide({ lindel: 70 }).tier === 'B', 'Lindel 70 demotes to B (rule 3)');
ok(guide({ aaPos: 300 }).tier === 'C', 'outside the domain is at best C (rule 1)');
ok(guide({ cdsFraction: 0.95 }).tier === 'X', 'cut past 90% of the CDS is excluded (rule 4)');
ok(guide({ aaPos: 150 }).domainHalf === 'N', 'the exact midpoint counts as the N-terminal half');
ok(guide({ aaPos: 151 }).domainHalf === 'C', 'one past the midpoint is the C-terminal half');

console.log('T7 rule 5');
ok(guide({ protospacer: 'ACACGTACGTACGTACGTAC', route: 't7' }).tier === 'B',
   'no G in the first two bases demotes under T7');
ok(guide({ protospacer: 'ACACGTACGTACGTACGTAC', route: 'synthetic' }).tier === 'A',
   'the same target is tier A as a synthetic guide');
ok(guide({ protospacer: 'GACGTACGTACGTACGTACG', route: 't7' }).tier === 'A',
   'one G in the first two bases is fine under T7');
ok(guide({ protospacer: 'GACGTACGTACGTACGTACG', route: 't7' }).ivtTarget.startsWith('GG'),
   'the IVT template is rewritten to start GG');
ok(guide({ protospacer: 'GGACGTTTTGTACGTACGTA', route: 't7' }).tier === 'X',
   'TTTT is excluded under T7 (terminates transcription)');
ok(guide({ protospacer: 'GGACGTTTTGTACGTACGTA', route: 'synthetic' }).tier === 'A',
   'TTTT is acceptable for a synthetic guide');

console.log('oligo assembly');
const g = guide({ protospacer: 'GGACGTACGTACGTACGTAC', route: 't7' });
ok(g.ivtOligo.length === 53, `IVT oligo is 53 nt (got ${g.ivtOligo.length})`);
ok(g.ivtOligo.startsWith('TTAATACGACTCACTATA') && g.ivtOligo.endsWith('GTTTTAGAGCTAGAA'),
   'oligo = T7 promoter + GG-N18 + scaffold overlap');

console.log('pair spacing, rule 6');
const mk = (cut, aa, exon) => guide({ cutGenomic: cut, aaPos: aa, exon });
const tooClose = suggestPairs([mk(1000, 120, 1), mk(1060, 125, 1)]);
ok(tooClose.length === 0, `pairs closer than ${RULES.MIN_PAIR_SPACING} bp are rejected`);
const farEnough = suggestPairs([mk(1000, 120, 1), mk(1500, 140, 2)]);
ok(farEnough.length === 1 && farEnough[0].spacing === 500, 'a 500 bp pair in different exons is offered');
ok(farEnough[0].reasons.some((r) => /different exons/.test(r)), 'the pair says why it was chosen');

console.log(fail ? `\n${fail} FAILED` : '\nPASS');
process.exit(fail ? 1 : 0);
