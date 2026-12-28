import { enumerateGuides } from '../js/rules.js';
const COMP={A:'T',C:'G',G:'C',T:'A'};
const rcs=s=>[...s].reverse().map(c=>COMP[c]).join('');
const rnd=n=>Array.from({length:n},()=>'ACGT'[Math.floor(Math.random()*4)]).join('');

function mockModel(seq, strand=1, tStart=1000){
  const L=seq.length;
  const cdsIdx=new Int32Array(L); for(let i=0;i<L;i++) cdsIdx[i]=i;
  const exonAt=new Int32Array(L).fill(1);
  const tEnd=tStart+L-1;
  return {seq, rc:rcs(seq), L, cdsIdx, exonAt, cdsLength:L, exons:[{lo:0,hi:L-1,number:1}],
          toGenomic:x=> strand===1? tStart+x : tEnd-x};
}

let fail=0;
const ok=(c,m)=>{ if(!c){console.log('FAIL:',m); fail++;} };

// ---- Forward-strand guide planted at a known offset
{
  let seq = rnd(300).split('');
  const p=100;
  const proto='ACGTACGTACGTACGTACGT', pam='AGG';
  for(let i=0;i<20;i++) seq[p+i]=proto[i];
  for(let i=0;i<3;i++) seq[p+20+i]=pam[i];
  seq=seq.join('');
  const m=mockModel(seq);
  const g=enumerateGuides(m).find(x=>x.strandRel==='+'&&x.protospacer===proto);
  ok(!!g,'forward guide found');
  ok(g.pam===pam, `forward PAM ${g?.pam}`);
  ok(g.cutLocal===p+17, `forward cut3p ${g?.cutLocal} expected ${p+17}`);
  ok(g.cdsPos===p+17, `forward cdsPos`);
  // context: index 13..32 must be the protospacer, 33..35 the PAM, and come from the genome
  ok(g.context.slice(13,33)===proto && g.context.slice(33,36)===pam, 'forward 60mer layout');
  ok(seq.slice(p-13,p+47)===g.context, 'forward context matches genome slice');
}

// ---- Reverse-strand guide: plant revcomp(target) in the genome
{
  let seq = rnd(300).split('');
  const m0=120;
  const proto='TTGCATGCATGCATGCATGC', pam='TGG';
  const target=proto+pam, planted=rcs(target);
  for(let i=0;i<23;i++) seq[m0+i]=planted[i];
  seq=seq.join('');
  const m=mockModel(seq);
  const g=enumerateGuides(m).find(x=>x.strandRel==='-'&&x.protospacer===proto);
  ok(!!g,'reverse guide found');
  ok(g.pam===pam, `reverse PAM ${g?.pam}`);
  ok(g.cutLocal===m0+6, `reverse cut3p ${g?.cutLocal} expected ${m0+6}`);
  // the genomic footprint must revcomp back to the protospacer+PAM
  ok(rcs(seq.slice(m0,m0+23))===target, 'reverse genomic footprint revcomps to target');
  ok(g.context.slice(13,33)===proto && g.context.slice(33,36)===pam,'reverse 60mer layout');
}

// ---- cut site is always 3 bp 5' of the PAM, on both strands, for every guide
{
  const seq=rnd(600); const m=mockModel(seq);
  const gs=enumerateGuides(m);
  let bad=0;
  for(const g of gs){
    // reconstruct: in 60mer space the cut is between index 29 and 30
    const up=g.context.slice(0,30), dn=g.context.slice(30);
    if(up.length!==30||dn.length!==30) bad++;
    // protospacer bases 17..19 plus PAM sit downstream of the cut
    if(g.context.slice(30,33)!==g.protospacer.slice(17,20)) bad++;
  }
  ok(bad===0, `cut placement consistent across ${gs.length} guides (${bad} bad)`);
  console.log('   enumerated', gs.length, 'guides in 600 bp');
}

// ---- minus-strand transcript: genomic coordinate direction
{
  const seq=rnd(300); const m=mockModel(seq,-1,5000);
  const gs=enumerateGuides(m);
  ok(gs.every(g=>g.cutGenomic===5000+299-g.cutLocal),'minus-strand genomic mapping');
}

console.log(fail? `\n${fail} FAILURES` : '\nAll coordinate tests passed.');
