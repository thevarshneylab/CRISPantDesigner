/*
 * Checks the browser Lindel port against predictions from the reference Python
 * implementation (shendurelab/Lindel). Regenerate the fixture with
 * tools/make_reference.py if you ever rebuild the weights.
 *
 *   node test/lindel.test.mjs
 */
import fs from 'fs';
import path from 'path';
import { fileURLToPath } from 'url';
import { LindelModel } from '../js/lindel.js';
import WEIGHTS_B64 from '../model/lindel_weights.js';

const here = path.dirname(fileURLToPath(import.meta.url));
const prereq = JSON.parse(fs.readFileSync(path.join(here, '../model/lindel_prereq.json'), 'utf8'));
const refs = JSON.parse(fs.readFileSync(path.join(here, 'ref_predictions.json'), 'utf8'));

const bin = Buffer.from(WEIGHTS_B64, 'base64');
const model = new LindelModel(bin.buffer.slice(bin.byteOffset, bin.byteOffset + bin.byteLength), prereq);

let maxFs = 0, maxSum = 0, maxCls = 0, order = 0, errors = 0;
for (const r of refs) {
  const p = model.predict(r.seq);
  if (p.error) { console.error('ERROR', r.seq, p.error); errors++; continue; }
  maxFs = Math.max(maxFs, Math.abs(p.frameshift - r.fs));
  let s = 0; for (const v of p.classes) s += v;
  maxSum = Math.max(maxSum, Math.abs(s - r.yhat_sum));
  const top = model.topClasses(p.classes, 8);
  for (let i = 0; i < r.top.length; i++) {
    if (top[i].cls !== r.top[i].cls) order++;
    maxCls = Math.max(maxCls, Math.abs(top[i].freq - r.top[i].f));
  }
}

const t0 = Date.now();
for (let i = 0; i < 500; i++) model.predict(refs[i % refs.length].seq);
const rate = Math.round(500 / ((Date.now() - t0) / 1000));

console.log(`sequences checked        ${refs.length}`);
console.log(`max frameshift error     ${maxFs.toExponential(2)}  (= ${(maxFs * 100).toFixed(4)} on the 0-100 scale)`);
console.log(`max class-probability err ${maxCls.toExponential(2)}`);
console.log(`max |sum(y) - 1| drift   ${maxSum.toExponential(2)}`);
console.log(`top-8 ordering mismatches ${order}`);
console.log(`throughput               ${rate} guides/sec`);

// float16 weights cost ~2e-3 on any logit; anything past 1e-3 on the 0-1
// frameshift scale would mean the port itself has drifted, not the rounding.
const ok = errors === 0 && order === 0 && maxFs < 1e-3 && maxSum < 1e-5;
console.log(ok ? '\nPASS' : '\nFAIL');
process.exit(ok ? 0 : 1);
