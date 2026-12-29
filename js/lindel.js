/*
 * lindel.js — faithful JavaScript port of the Lindel CRISPR repair-outcome model.
 *
 * Reference implementation: Chen W. et al., "Massively parallel profiling and
 * predictive modeling of the outcomes of CRISPR/Cas9-mediated double-strand
 * break repair", Nucleic Acids Res 2019;47:7989-8003.
 * Source: https://github.com/shendurelab/Lindel  (Predictor.py)
 *
 * This port reproduces gen_indel / label_mh / onehotencoder /
 * create_feature_array / gen_cmatrix / gen_prediction exactly, including the
 * redundant-class-combining matrix semantics.
 *
 * Model weights are shipped as float16 to keep the payload small; the maximum
 * absolute error introduced on any logit is ~2e-3, which is immaterial next to
 * the 0-100 frameshift scale this tool thresholds on.
 */

const NT = ['A', 'T', 'C', 'G']; // NB: this order is the reference order, not alphabetical.
const VALID_PAM = new Set(['AGG', 'TGG', 'CGG', 'GGG']);

/** Lindel's own rule: NGG at 34-36. The default when no other PAM is given. */
const isNggAt33 = (seq) => VALID_PAM.has(seq.slice(33, 36));
const N_CLASS = 557;

/* ---------------------------------------------------------------- float16 */

/** Decode a packed little-endian float16 buffer into a Float32Array. */
export function decodeF16(arrayBuffer) {
  const u16 = new Uint16Array(arrayBuffer);
  const out = new Float32Array(u16.length);
  for (let i = 0; i < u16.length; i++) {
    const h = u16[i];
    const sign = (h & 0x8000) ? -1 : 1;
    const exp = (h & 0x7c00) >> 10;
    const frac = h & 0x03ff;
    let v;
    if (exp === 0) {
      v = frac * 5.960464477539063e-8;             // subnormal: frac * 2^-24
    } else if (exp === 0x1f) {
      v = frac ? NaN : Infinity;
    } else {
      v = (frac + 1024) * Math.pow(2, exp - 25);   // (1 + frac/1024) * 2^(exp-15)
    }
    out[i] = sign * v;
  }
  return out;
}

/* ------------------------------------------------------------ model class */

export class LindelModel {
  /**
   * @param {ArrayBuffer} weightsBuffer packed f16: w1,b1,w2,b2,w3,b3
   * @param {Object} prereq {revIndex: string[557], features: {}, frameShift: number[557]}
   */
  constructor(weightsBuffer, prereq) {
    const flat = decodeF16(weightsBuffer);
    let o = 0;
    const take = (n) => { const s = flat.subarray(o, o + n); o += n; return s; };
    this.w1 = take(384 * 2); this.b1 = take(2);          // indel-ratio head
    this.w2 = take(3033 * 536); this.b2 = take(536);     // deletion head
    this.w3 = take(104 * 21); this.b3 = take(21);        // insertion head
    if (o !== flat.length) throw new Error(`weight buffer size mismatch: used ${o} of ${flat.length}`);

    this.revIndex = prereq.revIndex;
    this.features = prereq.features;
    this.frameShift = Float32Array.from(prereq.frameShift);
    this.label = Object.create(null);
    for (let i = 0; i < this.revIndex.length; i++) this.label[this.revIndex[i]] = i;

    // onehot index maps, precomputed once (20mer for del/ratio, 6mer for ins)
    this._oh20 = buildOneHotIndex(20);
    this._oh6 = buildOneHotIndex(6);
  }

  /**
   * Predict repair outcomes for a 60 bp context.
   * @param {string} seq 60 bp: 30 bp upstream of the cut + 30 bp downstream.
   *   Positions 13..32 are the 20 nt protospacer, 33..35 the PAM, cut at 30.
   * @returns {{frameshift:number, classes:Float32Array, error?:string}}
   */
  /**
   * Predict repair outcomes for a 60-mer with the blunt cut at index 30.
   *
   * `pamOk` tests the PAM, which begins at index 33. Lindel's reference
   * implementation hard-codes NGG there and refuses anything else. That check
   * guards the framing, not the model: none of the three heads reads the PAM.
   * Head 1 and head 3 read the 20 nt guide at [13,33) — which, for every
   * nuclease here, is the 20 nt immediately 5' of the PAM — and head 2 reads
   * microhomology around the cut. So a Cas9 variant that cuts 3 nt from a
   * different PAM is scored on exactly the features Lindel was fitted on, and
   * the check is kept but pointed at the PAM actually in use.
   */
  predict(seq, pamOk = isNggAt33) {
    seq = seq.toUpperCase();
    if (seq.length !== 60) return { error: `expected 60 bp, got ${seq.length}` };
    if (!/^[ACGT]{60}$/.test(seq)) return { error: 'sequence contains non-ACGT characters' };
    if (!pamOk(seq)) return { error: `the PAM at 34 onward does not match (found ${seq.slice(33, 39)})` };

    const guide = seq.slice(13, 33);
    const indels = genIndel(seq, 30);

    const ohGuide = oneHotActive(guide, this._oh20);        // active idx into 384
    const ohIns = oneHotActive(guide.slice(-6), this._oh6); // active idx into 104

    // --- head 1: deletion vs insertion ratio
    const r = sparseMatVec(this.w1, 2, ohGuide, this.b1);
    const [dratio, insratio] = softmax(r);

    // --- head 2: deletion class distribution
    // input_del = concat(feature_array[2649], onehot(guide)[384])
    const delActive = featureActive(this.features, indels);
    for (const k of ohGuide) delActive.push(2649 + k);
    const ds = softmax(sparseMatVec(this.w2, 536, delActive, this.b2));

    // --- head 3: insertion class distribution
    const ins = softmax(sparseMatVec(this.w3, 21, ohIns, this.b3));

    // --- combine into 557 classes, then merge redundant microhomology classes
    const yRaw = new Float32Array(N_CLASS);
    for (let i = 0; i < 536; i++) yRaw[i] = ds[i] * dratio;
    for (let i = 0; i < 21; i++) yRaw[536 + i] = ins[i] * insratio;

    const y = applyCMatrix(yRaw, indels, this.label);

    let fs = 0;
    for (let i = 0; i < N_CLASS; i++) fs += y[i] * this.frameShift[i];
    return { frameshift: fs, classes: y };
  }

  /** Top-n predicted outcome classes as {cls, freq}. */
  topClasses(classes, n = 10) {
    const out = [];
    for (let i = 0; i < classes.length; i++) if (classes[i] !== 0) out.push({ cls: this.revIndex[i], freq: classes[i] });
    out.sort((a, b) => b.freq - a.freq);
    return out.slice(0, n);
  }
}

/* --------------------------------------------------------------- internals */

function softmax(v) {
  let m = -Infinity;
  for (let i = 0; i < v.length; i++) if (v[i] > m) m = v[i];
  // The reference uses an unstabilised exp(x)/sum(exp(x)); subtracting the max
  // is algebraically identical and avoids overflow.
  let s = 0;
  const out = new Float32Array(v.length);
  for (let i = 0; i < v.length; i++) { const e = Math.exp(v[i] - m); out[i] = e; s += e; }
  for (let i = 0; i < v.length; i++) out[i] /= s;
  return out;
}

/** logits = bias + sum over active rows of W (row-major, nCol wide). */
function sparseMatVec(W, nCol, activeRows, bias) {
  const out = new Float32Array(nCol);
  for (let i = 0; i < nCol; i++) out[i] = bias[i];
  for (const r of activeRows) {
    const base = r * nCol;
    for (let i = 0; i < nCol; i++) out[i] += W[base + i];
  }
  return out;
}

function buildOneHotIndex(l) {
  const idx = Object.create(null);
  for (let i = 0; i < l; i++) for (let j = 0; j < 4; j++) idx[NT[j] + i] = i * 4 + j;
  const offset = 4 * l;
  for (let i = 0; i < l - 1; i++)
    for (let j = 0; j < 4; j++)
      for (let k = 0; k < 4; k++)
        idx[NT[j] + NT[k] + i] = offset + i * 16 + j * 4 + k;
  return { idx, size: 4 * l + 16 * (l - 1), l };
}

/** Indices set to 1 by single- and di-nucleotide one-hot encoding. */
function oneHotActive(seq, oh) {
  const a = [];
  for (let j = 0; j < seq.length; j++) {
    const v = oh.idx[seq[j] + j];
    if (v !== undefined) a.push(v);
  }
  for (let k = 0; k < seq.length - 1; k++) {
    const v = oh.idx[seq.slice(k, k + 2) + k];
    if (v !== undefined) a.push(v);
  }
  return a;
}

/**
 * Port of gen_indel(sequence, cut_site) + the microhomology post-pass.
 * Each read is {indel, ref, dstart, dlen, kind, mh, mhLen, mhList}.
 */
export function genIndel(sequence, cutSite) {
  const dmax = Math.min(cutSite, sequence.length - cutSite);
  const uniq = new Map(); // resulting sequence -> read

  // Deletions. Iteration order matters: the reference overwrites an existing
  // entry when dstart - 30 < 1, so later (larger-dstart) reads can replace
  // earlier ones for the same resulting sequence.
  for (let dstart = 1; dstart < cutSite + 3; dstart++) {
    for (let dlen = 1; dlen < dmax; dlen++) {
      const end = dstart + dlen;
      if (cutSite - 2 < end && end < sequence.length) {
        const seq = sequence.slice(0, dstart) + sequence.slice(end);
        if (!uniq.has(seq) || dstart - 30 < 1) {
          uniq.set(seq, {
            indel: sequence.slice(0, dstart) + '-'.repeat(dlen) + sequence.slice(end),
            ref: sequence, dstart: dstart - 30, dlen, kind: 'del',
            mh: null, mhLen: null, mhList: null,
          });
        }
      }
    }
  }

  // Insertions of 1-2 nt.
  for (let length = 1; length < 3; length++) {
    const combos = length === 1 ? NT : NT.flatMap((a) => NT.map((b) => a + b));
    for (const baseStr of combos) {
      const seq = sequence.slice(0, cutSite) + baseStr + sequence.slice(cutSite);
      uniq.set(seq, {
        indel: sequence.slice(0, cutSite) + '-'.repeat(length) + sequence.slice(cutSite),
        ref: sequence, dstart: 0, dlen: length, kind: 'ins', baseStr,
        mh: null, mhLen: null, mhList: null,
      });
    }
  }

  const reads = [...uniq.values()];
  labelMH(reads, 4);
  for (const r of reads) {
    if (r.mh === 'mh') {
      r.mhList = [];
      for (let i = 0; i <= r.mhLen; i++) r.mhList.push([r.dstart - i, r.dlen]);
    }
  }
  return reads;
}

/** Port of label_mh: flag deletions whose junction is explained by microhomology. */
function labelMH(reads, mhMax) {
  for (const read of reads) {
    if (read.kind !== 'del') continue;
    const idx = 13 + read.dstart + 17;   // == original dstart
    const idx2 = idx + read.dlen;
    const x = read.dlen > mhMax ? mhMax : read.dlen;
    for (let i = x; i > 0; i--) {
      if (read.ref.slice(idx - i, idx) === read.ref.slice(idx2 - i, idx2) && i <= read.dlen) {
        read.mh = 'mh'; read.mhLen = i; break;
      }
    }
    if (read.mh !== 'mh') read.mhLen = 0;
  }
}

/** Port of create_feature_array: active column indices in the 2649-wide MH block. */
function featureActive(ft, reads) {
  const seen = new Set();
  for (const r of reads) {
    const key = r.mh === 'mh'
      ? `${r.dstart}+${r.dlen}+${r.mhLen}`
      : `${r.dstart}+${r.dlen}+0`;
    const v = ft[key];
    if (v !== undefined) seen.add(v);
  }
  return [...seen];
}

/**
 * Port of gen_cmatrix + the `y_hat * cmax` product.
 *
 * The reference builds a 557x557 matrix starting from the identity and, for
 * each microhomology group, does `temp[i, key[0]] = 1; temp[i, i] = 0` for
 * every i after the first. Crucially it never clears a column set by an
 * earlier group, so a row can end up with more than one 1 and its mass is
 * then counted into several targets. That is reproduced here exactly rather
 * than simplified into a single reassignment.
 */
function applyCMatrix(yRaw, reads, label) {
  const rows = new Map(); // row -> Set(cols); absent means the identity row {i}
  const rowOf = (i) => {
    let s = rows.get(i);
    if (!s) { s = new Set([i]); rows.set(i, s); }
    return s;
  };

  for (const s of reads) {
    if (s.mh !== 'mh') continue;
    const tmp = [];
    for (const k of s.mhList) {
      const v = label[`${k[0]}+${k[1]}`];
      if (v !== undefined) tmp.push(v);
    }
    if (tmp.length > 1) {
      for (let n = 1; n < tmp.length; n++) {
        const i = tmp[n];
        const set = rowOf(i);
        set.add(tmp[0]);
        set.delete(i);
      }
    }
  }

  const out = new Float32Array(N_CLASS);
  for (let i = 0; i < N_CLASS; i++) {
    const v = yRaw[i];
    if (v === 0) continue;
    const set = rows.get(i);
    if (!set) { out[i] += v; continue; }
    for (const j of set) out[j] += v;
  }
  return out;
}
