# CRISPant Designer

A guide RNA design tool for high-penetrance F0 CRISPR screening ("crispants") in
zebrafish and other model organisms. It applies the gRNA selection rules
established in:

> Lin S-J, Huang K, Petree C, Qin W, Varshney P, Varshney GK.
> **Optimizing gRNA selection for high-penetrance F0 CRISPR screening for
> interrogating disease gene function.**
> *Nucleic Acids Research* 2025;53:gkaf180.
> https://doi.org/10.1093/nar/gkaf180

**Live tool: https://thevarshneylab.github.io/CRISPantDesigner/**

Everything runs in the browser. There is no server and no install: enter a gene
symbol, and the page fetches the gene model from Ensembl, scores every target,
and ranks the results.

---

## Nucleases

SpCas9 (NGG) is the default and the nuclease the published rules were derived
with. Other Cas9 variants can be selected, and a custom PAM entered in IUPAC
codes. PAM and spacer length for each follow CRISPOR's own enzyme table
(`crispor.py`, `pamDesc`), so a guide designed here is described the same way
CRISPOR describes it when you paste it there for an off-target search.

| Nuclease | PAM | Spacer |
|---|---|---|
| SpCas9 | NGG | 20 |
| SpG | NGN | 20 |
| SpRY | NRN (high efficiency) / NYN (low efficiency) | 20 |
| iSpyMacCas9 | NAA | 20 |
| xCas9 | NGK | 20 |
| SpCas9-VQR / -VRER | NGA / NGCG | 20 |
| ScCas9 (*S. canis*) | NNG | 20 |
| SaCas9 / KKH SaCas9 | NNGRRT / NNNRRT | 21 |
| Nme2Cas9 | NNNNCC | 24 |

Only Cas9-type nucleases with a 3′ PAM and a blunt cut 3 nt from it are
offered. Lindel's 60 nt window is defined by the cut, not the protospacer, so
it is unchanged when the PAM changes, and the 20 nt the model reads are always
the 20 nt immediately 5′ of the PAM. Cas12a and its relatives are deliberately
absent: a 5′ PAM and a staggered cut far from it put the break in a different
sequence context, and neither Lindel nor the Lin et al. thresholds carry over.

Two caveats when you leave NGG. The Lindel ≥ 75 threshold was calibrated on
SpCas9 data, so tiers are a guide rather than the published rule; and
off-target risk rises with a relaxed PAM, which makes the CRISPOR check more
important, not less. The tool says both on screen when a non-NGG PAM is picked.

## What it does

1. Looks up the gene in **Ensembl REST** — transcripts, exon coordinates, CDS,
   and protein domain annotations (SMART, Pfam, PROSITE and others).
2. Enumerates every **protospacer on both strands of genomic sequence** whose
   cut site falls in the CDS, for the chosen nuclease's PAM.
3. Predicts the repair outcome for each one with **Lindel**, ported to run in
   the browser.
4. Ranks and tiers the guides against the paper's rules, draws a protein map,
   and proposes one- or two-guide injections.
5. Exports a CSV of every candidate and ready-to-order T7 IVT template oligos.

### The rules it encodes

| # | Rule | Evidence in the paper |
|---|------|----------------------|
| 1 | Cut inside an annotated functional domain | Fig 1F — in-domain guides gave stronger, less variable penetrance |
| 2 | Target the **N-terminal half** of the domain ("first-half domain rule") | Fig 1A–D — C-terminal-half guides were variable across *noto*, *rx3*, *rtf1*, *hars*, *gars1* |
| 3 | **Lindel > 75** | Fig 2A,B — above threshold gave high KO scores, below it low; high-penetrance guides averaged 75 ± 11 (Fig 1G) |
| 4 | Stay clear of the 3′ end of the CDS | *slc45a2*_13 and _14 failed there |
| 5 | For T7 IVT obey 5′-GG(N)₁₈NGG | Discussion — targets with ≥1 G in the first two bases, the other replaced by G, exceeded 80% penetrance |
| 6 | One or two guides, cut sites well separated | Fig 1B,C — pairs at 14, 21, 47, 61, 75 and 96 bp gave low penetrance |

Efficiency predictors (Doench, Chari, Wang, CRISPRscan) are deliberately **not**
used for ranking: Fig 2C showed they do not track phenotypic penetrance.

### Tiers

| Tier | Meaning |
|------|---------|
| **A** | Clears every applicable rule |
| **B** | One rule relaxed — the row names which |
| **C** | Usable at a push |
| **D** | Does not meet the bar |
| **X** | Excluded (T7 terminator, or past 90% of the CDS) |

### Synthesis route

The 5′-GG requirement applies only to T7 in vitro transcription. The paper
recommends synthetic guides precisely because that constraint narrows the usable
pool, so the tool defaults to **synthetic** and applies rule 5 only when you
switch to **T7**. On zebrafish *noto* this is the difference between 6 and 1
tier-A guides.

---

## Using it

The layout is a genome browser: a pinned gene map that stays on screen above a
dense, scrolling list of every candidate site.

| Key | Action |
|-----|--------|
| <kbd>↑</kbd> <kbd>↓</kbd> | move the cursor through candidate sites |
| <kbd>Enter</kbd> | open the detail panel; it then follows the cursor |
| <kbd>/</kbd> | jump to the gene box |
| <kbd>Esc</kbd> | close the export dialog |

Clicking a triangle on the map, or a guide in a suggested pair, jumps to that
row and opens its details. The detail panel shows the 60 bp target context with
the cut marked, the predicted indel spectrum from Lindel, every rule note in
full, and the sequence to order.

---

## What it does not do

**Off-target sites are not evaluated.** A genome-wide off-target search needs the
whole assembly and cannot run in a browser. Before ordering, paste the chosen
protospacers into [CRISPOR](http://crispor.tefor.net/) against the same genome
and check the off-target profile — the paper recommends CRISPOR because it
combines Lindel with off-target prediction. Nothing here replaces that step.

The tool does not model base editors or prime editors.

---

## Validation

### Lindel port

`js/lindel.js` is a faithful JavaScript port of `Predictor.py` from
[shendurelab/Lindel](https://github.com/shendurelab/Lindel), including
`gen_indel`, the microhomology labelling, and the redundant-class-combining
matrix (which is reproduced exactly, quirks included, rather than simplified).
Weights are shipped as float16, which costs at most ~2×10⁻³ on any logit.

Checked against the reference Python on 60 sequences:

```
max frameshift error      8.30e-5   (0.0083 on the 0-100 scale)
max class-probability err 9.16e-5
top-8 ordering mismatches 0
throughput                ~1580 guides/sec
```

### Gene models

Every transcript is checked by rebuilding the CDS from the exon coordinates and
comparing it byte-for-byte with Ensembl's own CDS. A mismatch is shown as a
warning on the page rather than silently producing wrong amino-acid positions.

Verified against four real zebrafish genes used in the paper, including
multi-exon transcripts on both strands:

| Gene | Protein | Exons | Strand | CDS integrity | Domain selected | Sites | Tier A |
|------|---------|-------|--------|---------------|-----------------|-------|--------|
| *noto* | 241 aa | 3 | + | OK | SMART Homeodomain 134–196 | 74 | 6 |
| *rx3* | 292 aa | 3 | + | OK | SMART Homeodomain 106–168 | 142 | 5 |
| *slc45a2* | 554 aa | 7 | + | OK | Pfam MFS 75–187 | 239 | 15 |
| *tbx16* | 470 aa | 9 | − | OK | SMART T-box 30–218 | 224 | 27 |

### Tests

```bash
node test/lindel.test.mjs   # port vs. reference Python predictions
node test/rules.test.mjs    # tiering, first-half rule, T7 rule, pair spacing
node test/coords.test.mjs   # strand and cut-site coordinate math
```

---

## Design notes

**Guides are enumerated on genomic, not spliced, sequence.** Cas9 cuts DNA, so
protospacers legitimately cross exon–intron boundaries. Those targets are
included and flagged. Searching the spliced CDS instead would both miss them and
invent sites that do not exist in the genome.

**One domain block per actual domain.** SMART, Pfam and PROSITE routinely
annotate the same domain with different bounds — *noto*'s homeodomain comes back
as 132–192, 134–196 and 135–191. Keeping all three would give one domain three
midpoints and so three different answers to the first-half rule. Overlapping
annotations are clustered and one representative is kept, preferring SMART to
match the paper's annotation workflow. Tandem repeats of a domain do not overlap,
so they stay separate.

**Disorder and low-complexity predictions are filtered out.** Ensembl returns
`MobiDBLite`, `Seg`, coil and signal-peptide predictions alongside real domains.
Targeting those is not what rule 1 means.

---

## Running locally

Any static file server works; ES modules will not load over `file://`.

```bash
git clone https://github.com/thevarshneylab/CRISPantDesigner.git
cd CRISPantDesigner
python3 -m http.server 8000
```

Then open http://localhost:8000.

### Rebuilding the model files

Only needed if you want to regenerate the weights from the original pickles.

```bash
git clone https://github.com/shendurelab/Lindel.git vendor/Lindel
python3 tools/export_lindel.py        # -> model/lindel_weights.js, lindel_prereq.json
python3 tools/make_reference.py       # -> test/ref_predictions.json
```

---

## Layout

```
index.html              page, styles, layout
js/lindel.js            Lindel model, ported from Predictor.py
js/ensembl.js           Ensembl REST client and transcript coordinate model
js/rules.js             guide enumeration and the Lin et al. selection rules
js/app.js               UI, protein map, export
model/                  Lindel weights (float16, base64) and class metadata
tools/                  regenerate the model files and the test fixture
test/                   test suites
```

---

## Credits

- **Lindel** — Chen W, McKenna A, Schreiber J, *et al.* Massively parallel
  profiling and predictive modeling of the outcomes of CRISPR/Cas9-mediated
  double-strand break repair. *Nucleic Acids Research* 2019;47:7989–8003.
  Model and weights are MIT licensed, © 2019 Wei Chen; see
  [`model/LINDEL_LICENSE`](model/LINDEL_LICENSE).
- **Ensembl** — gene models, exon coordinates and protein domain annotations,
  fetched live from the [Ensembl REST API](https://rest.ensembl.org).

## Citing

If this tool contributes to published work, please cite the paper the rules come
from (Lin *et al.* 2025, *NAR* 53:gkaf180) and, for the repair-outcome
predictions, Chen *et al.* 2019.

## License

MIT — see [LICENSE](LICENSE).
