# Anchor-pocket envelope as a truth-free register signal: calibrated, not yet validated

**Status: the measure detects register error — validated against a constructed positive control, unanimously across 9 structures. It does NOT rank near-native poses, and that distinction is the whole result.** It is a gate, not a score.

Code: `scripts/anchor_ledger.py` (the measure), `scripts/register_signal.py` (correlation against truth), `scripts/register_shift_control.py` (the positive control).

**The one-line version:** model confidence cannot order pMHC samples (−0.084) and every global interface score fails by construction (a shifted peptide buries the same surface). A terminus-anchored envelope, calibrated on 9 deposits, separates a crystal from a one-residue register shift at **1.000 vs 0.228**, monotonically to 0.000 by shift +3, in **9 of 9 structures with no overlap**. Needs no ground truth, no MSA, no model internals, and no GPU.

---

## Why this was worth trying

Register error — the peptide seated one position along the groove — is the failure mode nothing in this project can currently detect without the answer, and we have measured that twice over:

- **Model confidence is useless for it.** Within-record Spearman against groove RMSD is **−0.084** for predicted lDDT and **+0.072** for the groove. The model cannot order its own samples.
- **Global interface scores fail by construction.** A shifted peptide is still inside the groove, so it buries the same surface. 8d5q sample2 sits at 2.32 Å, 3.2× its siblings, and has the *highest* buried fraction and the *most* contacts of the three (`RESULT_interface_rerank.md`). This disposes of ipTM, pDockQ, VoroMQA and GNN rescorers in one stroke — they are all global.

Class I MHC clamps the peptide by its **termini**, through a hydrogen-bond network conserved across alleles. Those contacts are position-locked to the peptide's ends, so a one-residue shift moves them ~3.5 Å even though burial and fold are unchanged. That is the exact complement of the BSA failure, which is why it was worth a day.

A literature sweep found no source using anchor-pocket occupancy as a reference-free pMHC quality signal. Nerli & Sgourakis pick registers with mean peptide-core pLDDT (ρ = 0.55/0.42 against true peptide RMSD) — i.e. confidence, moderately. CORE Score (2026) shows ensemble agreement beats confidence (AUC 0.866 vs 0.757) on small molecules and says peptide extension "remains to be evaluated."

## What the calibration found, and it changed the method

Measured on **9 deposited crystals** (the epr validation truth set, chains A1/C1), per canonical pair:

| pair | n | median | min | max | within 3.5 Å |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tyr159 → P1 carbonyl O | 9 | 2.63 | 2.51 | 2.69 | **9/9** |
| Thr143 → C-term carboxylate | 9 | 2.78 | 2.63 | 4.72 | 7/9 |
| Tyr171 → N-term amine | 9 | 2.79 | 2.69 | 3.03 | **9/9** |
| Tyr84 → C-term carboxylate | 9 | 2.92 | 2.50 | 3.40 | **9/9** |
| Tyr7 → N-term amine | 9 | 2.97 | 2.81 | 3.09 | **9/9** |
| Tyr59 → N-term amine | 9 | 4.36 | 4.20 | 4.73 | **0/9** |
| Lys146 → C-term carboxylate | 9 | 4.65 | 2.74 | 6.40 | 2/9 |
| Glu63 → N-term amine | 4 | 4.96 | 4.62 | 5.19 | **0/9** |

Two things fall out, and both were initially wrong in my design:

**1. Counting hydrogen bonds is the wrong instrument.** Three of the eight pairs are not direct bonds in crystals and never reach 3.5 Å. Tyr59 and Glu63 bridge the peptide's N-terminal amine *through an ordered water*, so a water-free predicted structure cannot satisfy them and scoring them as broken penalises every pose equally — no signal, only a lower ceiling.

**2. But those pairs are still informative.** Tyr59's range is **0.53 Å wide across nine independent crystals**. That is not noise, it is a position with a reproducible value. So the measure became an **envelope** — does each distance land where crystals put it — rather than a bond count. A register shift leaves all eight envelopes at once, Tyr59's included. Crystals score 1.000 by construction, which is the calibration passing, not a result.

**Glu63 is polymorphic** (Glu in HLA-A\*02, Asn in B\*27 and others): 5 of 10 deposits carry Asn63. Treating that as a numbering failure discarded half the calibration set. Conserved positions (the five tyrosines) now gate usability; polymorphic ones leave the denominator so alleles stay comparable.

## The positive control: the measure works

The correlation test below was inconclusive, and the suspected reason was a test set with no register errors in it. Rather than assume that, construct the positives — which needs no GPU and does not need the model to make the mistake.

A register error means each peptide residue sits one slot off, so the pockets read the atoms of the *neighbouring* slot. That is simulated by re-anchoring which peptide residue is read as the terminus, using the crystal's own coordinates, leaving the MHC untouched (a shifted peptide does not move the heavy chain). Shift 0 is the crystal.

| | shift 0 | shift +1 | shift +2 | shift +3 |
| --- | ---: | ---: | ---: | ---: |
| mean envelope fraction | **1.000** | **0.228** | 0.060 | 0.000 |
| records | 9 | 9 | 9 | 9 |

**Separation +0.772, monotonic, and unanimous:** every one of the 9 structures falls from 8/8 or 7/7 to 0–2/8. The two distributions do not overlap at all. Per record, shift +1 scores 1/8, 1/8, 1/8, 2/8, 2/7, 2/7, 2/7, 2/7, 2/7 against 8/8 or 7/7 at shift 0.

So the measure responds to the anchor-site signature of a register error, strongly and in the right direction, where confidence (−0.084) and burial (anti-correlated) both fail.

**What this control does and does not prove.** It proves the envelope is sensitive to the geometric consequence of a register shift, using real crystal coordinates rather than a synthetic pose. On its own it does not prove the measure flags errors the model actually made — which is what the next section now supplies.

## It fires on real model errors, at the record level

The coordinate run (job 3666782, 99 records × 20 samples = 1,980 structures) is the first dataset here large enough to contain genuine model failures. 900 samples across 45 records survive the numbering self-check.

| record median peptide RMSD | records | median envelope |
| --- | ---: | ---: |
| 1.0–2.0 Å | 20 | **1.000** |
| > 2.0 Å | 25 | **0.750** |

**Spearman across the 45 record medians: −0.654.** Pooled over all 900 samples: **−0.626** (H-bond count −0.563). Model confidence on this same task is **−0.084**.

So the envelope is roughly **8× more informative than the model's own confidence**, on real failures, with no ground truth. Good records sit at the ceiling and bad records fall off it.

**And the within-record figure is −0.169**, over the 43 records with ≥3 samples. That gap — −0.654 between records, −0.169 within them — is the same conclusion the shift control reached, from an independent measurement: **this is a gate, not a reranker.** It tells you whether to trust a record's prediction. It does not tell you which of twenty samples to pick.

**The honest limit.** A record at >2 Å is a model error, but not necessarily a *register* error — it could be a bulge, a terminal fray or a mispacked anchor. The control establishes that the envelope is specifically sensitive to register shifts; this section establishes it tracks peptide error at the record level. That the 25 poor records are poor *because of register* is the natural hypothesis and is not yet shown.

## The self-check refused 434 samples, and that mattered

434 of 1,980 samples were rejected because the heavy chain is not canonically numbered. These are not numbering offsets: 6zkx carries Lys7, Glu59, Lys171 and Ala159 where the conserved tyrosines should be, i.e. it is a different protein family (non-classical MHC). Scored anyway, those 434 would have returned near-zero envelopes and manufactured a large, entirely artifactual correlation. This is the single design decision in the measure most worth keeping.

## The correlation test, and why it came out flat

`register_signal.py` superposes each sample on the α1/α2 CA (groove, residues 1–180) and measures peptide RMSD — aligning on the groove rather than the peptide, because a peptide-aligned RMSD hides exactly the rigid shift we are hunting.

| run | n samples | envelope ρ | H-bond ρ | within-record envelope ρ |
| --- | ---: | ---: | ---: | ---: |
| `epr_pre_a` | 27 | −0.248 | −0.113 | **−0.693** (5 records) |
| `epr_ft_a` (independent predictions) | 27 | **undefined** | −0.489 | — |
| `conf_fam2` (held-out family) | 9 | −0.137 | **+0.297** | +0.000 (1 record) |

Negative is the useful direction. The −0.693 is 8× confidence's −0.084 and was the reason to keep going. It does not survive:

- On `epr_ft_a` the envelope has **zero variance** — every sample scores the same, so Spearman is undefined and the measure carries no information at that checkpoint.
- On the **held-out family** there is nothing: −0.137 pooled, +0.000 within-record, and the H-bond count runs the *wrong way* at +0.297.
- The H-bond count's sign flips across runs (−0.489, −0.113, +0.297), which is what no signal looks like.
- `epr_pre_b` reproduced `epr_pre_a` to three decimals because the two runs are **byte-identical** (same md5 for `coords.npz` and `sample0.cif`). They are not replicas. So the −0.693 is **one** measurement from 9 records, 5 of them usable — not two.

No committed report cites `epr_pre_b`, so nothing needs retracting.

The −0.693 is therefore a single small-sample result that failed to replicate twice, and **it should not be cited.** The positive control above explains why: peptide RMSD here spans 1.01–3.06 Å while a one-residue shift is ~3.5 Å, so this set contains essentially no register errors. The correlation was measuring noise among near-native poses — and the envelope is saturated at 1.000 for all of them, which is exactly why `epr_ft_a` showed zero variance.

**This is the real finding, and it is a sharper claim than the one I set out to make.** The envelope is a *detector of gross register error*, not a ranker of near-native poses. Those are different instruments for different jobs, and conflating them is what made the first correlation look like a result. It will not help pick between two 1.5 Å poses. It will catch a peptide in the wrong slot, which is the failure mode that currently goes undetected.

## What is left

1. **Find or make model output with real register errors.** The control is constructed; the measure has never been shown to fire on a mistake the model actually made. Longer peptides (10–11-mers, which bulge and misregister more) and the MSA-free regime are where to look.
2. **Hold out the calibration.** The envelope is calibrated on these records' own truth files. That cannot leak which *sample* is better, so the control stands, but a clean version recalibrates on disjoint deposits. 9 structures is a small reference set.
3. **Check the false-positive rate on good poses.** All 27 near-native samples scored at or near the ceiling, which is encouraging for a gate, but 27 is not a rate.
4. **Lys146 is the weak pair** (2.74–6.40 Å in crystals) and carries little information; it is kept with a wide envelope and flagged. The four tyrosine contacts do the work.

## Incidental finding, and it matters for earlier work

The mmCIF reader was silently dropping **770 of 3,180 atoms (24%, all side chains)** in every truth file. mmCIF loop values may continue on the next line, and upstream's writer wraps long atom records: the field-count histogram for one truth file is `{19: 2410, 18: 662, 1: 662, 17: 108, 2: 108}` — every short line paired with a continuation carrying exactly the missing fields. The old `len(f) < len(cols): continue` rule discarded all of them without a word.

I first read this as an upstream writer defect. **It is not** — it is legal mmCIF the reader has to honour. Fixed by assembling records from the token stream against the header width rather than assuming one line is one row; all 3,180 atoms now recover.

Any analysis that used this reader on `.cif` files ran on three quarters of the structure. `RESULT_geometry_n20.md` is unaffected: it reads PDB files through a different path, and its table reproduces cell for cell after the fix.

## Also verified in passing

`7sih`'s peptide residue 6 (ILE) is declared in the sequence loop with **no ATOM records** — genuinely unresolved in the deposit, not a reader artifact. The `chain_gap` handling that stops this counting as a 3.84 Å peptide bond on a crystal is correct.
