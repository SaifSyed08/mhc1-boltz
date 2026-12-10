# Boltz-1 discriminates among standard substitutions at P4 — but not phosphorylation, and it cannot build a phosphoserine

Job 3661154. Scaffold **7CIQ**, peptide `RRFSRSPIRR`, position 4 varied across
seven chemistries, 5 diffusion samples per arm, MSA-free, pretrained Boltz-1.

**This report was substantially rewritten after an independent adversarial
audit.** The four headline numbers reproduced exactly, from an independent
parser, Kabsch and Horn-quaternion superposition. Three of the supporting
claims did not survive, and the mechanism the audit found is stronger than the
one this report originally argued. The history is kept in §6 rather than
quietly removed.

## 1. The mechanism, which is the actual result

Boltz-1 has **33 residue token types**. `SEP`, `TPO` and `PTR` are in
**neither** `const.tokens` **nor** `const.ref_atoms`:

```
n tokens: 33        n ref_atoms: 33
  SEP  tokens=False ref_atoms=False      SER  tokens=True  ref_atoms=True
  TPO  tokens=False ref_atoms=False      THR  tokens=True  ref_atoms=True
  PTR  tokens=False ref_atoms=False      TYR  tokens=True  ref_atoms=True
```

At `featurizer.py:741-776` the frame branch requires `res_type in
const.ref_atoms`. A phosphoresidue therefore falls to the `else`:
`idx_frame_a/b/c = 0,0,0` and **`mask_frame = False`**. It gets no residue-type
token and no local frame. Only atom-level features carry the phosphate at all.

**A phosphoserine is not a residue to this model.** That is not an inference
from a response curve; it is the vocabulary.

## 2. Two independent observable consequences

### (a) The model cannot build one

Checked per arm over all 5 samples. Peptide-bond C(i)–N(i+1) lengths outside
the physical 1.20–1.45 Å range:

| arm | out-of-range bonds | spurious `OXT` on an *internal* residue | worst clash to next N |
|---|---|---|---|
| none | **0** | — | — |
| ala4 | **0** | — | — |
| asp4 | **0** | — | — |
| glu4 | **0** | — | — |
| **sep4** | **3** (to 1.54 Å) | 5/5 samples | **1.81 Å** |
| **tpo4** | **3** (1.16 and 1.57 Å) | 5/5 samples | **0.40 Å** |
| **sep4_sep6** | **8 of 45** (1.10–1.72 Å) | 5/5 samples | 2.54 Å |

Every phospho arm places a C-terminal carboxyl oxygen on an **internal**
residue, in every sample, clashing with the following nitrogen — 0.40 Å in the
worst case, which is essentially superimposed atoms. **Zero** non-phospho arm
has a single out-of-range bond.

This matters for the premise: "same peptide backbone everywhere, nothing
differs but the declared chemistry" is **false for exactly the arms the claim
is about**.

### (b) The CA response is indistinguishable from a plain swap

Arm-mean peptide conformations compared as 30-dim vectors in a common frame —
an estimator that needs no pairing assumption. Null scale from within-arm
scatter; p from a 20k-sample permutation test.

| contrast | ‖Δeffect‖ | null scale | ratio | p | cosine |
|---|---|---|---|---|---|
| sep4 vs ala4 | 0.293 Å | 0.195 | 1.5× | **0.20** | 0.834 |
| tpo4 vs ala4 | 0.310 Å | 0.199 | 1.6× | **0.14** | 0.816 |
| sep4 vs tpo4 | 0.161 Å | 0.218 | 0.7× | **0.80** | 0.940 |
| **asp4 vs ala4** | **0.492 Å** | 0.163 | **3.0×** | **0.0039** | 0.550 |
| sep4 vs asp4 | 0.400 Å | 0.185 | 2.2× | **0.025** | 0.648 |
| **glu4 vs ala4** | **2.447 Å** | 0.316 | **7.8×** | **0.0083** | 0.796 |
| sep4_sep6 vs ala4 | 0.839 Å | 0.258 | 3.3× | **0.0056** | 0.713 |

The two phosphates are indistinguishable from the alanine swap and from each
other. **Aspartate and glutamate are not.**

## 3. GLU is the positive control, not a problem

This report originally withheld `glu4` as "not credible as chemistry". **That
was wrong, and withholding it happened to protect the conclusion.**

- All 25 none-vs-glu4 distances (2.595–3.221 Å) exceed **every** within-arm
  value (max 1.554 Å). Complete separation.
- Reproducible in 5/5 samples; confidence 0.9718 against none's 0.9768, so the
  model is not flagging it as a failure.
- It is a coherent alternative binding mode, not a broken structure: anchored
  at P1–P2 (0.15, 0.19 Å) and P10, bulging in the middle (P5 5.11 Å).
- GLU is a **standard** residue — in `ref_atoms` and `tokens`, fully framed.

So `glu4` is the proof that **this design can detect a single substitution at
P4, at 7.8× the null scale.** That is precisely what makes the phosphate null
interpretable rather than vacuous. Without it, "the model reads nothing" is
unfalsifiable; with it, the null is specific.

The "widest internal spread" argument used to withhold it does not work: a
median of 0.578 Å and max of 1.554 Å cannot explain a 2.85 Å effect. And "needs
more samples" was backwards — 5/5 complete separation means more samples sharpen
it, not remove it.

## 4. What this licenses, and what it does not

**Supported.** Boltz-1 does not represent phosphoresidues as residue types. It
gives chemistry-specific structural responses to standard substitutions at P4
(ASP p=0.004, GLU 7.8× null) and **fails to distinguish either phosphate from a
plain alanine swap** (p=0.20, p=0.14). It also produces physically malformed
geometry for exactly those residues. The honest framing is therefore **not**
"the model ignores the phosphate" but **"the model is not given the phosphate as
a residue and cannot even build it correctly."**

**Refuted, and it was this report's own claim.** "The chemistry is not
informative beyond *something changed*" and "a generic ~0.56 Å nudge" are
**false**. A model emitting a generic substitution response cannot produce
2.85 Å for GLU and 0.44 Å for SEP. The failure is specific to residues outside
the token vocabulary.

**Not established.** Whether fine-tuning repairs this. The fine-tuned arm
produced nothing (items 9–11 of `UPSTREAM_PATCHES.md`). It is now queued.
Note the sharper version of that question: if the token vocabulary has no SEP
entry, fine-tuning cannot add one — it can only improve atom-level handling.
That bears directly on how Phospho-Tune's gains should be read, and it is a
question, not a finding.

## 5. Scope and resolution, stated honestly

One scaffold, one peptide, 5 samples per arm, **pretrained Boltz-1 only**.

The design resolves differences of **≥0.18 Å** (MDE at n=5, α=0.05, 80% power,
pooled paired SD 0.091 Å). Bootstrap 95% CIs on the four arm effects:
SEP 0.44 [0.40, 0.56], TPO 0.47 [0.41, 0.61], ASP 0.51 [0.40, 0.62],
ALA 0.53 [0.46, 0.64].

**The "agree to within 0.03 Å" line is gone.** It was a median-of-5 artifact.
Under an exact null, four identical arms produce a median spread of 0.096 Å, and
P(spread ≤ 0.03 Å) = 0.028 — so 0.03 Å was a *lucky draw*, tighter than
identical arms typically give, and quoting it overstated the design's precision
by about 3×. On arm-mean effects the four span **0.094 Å**, not 0.03. The
defensible statement is that they agree within the design's resolution.

The design is **not** vacuously underpowered: if one arm were truly shifted by
0.20 Å, P(all four medians landing within 0.03 Å) ≈ 0. And GLU's 7.8× detection
settles it empirically.

## 6. Three corrections to this report, kept on the record

**The pairing rationale was false.** This report claimed sample *i* of every arm
starts from the same initial noise, so pairing *i* to *i* holds the sampler
fixed. Both halves are wrong. `writer.py:141` makes the filename suffix the
**confidence rank**, not the generation index — verified: `confidence_score` is
monotonically descending by file index in all 7 arms. And the initial noise is
`randn` over a shape that includes the atom count, which differs per arm
(3179–3190), so the RNG stream diverges; same `--seed` across separate `boltz
predict` invocations does not give sample *i* the same draw. Empirically the
pairing buys nothing: diagonal vs off-diagonal means of the 5×5 matrices are
equal to three decimals, and the diagonal's mean rank is exactly chance (3.0/5)
in 4 of 6 arms.

The **numbers survive** — unpaired medians differ by ≤0.046 Å. The estimand is
"rank-matched", not "common-noise". But the narrative "redoing it paired
reversed the conclusion" was wrong about *why*: what changed the conclusion was
replacing one draw with an average over five. Pairing contributed nothing.

**Alanine is not a do-nothing null.** In `none`, SER4 OG hydrogen-bonds Arg62 —
the P4 anchor — at 2.24 Å in 5/5 samples. `ala4` deletes that bond and leaves CB
**2.75 Å** from the same guanidinium, inside C···N van der Waals. Its response
is not even at residue 4 (0.08 Å) but downstream at residues 5–6 (0.86, 1.00 Å),
consistent with losing the H-bond and letting the groove relax. So `sep4 ≈ ala4`
means "two different perturbations of the Arg62 contact give similar CA
displacement", not "the phosphate does nothing". ALA is the **minimal-substitution
comparator**, not a null.

**"ASP gives the same number" was true of the number and false of the
structure.** ASP's response is significantly *different* from ALA's (0.492 Å,
3.0× noise, p=0.0039, cosine 0.550) and from SEP's (p=0.025). The scalar
magnitudes coincide; the responses do not. Quoting the magnitude as agreement
was the error.

## 7. What is still outstanding

- `ala4_ala6` and `asp4_asp6` arity controls exist in
  `chem_intervention_build.py` but have **not run**, so `sep4_sep6` stays
  withheld. That withholding is correct.
- The fine-tuned arm, queued.
- `boltz predict` and the hydra validation path use **different diffusion
  samplers** (`step_scale` 1.638 vs 1.0, plus four more parameters with no CLI
  flag). No number in this report crosses that boundary — everything is
  arm-vs-arm within one job, same binary, same checkpoint — but any future
  comparison against this project's hydra numbers is invalid until the slurm
  passes `--step_scale 1.0`.

---

## 8. REPLICATION AT n=20 REFUTES THE NULL IN §2(b)

Job 3661305, all 9 pretrained arms at **20 samples** (180 structures), scored
with `scripts/chem_effect_vectors.py` — the estimand that survived audit, no
pairing assumption.

| contrast | n=5 | **n=20** |
|---|---|---|
| ala4 vs sep4 | 1.5×, p=0.20 | **1.8×, p=0.0035** |
| ala4 vs tpo4 | 1.6×, p=0.14 | **1.6×, p=0.0146** |
| ala4 vs asp4 | 3.0×, p=0.0039 | 4.0×, p<0.0001 |
| ala4 vs glu4 | 7.8×, p=0.0083 | 5.8×, p<0.0001 |
| sep4 vs tpo4 | 0.7×, p=0.80 | 0.8×, p=0.68 |
| sep4 vs asp4 | 2.2×, p=0.025 | 2.2×, p=0.0003 |

**The model does respond to a phosphate.** The n=5 null was underpowered, and
the design-resolution caveat in §5 was the right instinct applied to the wrong
conclusion: I wrote down that the design resolves ≥0.18 Å and then treated a
non-significant result as a finding anyway.

### What survives

- **The vocabulary fact.** Source-verified, independent of any n: SEP/TPO/PTR
  in neither `const.tokens` nor `const.ref_atoms`, `mask_frame = False`.
- **The malformed geometry.** 3/3/8 out-of-range peptide bonds in the phospho
  arms against **0** in all four non-phospho arms, spurious internal `OXT` in
  every sample. Categorical, not a p-value.
- **A graded response, which is the honest version:** the phosphate response is
  *smaller* than to charge-matched standard residues (1.8× vs ASP 4.0×,
  GLU 5.8×), and the two phosphates are indistinguishable from each other
  (p=0.68) where SEP and ASP are not (p=0.0003).

### The arity controls, now run

`ala4_ala6` effect 2.709, `sep4_sep6` 3.048, distance 1.363 (2.7×, p<0.0001,
cos 0.895). So the double-phosphate response is **not** purely arity — but the
cosine of 0.895 says the two are nearly parallel, i.e. mostly the same
structural response with a modest phospho-specific component. `asp4_asp6` 2.078
sits *below* `ala4_ala6`, which does not fit a simple additive picture and is
unexplained.

**Caveat on comparing the two runs:** the n=20 effect magnitudes are ~3× the
n=5 ones (ala4 1.347 vs 0.533). Both runs used seed 20261208 and the same
checkpoint, so this is almost certainly broader conformational coverage with
more samples moving each arm's *mean*, but it is **not verified**, and until it
is, magnitudes should not be quoted across the two runs. Ratios and p-values
within one run are unaffected.

---

## 9. THE FINE-TUNED ARM: fine-tuning improves what atoms can carry and cannot fix what the vocabulary omits

Job 3661323, COMPLETED rc=0, all 9 arms × 20 samples. **The first `boltz predict`
run on a fine-tuned checkpoint in this project** — it required items 9, 10 and
11 of `UPSTREAM_PATCHES.md`, the last of which was caught by audit while this
job was still queued.

| contrast | pretrained | fine-tuned (`abrupt1`) |
|---|---|---|
| ala4 vs **sep4** | 1.8×, p=0.0035 | **3.7×, p<0.0001** |
| ala4 vs **tpo4** | 1.6×, p=0.0146 | **6.2×, p<0.0001** |
| **sep4 vs tpo4** | 0.8×, p=0.68, cos 0.937 | **1.1×, p=0.298, cos 0.975** |
| ala4 vs asp4 | 4.0×, p<0.0001 | 9.7×, p<0.0001 |
| ala4 vs glu4 | 5.8× (‖d‖ 5.435) | 6.8× (**‖d‖ 2.094**) |

### Two things happen at once, and they are the same two things as topic 2

**Fine-tuning sharpens the chemical response.** Phosphoserine discrimination
against the alanine comparator roughly doubles (1.8× → 3.7×) and
phosphothreonine's nearly quadruples (1.6× → 6.2×). So **phospho-specific
fine-tuning does improve conditioning** — which is evidence *for* the
Phospho-Tune approach, not against it, and worth saying in those words.

**Fine-tuning cannot make a phosphoserine distinguishable from a
phosphothreonine.** `sep4 vs tpo4` stays non-significant (p=0.298) and the two
effect vectors become *more* parallel, cosine 0.937 → **0.975**. Meanwhile
`sep4 vs asp4` is highly significant. SEP and TPO differ by one methyl and a
CCD code; SEP and ASP differ by a whole phosphate.

**That is exactly the prediction from §1.** Both SEP and TPO are absent from
`const.tokens`, so both tokenise identically and differ only in atom-level
features. Fine-tuning improves what atom-level features can carry — hence the
sharper response — and leaves untouched what would require a residue-type
distinction. The vocabulary gap is not trainable. **The mechanism in §1 made a
falsifiable prediction about the fine-tune and the fine-tune confirms it.**

### The basin collapse, reproduced on a new observable

GLU's effect falls from **6.511 to 1.975**, a 3.3× crush, while every other arm
stays within ~30% of its pretrained value. The pretrained model's coherent
alternative binding mode — anchored at P1–P2 and P10, bulging at P5 — is no
longer reachable after fine-tuning.

This independently reproduces `RESULT_basin_collapse.md` and the topic-3
collapse slide, on a completely different measurement: not burial, not RMSD, but
*the size of the largest chemical response the model is capable of*. The
accuracy gain and the lost repertoire are the same behaviour, and this is the
third observable to show it.

### Arity, both checkpoints

`sep4_sep6` vs `ala4_ala6`: pretrained ‖d‖ 1.363 cos 0.895; fine-tuned ‖d‖
1.174 cos 0.897. Near-identical in both — the double-phosphate response is
mostly the double-substitution response with a small phospho-specific
component, and fine-tuning does not change that.

`asp4_asp6` remains anomalous in both (effect *below* `ala4_ala6`, cos 0.353 in
the fine-tune) and is still unexplained. It is the one arm I would not put on a
slide.

### Still not verified

The n=5-vs-n=20 magnitude discrepancy from §8 applies here too: these are all
n=20 numbers and internally consistent, but cross-run magnitude comparisons
remain unsafe until that is understood. Every comparison in this section is
within one run or between two n=20 runs on the same scaffold.

---

## 10. The magnitude discrepancy of §8 is resolved: it was a convention difference, not a run difference

§8 and §9 both flagged that n=5 effect magnitudes looked ~3× smaller than n=20
ones on the same seed and checkpoint, and refused cross-run magnitude
comparisons until it was understood. Settled by running
`scripts/chem_effect_vectors.py` — one script, one frame convention — on **both**
datasets:

| arm | n=5 (`runs/chem_intervention/pre`) | n=20 (`runs/chem_intervention_n20/pre`) |
|---|---|---|
| sep4 | **1.388** | **1.397** |
| tpo4 | 1.494 | 1.645 |
| asp4 | 1.597 | — |
| ala4 | 1.684 | 1.347 |
| sep4_sep6 | 3.579 | 3.048 |
| glu4 | 9.011 | 6.511 |

**The magnitudes agree.** `sep4` differs by 0.009 Å. There was never a
three-fold run difference — the small numbers in §8's audit table (sep4 0.439,
ala4 0.533) come from a *different estimator convention* (a single fixed
reference structure for all arms, rather than the base arm's first sample), and
are internally consistent but **not comparable in absolute terms** to the
numbers in §9 and §10.

The residual drift that remains is in the expected direction and has a
one-line explanation: ‖mean(arm) − mean(base)‖ is **upward-biased at small n**,
because both means carry sampling noise and the norm of a noisy vector exceeds
the norm of its expectation. So n=5 *inflates* effects (ala4 1.684 → 1.347,
glu4 9.011 → 6.511), most visibly on the largest and noisiest arm. That is a
property of the estimator, not of the runs.

**Consequences.** The §8/§9 caveat is **lifted for comparisons made with this
script**. Every number in §9 — including the GLU collapse from 6.511 to 1.975
and all the pretrained-vs-fine-tuned contrasts — is n=20 against n=20, so it was
never at risk. Ratios to the null scale and permutation p-values were unaffected
throughout, since both are computed within a run.

What must *not* be done is quoting the §8 audit-table magnitudes alongside
§9/§10 magnitudes as though they were the same quantity. They are not.

---

## 11. CORRECTION: the SEP/TPO result is *consistent with* the vocabulary mechanism, not predicted by it

Raised by an independent hypothesis agent and verified against upstream source.

§1 is right about the vocabulary: `const.tokens` has 33 entries, `ref_atoms`
has 33 keys, and SEP/TPO/PTR appear in neither. §1's own careful sentence --
"only atom-level features carry the phosphate at all" -- is also right.

What is wrong is the stronger gloss that has been used in talks and summaries:
**"a phospho-residue is not a residue to Boltz, so there is nothing to read."**
The second clause does not follow, and `tokenize/boltz.py` refutes it. That file
branches on `res["is_standard"]` (line 73) and the non-standard branch (lines
115-135) emits **one token per atom**, each with `atom_num=1` and
`res_type=unk_id`:

```python
# We use the unk protein token as res_type
unk_token = const.unk_token["PROTEIN"]
unk_id = const.token_ids[unk_token]
...
    atom_num=1,
    res_type=unk_id,
```

So the phosphorus and its oxygens each get their own token, with full attention
and a CCD reference conformer. This matches AF3's published scheme, where
modified residues are tokenized per atom. The phosphate is represented; what is
missing is the residue-level identity, the local frame, and backbone
connectivity.

### What this costs us

The §9 prediction -- "fine-tuning cannot learn to tell SEP from TPO, since both
collapse to the same unknown token" -- **is not entailed**. Under per-atom
tokenization, SEP and TPO differ by a CG2 methyl and carry distinct reference
conformers, so the discriminating information is present in the input. The
observed `sep4` vs `tpo4` p=0.298 and cosine 0.937 -> 0.975 is therefore
**consistent with** the vocabulary story but equally consistent with "too little
phospho training signal to use information that is there". Those two have
different fixes and must not be conflated.

§9 should be read as a confirmed *expectation*, not a confirmed *prediction*,
and the SEP/TPO non-discrimination is not evidence for the mechanism until the
two explanations are separated. The probe described in `NEXT_experiments.md` is
the cheap way to separate them.

### What survives untouched

- The 33-token vocabulary finding itself, and `mask_frame = False`.
- Every geometry consequence: 3/3/8 out-of-range peptide bonds vs **0** in all
  four non-phospho arms, internal `OXT` in 5/5 samples, worst clash 0.40 Å.
  These follow from the missing residue-level entry, not from a missing
  phosphate, and the mechanism for them is unchanged.
- The n=20 replication (§8) and the GLU positive control (§3).

## 12. FOOTNOTE: the `asp4_asp6` arity anomaly, left unresolved

`asp4_asp6` produces an effect *below* the `ala4_ala6` control, with cosine
0.353 against the single-substitution direction in the fine-tune, and it is
unexplained in both checkpoints. A double substitution giving less displacement
than the null comparator is not something the arity design anticipated.

Recorded and **not pursued**: no GPU time is allocated to it. It is a loose end
in the arity controls, not in any claim the project makes -- the ARITY block is
a secondary check, and no reported result depends on it. If it is ever chased,
the first thing to rule out is that the two ASP side chains interact with each
other rather than independently with the groove, which would make the arity
assumption wrong for charged residues specifically.
