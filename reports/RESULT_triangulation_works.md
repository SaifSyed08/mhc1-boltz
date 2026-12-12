# RETRACTED 2026-12-12 — DO NOT PRESENT

**The restraint set is not the crystal geometry.** Every refutation below was
reproduced independently before this banner was written.

## The fatal error

`runs/protenix/inputs/g63_tri.json` demands **ARG62:NH2 — SEP4:O2P at
2.20–3.20 Å**. That pair's crystal distance is **5.045 Å**. The "Arg62 2.70 Å" in
this report is a *different* pair, **NH1–O3P** (crystal: NH1–O3P 2.698,
NH1–O2P 2.992, NH2–O2P 5.045). So the sentence defining the whole experiment —
"the restraints are the crystal's three partners, at their crystal values" — is
**false for one of the three**, by 2.3 Å in the wrong direction.

It went unseen because `scripts/score_restraint.py` scores a **min over an atom
set**, so it reported 2.70 Å for "Arg62" regardless of which nitrogen the
restraint actually named. **A scorer that mins over atoms cannot verify a
restraint that names one atom.**

Consequences, all measured:

- **The crystal violates my own demand set by 1.85 Å.** The demanded point does
  not exist at the truth, so nothing could have "triangulated" it.
- **Satisfiability is not matched between arms — and it flatters the
  treatment.** Over SEP4's full torsional envelope on the crystal backbone
  (46656 conformers), `tri` is feasible **0/46656** and `sham` **94**. On the
  *predicted* backbones it reverses: `tri` 291–449 feasible, `sham` **0**. So in
  the geometry the model actually works in, the real arm is satisfiable and the
  sham is impossible. **This is the identical confound that voided the forcing
  control**, and it is why a matched-presence, matched-count sham was still not
  enough.
- **The arm complied only with the mis-specified restraint**, and made things
  worse doing it: `tri` d(NH2–O2P) = 2.96 ± 0.10, 10/10 inside the window,
  against a truth of 5.045 — while `free` sat at 5.18 ± 0.17, an error of only
  **+0.14 Å**. I took the one distance the model already had right and pulled it
  2.08 Å too short. The two correctly specified restraints were satisfied 0/10
  and 2/10.
- **The headline 1.82 Å is the ceiling of a buggy demand set**, not a measure of
  what correct contact information buys. The best `tri`-feasible conformer lies
  1.53–2.61 Å from the true phosphorus. What a correct triple would do is
  **untested**.

## The ladder is confounded and not significant

**Token counts differ by arm**: `free` **404**, one-restraint arms **412**,
`tri`/`sham` **430** (from `logs/px.3671190.err`, `.3671249`, `.3671280`). An
atom-level contact re-tokenizes the named MHC residue atom-wise. So the whole
2.72 → 2.30 → 1.82 progression, and the "≈12σ against free", compare **three
different input representations**, not three doses of one.

It is also not statistically distinguishable: `pull` vs `free` p = 0.064;
`pull` vs matched `push` p = 0.187. **The three-restraint *sham* (2.399) is
indistinguishable from the one-restraint *real* arm (2.298)**, t = 0.49 — one
real restraint buys nothing three deliberately wrong ones do not. `pull` is
bimodal (3 samples 1.27–1.62, 7 at 2.35–3.24), so "2.30 ± 0.60" is a mean ± sd
across two modes.

**`g63_pull` and `g63_real` are not an independent replication.** Same seed,
same content, same checkpoint — matched samples agree to 0.023–0.174 Å raw, and
samples 4 and 5 are written in swapped order. "Two jobs agree to 0.01 Å"
measured GPU determinism. Pooling them to n=20 would be double counting. All 70
md5s are distinct, so md5 was never going to catch it.

## The pre-registered gate fails today, and this report never said so

`python3 -I scripts/score_restraint.py` prints, on the current tree:
`>>> GATE FAILED ... Treat the real arm as MEANINGLESS -- this is the 4th void`.
The forcing arm is a flat null (2.736 vs free 2.725, permutation p = 0.88).
**Neither this report nor the floor report mentions the forcing arm at all.** The
gate may well be a bad gate — an impossible demand is rightly ignored, which is
already a recorded trap — but a result cannot be presented while the committed
scorer for that experiment calls it void and the write-up is silent.

## Other defects

- **"≈10σ" is wrong by ~18 orders of magnitude in p.** Correct pooled se is
  0.0600 (not 0.056), Welch t = 9.67 on 16.9 df, exact permutation
  **p ≈ 1e-5** — the resolution floor at n=10. 10σ would be p ≈ 1e-23.
  Correct wording: **0.58 Å, 95% CI [0.47, 0.69], p ≈ 1e-5, n=10, one record,
  one seed, one checkpoint.** Arms are also correlated across the same seed
  (r ≈ +0.49), so they are not independent of each other.
- **The stated mechanism is contradicted by the structures.** Rms deviation of
  the three realized distances from their crystal values: `tri` 1.98 Å, `sham`
  1.92 Å — `tri` is marginally *worse*. The real cause is directional, not
  triangulation: from the free mean, the vector to the true phosphorus is almost
  exactly the vector to Glu63 OE2 (**cos 0.955**) and nearly orthogonal to Arg62
  NH2 (cos 0.108). `tri` moves 0.967 Å with 0.920 toward the truth; `sham` moves
  0.924 Å with only 0.464 toward it. **One restraint points the right way.**
- **"The pose improves" is unsupported.** The pepCα figures are **medians** while
  the P4 column is a **mean ± sd** — an undisclosed estimator switch that flips a
  conclusion (by means, `pull` 0.656 is *better* than `free` 0.822, the opposite
  of the floor report's 0.597 → 0.674). `tri` vs `free` by means: p = 0.29;
  index-wise sign test **p = 0.62**.
- **The presence/content split is a metric artefact.** On the pair actually
  restrained, 7/10 `free` samples already lie inside `push`'s demanded window,
  and `push` achieves 0/10 while moving the pair 2.23 Å *against* its own demand.
  Presence moves the named pair ~2.2 Å and content ~2.1 Å — roughly **1:1**, not
  the reported 0.17 vs 1.96. This voids the floor report's
  "responds to content, not presence" as quantified.
- **I wrote "there is no config dump in the run output." That was false.**
  `logs/px.3671280.err` carries the featurizer's `loaded atom contact info:{...}`
  line with chain ids, residue names, atom names and both windows, for every
  arm. The evidence I claimed was missing was already on disk, and it is exactly
  what would have exposed the wrong atom.

## What survives

The **0.58 Å `tri`-vs-`sham` difference is real**: it reproduces exactly under
independent code, presence and count and tokenization are genuinely matched
(430 vs 430), it is not a superposition artefact (per-arm MHC Cα fit rmsd varies
by only 0.006 Å across arms), and it survives **frame-free** measurement — the
distance profile from P4's phosphorus to all 276 MHC Cα gives
`free` 1.759 → `tri` 1.226 → `sham` 1.616, p ≈ 1e-5. The constraint channel on
this checkpoint **is live**, confirmed both by tracing
`runner/inference.py:722-734` into `ConstraintEmbedder` and empirically.

So: **a restrained contact moves the phosphate, and the direction of the demand
matters.** That is a real and much smaller claim than this report makes, and it
is still confounded by satisfiability.

## Minimum to revive

Rerun `g63_tri` with the Arg62 restraint on **the atom pair whose crystal
distance is being quoted**, with a **token-matched free arm** (e.g. a dummy
contact between distant residues), on a **different seed**; drop the ladder or
rebuild it token-matched; and report the effect as 0.58 Å [0.47, 0.69],
p ≈ 1e-5, n=10, one record.

---

# Three-point conditioning beats the 200-sample floor

2026-12-12. Job 3671280 on `protenix_base_constraint_v0.5.0`, n=10 per arm.
Follows `RESULT_p4_floor_and_conditioning.md`, where one restraint moved the
restrained *distance* 2.14 Å but bought only 0.42 Å of real position.

## Result

7DYN P4 phosphate. Restraints are the crystal's three partners — Arg62 2.70 Å,
Glu63 4.47 Å, Glu163 4.49 Å. The sham carries **the same three pairs with every
demand shifted +4 Å**, so restraint count, atoms and presence are all held
constant and only the values differ.

| arm | Arg62 | Glu63 | **P4 position error** | peptide Cα |
|---|---:|---:|---:|---:|
| `g63_free` (none) | 3.12 | 8.06 | 2.72 ± 0.20 | 0.597 |
| `g63_pull` (1 restraint) | 2.84 | 5.92 | 2.30 ± 0.60 | 0.674 |
| **`g63_tri` (3 restraints)** | **2.56** | 7.05 | **1.82 ± 0.11** | **0.572** |
| `g63_tri_sham` (3, all +4 Å) | 2.83 | 7.33 | 2.40 ± 0.14 | 0.643 |
| *crystal* | *2.70* | *4.47* | *0* | — |

**Controlled content effect — `tri` vs matched `sham`: 0.58 Å** (≈10σ; pooled
se 0.056). Against free: **0.90 Å** (≈12σ). Restraint count and atoms are
identical between `tri` and `sham`, so neither presence nor count can explain it.

Three things matter here.

**1. It is cumulative and monotone.** 2.72 → 2.30 (one restraint) → **1.82**
(three). Geometric redundancy is what converts a satisfied distance into a
correct position, exactly as the one-restraint result predicted it would need to.

**2. It beats the Boltz-1 sampling floor.** `prune` at **n=200** gave median
2.46 Å, **0/200 below 1.5 Å**, and a best-of-200 of 1.978 Å. Three restraints
reach **1.82 Å as a mean at n=10**, with the tightest spread of any arm
(sd 0.11). Conditioning gets in ten samples what two hundred samples of
unconditioned decoding never reached.

**3. The pose improves rather than degrades.** peptide Cα 0.572 Å is the best of
all four arms, better than free (0.597). The restraint is not being satisfied by
wrecking the structure — the opposite.

Note the restraints are still **not satisfied**: Glu63 sits at 7.05 Å against a
demanded 3.97–4.97. Compliance is partial, yet the *combination* places the
phosphate better than any single satisfied distance did. The three pull in
different directions and the intersection is closer to the truth than any one.

## What this does and does not establish

**It does establish** that the model's phosphate error is not a capacity limit.
Given contact information it can place the phosphate roughly 0.9 Å better than
it ever does alone, and better than 200 unconditioned samples. The failure is in
the prior, not the architecture — consistent with
`RESULT_p4_two_dihedrals.md`, where the backbone and ester torsion are already
correct and the residual is one χ1 rotation.

**It does not establish a prediction method.** The restraints are *derived from
the crystal we are predicting*. This is not blind prediction and must never be
presented as one. Its honest uses are:
- a demonstration that the information is absorbable, which licenses work on
  better priors for modified residues;
- a practical tool where partial experimental restraints exist — crosslinks,
  mutagenesis, NMR — which is a real use case, not a consolation.

The prospective version needs contacts predicted rather than read off the
answer, and that has not been attempted.

## Not claimed

- One record, one peptide, n=10 per arm, one checkpoint.
- Protenix-vs-Boltz comparisons here are across **different models**; the
  1.82 Å vs 2.46 Å contrast shows conditioning beats unconditioned sampling, not
  that Protenix beats Boltz-1.
- Not independently audited. The auditor assigned to the dihedral work was
  killed by a usage limit mid-run and has not been resumed.
