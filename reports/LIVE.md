# LIVE — every claim that currently stands

Split out of `STATUS.md` on 2026-12-12 when the claim list outgrew the
120-line cap. Same pattern as `DEAD.md` and `TRAPS.md`. **STATUS.md keeps the
subset that bears on the talk and the landmines; this file is the full set.**
Nothing was weakened or removed in the split.

Superseded background, in their reports only: `RESULT_phosphosites_not_special.md`,
`RESULT_p4_is_a_position_problem.md`.
- **THE PHOSPHATE IS CONTROLLABLE, CONTENT does it, and it REPLICATES.**
  groove-180, 7DYN, n=10/arm, two seeds: `free` 2.874→`v2` 1.659 (s202),
  2.849→1.771 (s303) = **~40% removed** (42.3/37.9%, CI [31,54]) — say "about
  40%", never "42%". p=1.08e-5 both. `v2`−`sham` −0.778/−0.689 (Holm 0.0028 /
  p=5.4e-5) at matched pairs AND tokens, same job and seed — **the strongest
  claim**. `null`−`free` −0.129/−0.068 (p=0.47/0.61) is a failure to reject at
  19–29% power, CI [−0.455,+0.204], **not** equivalence; pepCα p=0.58, pose
  intact; `v2`−`wide` n.s. both. Survives Holm over all 20 tests.
- **The channel improves the answer WITHOUT ITS DEMAND BEING MET.** v2 window
  2.2–3.2 Å: **1 of 20 samples over both seeds reached it**, yet the phosphate
  moved 1.08–1.22 Å closer (p=1.08e-5 both); no `free`/`null` pose came within
  2.4× of the 2.0 Å floor. Learned conditioning, not geometry.
- **A published-contact demand also works** (`g63_prior`): −0.428 p=0.021; vs sham −0.369/−0.381, replicated. **But its pair is a singleton** (see DEAD).
- **A CROSS-FAMILY CONSERVED PAIR IS THE BEST SINGLE RESTRAINT YET, and it
  replicates.** `pep4 OG — Arg62 CZ` spread 0.94 Å over 4 deposits vs 3.42 Å
  for P–Arg62 NH1. `g63_invariant` (window = family range, no 7DYN-specific
  measurement): **−0.536 (p=0.0056, s202), −0.545 (p=3.2e-5, s303)** vs free;
  vs its own sham **−0.424/−0.503** — content. Beats `g63_prior`. **~19% of the
  error from crystallography alone.** `RESULT_the_error_is_one_rotamer.md`
- **MY VACUITY CEILING WAS WRONG — retracted by my own pre-registered test**
  (978434c, before readout): I predicted `g63_invariant` would buy ~nothing
  since the model already satisfied it to 0.296 Å; it bought the most of any
  single pair **while moving the restrained distance AWAY from demand and
  crystal** (4.705→3.836, demand 4.3–5.6, crystal 5.001). "Model already
  satisfies it" does NOT filter useful demands — all 13 pairs are candidates.
- **THE ERROR IS ONE ROTAMER.** P4 per-atom error walks outward: N 0.37, CA
  0.50, CB 1.33, OG 2.42, P 2.87. chi2 is already right (+20°), conserved anti
  in all 6 deposits; **chi1 is wrong ~70°** and OG/P inherit it. chi1 is a 1-4
  torsion so its magnitude IS the N···OG distance: deposits **2.62–3.05**,
  model **3.274±0.089, all ten samples outside**. `g63_chi1` demands 2.6–3.05:
  prospective, non-vacuous, root-cause, INTRA-PEPTIDE. **3673712/3**
- **Boltz-1 over-opens chi1 too, and fine-tuning makes it worse**: 3 of 3
  usable records, pre +0.356 Å, ft +0.547; with Protenix (+0.652) that is 3
  configurations across 2 codebases. Only 3 of 7 usable — the eval dumps no
  atom names and 4 have mismatched counts, so the scorer refuses them.
- **The restraint's own anchors are ~3 Å wrong** and it does not move them.
  Groove-180 fits **0.171 Å**; Arg62 side chain 3.16–3.26 (mean CB…NH2),
  guanidinium alone ~5.1, moves 0.027 Å `free`→`v2`. Glu163 ~1.6, Glu63
  0.42–0.50. `RESULT_the_anchors_are_wrong_too.md`
- **NO SINGLE PAIR CARRIES IT — the set is the unit, SUPER-ADDITIVELY.** Singly
  (3673665, s202): arg62 −0.461 (Holm 0.034 ✓), glu163 −0.227 n.s., glu63
  +0.280 n.s. — sum **−0.408** vs the triple's **−1.215**. Sign holds under
  mean/median/20%-trim, **magnitude does not** (excess 0.81 Å by mean, ~0.17
  robust, under n=10 noise): say "not independent contributions", never "3×".
  `glu63` is **bimodal** — its +0.280 is one sample at 8.85 Å, median −0.373,
  yet it made the best pose in the experiment (1.07 Å) with backbone intact
  (worst pepCα 1.376 < free's 1.723). `RESULT_the_set_is_the_unit.md`
- **The inference path reads `min_distance`**: `wide` vs `null` differ only in
  min yet differ **0.821 Å, p=1.08e-5** (s303 −0.880), refuting max-only *at
  inference*.
- **`v2` is an UPPER BOUND, NOT A METHOD** (crystal's own distances);
  `g63_invariant` is the first demand from the family, not the record.
- **P4 cannot be sampled; P6 can.** `prune` n=200: P4 median 2.46, **0/200
  <1.5 Å**; P6 22/200 <1.0; **0/200 good at both**. chi1 explains why.
- **PHOSPHORYLATING P6 MOVES P6 THE RIGHT WAY; EVERY MIMIC MOVES IT WRONG.**
  n=20, **zero GPU** (data was on disk, unscored). proj on the crystal's P6
  displacement (5.608 Å): `sep6` **+1.310 (23.4%), 20/20 positive, p=5e-5**;
  `sep4_sep6` +1.206, 20/20. Every non-phosphate goes WRONG: `asp6` −0.511
  (0/20 +ve), `asn6` −1.417 (0/20), `ala6`/`glu6` −0.289; `none` split-half
  0.035. **Phosphomimetics dead at P6 as well as P4**; `asp4` flat zero at n=20
  (p=0.41), `ala4_ala6`'s n=5 positive was noise (+0.319→−0.055). CONFOUND: the
  2 signal arms are exactly the 2 with a spurious internal OXT on residue 6;
  3673680/1/3673737 control it. `RESULT_chem_direction_n20.md`
- **THE COSINE IS NOT A STATISTIC — withdrawn at every dimension.** Scale-free,
  so n shrinks noise magnitude not direction (|cos|₉₅ 0.567/0.577/0.582 at
  k=5/20/1000 while |proj|₉₅ falls 0.402→0.197→0.028). **Per-position its null
  is 0.95 BY CONSTRUCTION**, so +0.91 is below chance. Use the projection.
- **Confidence cannot rank poses** (0.28–4.64 Å inside pLDDT 0.007, ρ=−0.32);
  with 0/200 good at P4, best-of-N is dead twice over.
- **Parent typing fixes peptide-bond geometry** (22/60→1/60) but **collapses
  SEP's 10 tokens to 1**; `prune` does not (verified), so prune is the usable
  arm — and upstream's leaving-atom fix (`BOLTZ_DROP_LEAVING_ATOMS=1`, 4th
  patch state) removes the OXT with NO retyping. `RESULT_typing_collapses_tokens.md`

## DEAD
**`reports/DEAD.md`** — failed approaches, 7 retracted claims (4 on 12-12).
Check before re-running anything promising. Single-sequence Protenix cannot
fold MHC-I; Protenix restraints inert on the default ckpt; the basin sweep is
swamped by init noise; phosphomimetics dead at both sites.

