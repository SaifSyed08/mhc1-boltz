# STATUS — read this first, before any work

**Rules.** Hard cap **120 lines** — if an edit would exceed it, delete or split
something. State only; each line points at its report. `reports/INDEX.md`
indexes all 75. Archives: `reports/DEAD.md`, `reports/TRAPS.md`.

## THE GOAL
Median peptide Cα RMSD **≤ 0.66 Å**, **< 5 records above 2.0 Å** (MHC-Fine's
published median on *their* set — to beat, not like-for-like). **Now: 0.728
held-out 69, 0.744 all 99. Not met.** `GOAL.md` Secondary: modified-residue
behaviour, only if it moves the RMSD or is a defect-with-a-fix.

## LIVE — the load-bearing claims (**full set: `reports/LIVE.md`**)
- **THE PHOSPHATE IS CONTROLLABLE, CONTENT does it, and it REPLICATES.**
  groove-180, 7DYN, n=10/arm, two seeds: `free` 2.874→`v2` 1.659 (s202),
  2.849→1.771 (s303) = **~40% removed** (42.3/37.9%, CI [31,54]) — say "about
  40%", never "42%". p=1.08e-5 both. `v2`−`sham` −0.778/−0.689 (Holm 0.0028 /
  p=5.4e-5) at matched pairs AND tokens, same job and seed — **the strongest
  claim**. `null`−`free` −0.129/−0.068 (p=0.47/0.61) is a failure to reject at
  19–29% power, CI [−0.455,+0.204], **not** equivalence. Survives Holm over all
  20 tests. `RESULT_phosphate_is_controllable.md`
- **A CROSS-FAMILY CONSERVED PAIR IS THE BEST SINGLE RESTRAINT, and replicates.**
  `g63_invariant` (`pep4 OG — Arg62 CZ`, window = family range over 6 deposits,
  no 7DYN-specific measurement): **−0.536 (p=0.0056, s202), −0.545 (p=3.2e-5,
  s303)**; vs its own sham −0.424/−0.503 — content. **~19% of the error from
  crystallography alone**, and the first genuinely prospective result.
- **MY VACUITY CEILING WAS WRONG** (pre-registered in 978434c, before readout):
  I predicted `g63_invariant` would buy ~nothing since the model already
  satisfied it to 0.296 Å. It bought the most of any single pair **while moving
  the restrained distance AWAY from demand and crystal** (4.705→3.836; demand
  4.3–5.6, crystal 5.001). "Model already satisfies it" does NOT filter useful
  demands — all 13 are candidates, **but stacking them is worse: next bullet.**
- **MORE PRIOR KNOWLEDGE IS WORSE: ONE PAIR BEATS SIX, both seeds.** `g63_stack6`
  (6 conserved pairs, windows from the 6-deposit range) vs `free`: **+0.021 /
  −0.013 (p=0.90/0.92)** — nothing; vs its own pair- and token-matched sham:
  nothing; **vs the single `g63_invariant`: +0.557 (p=8.3e-4), +0.532 (p=3.2e-5)
  — significantly WORSE.** pepCα degrades too (0.758→0.906, 0.997→1.160). The 5
  added pairs are ones the model already satisfies, so: **a demand the model
  already meets does not just fail to help, it DILUTES one that works to zero.**
  Redundant content still competes. **Pick ONE pair; do not stack.**
  `RESULT_one_pair_beats_six.md`
- **THE chi1 RESTRAINT ROUTE IS IMPOSSIBLE HERE, not unhelpful.** Protenix
  refuses intra-chain contact pairs (`constraint_featurizer.py:80`). Jobs
  3673712/3 said **COMPLETED** and wrote **0** structures while inter-chain arms
  in the same jobs wrote 10 each. chi1 is **UNTESTED, not refuted**. DEAD/TRAPS
- **The channel improves the answer WITHOUT ITS DEMAND BEING MET.** v2 window
  2.2–3.2 Å: **1 of 20 samples over both seeds reached it**, yet the phosphate
  moved 1.08–1.22 Å closer (p=1.08e-5 both). Learned conditioning, not geometry.
- **NO SINGLE PAIR CARRIES IT — the set is the unit, SUPER-ADDITIVELY.** Singly
  (3673665, s202): arg62 −0.461 (Holm 0.034 ✓), glu163 −0.227 n.s., glu63
  +0.280 n.s. — sum **−0.408** vs the triple's **−1.215**. Sign holds under
  mean/median/20%-trim, **magnitude does not** (0.81 Å by mean, ~0.17 robust):
  say "not independent contributions", never "3×". `RESULT_the_set_is_the_unit.md`
- **chi1 CARRIES 21–32% OF THE ERROR, NOT ALL OF IT** ("the error is one
  rotamer" was an overclaim; title corrected). Exact 1-DOF counterfactual:
  perfect chi1 removes 0.619/0.915 Å (21.5%/32.1%) on `free` but **leaves
  1.94–2.26 Å** — the rest is backbone/CB/chi2. **And the restraint does NOT
  work through chi1**: imposing crystal chi1 makes `v2` and `invariant` *worse*,
  and their chi1 sits further from crystal while their P error is lower. Still
  standing: P4 per-atom error walks outward (N 0.37→P 2.87); N···OG deposits
  **2.62–3.05** vs model **3.274±0.089, all outside**; **Boltz-1 over-opens it
  too** (3/3 records, +0.356 pre, +0.547 ft); and **ordinary SER/THR are fine**
  (+0.026/+0.011, direction at chance) so it is phospho-specific — p=0.048 at
  n=5, suggestive only. `RESULT_the_error_is_one_rotamer.md`
- **PHOSPHORYLATING P6 MOVES P6 RIGHT; EVERY MIMIC MOVES IT WRONG.** n=20:
  `sep6` **+1.310 Å (23.4%), 20/20 positive, p=5e-5**; `asp6` −0.511 (0/20),
  `asn6` −1.417 (0/20), `ala6`/`glu6` −0.289. **Phosphomimetics dead at P4 and
  P6.** CONFOUND: the 2 signal arms are the 2 with a spurious OXT on residue 6;
  3673680/1/3673737 control it. `RESULT_chem_direction_n20.md`
- **P4 cannot be sampled; P6 can.** `prune` n=200: P4 median 2.46, **0/200
  <1.5 Å**; P6 22/200 <1.0; **0/200 good at both**. chi1 explains why.
- **`v2` is an UPPER BOUND, NOT A METHOD** (crystal's own distances).
  **Confidence cannot rank poses** (ρ=−0.32), so best-of-N is dead twice over.
- **THE COSINE IS NOT A STATISTIC — withdrawn at every dimension.** Scale-free;
  **per-position its null is 0.95 BY CONSTRUCTION**, so +0.91 is below chance.
  Use the projection against a matched-residual null.

- **THE PHOSPHATE ERROR IS DOWNSTREAM OF SIDE-CHAIN PACKING — but my first
  write-up of this was RETRACTED by audit (8 blockers, all correct).** Survives:
  (a) the model's own backbone can place the **phosphorus** to 0.10–0.31 Å, so
  the backbone is not the cap — *but the phosphate GROUP is not reachable by
  chi1/chi2 alone* (oxygens up to 1.6 Å off, chi1 up to ~150° from crystal);
  (b) **Arg62's guanidinium is 4.796 Å misplaced and 0.289 Å reachable** from
  the model's own backbone, so the receptor error is a PACKING error — licensed
  by a mutation test, not a tautology; (c) prospective joint repacking of Arg62
  + peptide R1/R2/R5 removes only **12–14%**, which indicts my energy (a 2.6 Å
  salt bridge scores exactly 0.00 in it). **NOT shown:** that fixing the
  receptor recovers the phosphate. The graft probe is partly circular — crystal
  Arg62 was refined against the crystal phosphate.
  `RESULT_rotamer_selection_not_conditioning.md`

## RUNNING — watcher armed on all
- **3673737** only: chem OXT, typing=off + drop-leaving — the one condition
  separating "remove the wrong atom" from "retype the residue".
- Done, UNSCORED: **3673680/1** (chem OXT, prune / off). Read out next.
- Steering-on eval is **impossible** on the hydra path
  (`RESULT_eval_cannot_steer.md`). **Nothing sent to Ernest or Dima.**

## NEXT, in order — presentation **Mon 15 Dec**, freeze Sun 20:00
1. **Score 3673680/1 (chem OXT, prune vs off)** — whether the P6 chemistry
   signal survives the control; 3673737 adds drop-leaving when it lands.
2. **THE TALK, 2–3 slides.** Strongest first: (a) `v2`−`sham`, content at
   matched tokenization, replicated, Holm-20 clean; (b) `g63_invariant` — a
   demand from cross-family crystallography, −0.54 Å at both seeds, the first
   genuinely prospective result; (c) the channel works without its demand being
   met, and even while moving away from it. Do NOT lead with the ~40%.
3. **Extend the chi1 multi-record claim past 3 of 7.** The 4 refused records
   need the processed-structure set the eval actually used; index mapping into
   `data/processed/structures/` is invalid for them (counts differ).
4. **Why typing costs placement with the ester intact** (`prune` 2.56 vs
   `treatment` 3.45). Reconcile LS6 with origin (**50 behind**).

## TRAPS
**`reports/TRAPS.md`** — 20+ entries, each a run already paid for. Read before
configuring a run or quoting a number. The four that bite most: grep the
reports first (`USE_MSA=false` is fatal); "COMPLETED" ≠ did the work; compare
within one seed, read it from the output PATH; one table, one script.