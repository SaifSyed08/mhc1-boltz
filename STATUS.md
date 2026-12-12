# STATUS — read this first, before any work

**Rules.** Hard cap **120 lines** — if an edit would exceed it, delete or split
something. State only; each line points at its report. `reports/INDEX.md`
indexes all 75. Archives: `reports/DEAD.md`, `reports/TRAPS.md`.

## THE GOAL
Median peptide Cα RMSD **≤ 0.66 Å**, **< 5 records above 2.0 Å** (MHC-Fine's
published median on *their* set — to beat, not like-for-like). **Now: 0.728
held-out 69, 0.744 all 99. Not met.** `GOAL.md` Secondary: modified-residue
behaviour, only if it moves the RMSD or is a defect-with-a-fix.

## LIVE — claims that currently stand

- **Phosphosites are NOT special — POSITION 4 is.** 17 phospho vs 129 ordinary
  9-mers: 142.6° vs 150.5° from PPII, p=0.75.
  `RESULT_phosphosites_not_special.md`
- **Stock Boltz-1 is NOT prior-dominated there** (58 ordinary 9-mers): ψ spread
  matches crystal, slope +0.41 [0.21,0.60]; 7DYN's P4 error is at the
  population MEDIAN. Verdict **ambiguous**. `RESULT_p4_is_a_position_problem.md`
- **THE PHOSPHATE IS CONTROLLABLE, CONTENT does it, and it REPLICATES.**
  Position metric, groove-180, 7DYN, n=10/arm, **two seeds**. `free` 2.874→`v2`
  1.659 (s202), 2.849→1.771 (s303) = **~40% removed** (42.3/37.9%, CI [31,54]).
  Quote "about 40%", never "42%". p=1.08e-5 **both seeds**. `v2`−`sham`
  −0.778/−0.689 (Holm 0.0028 / p=5.4e-5), matched pairs and tokens, same job
  and seed — **the strongest claim.** `null`−`free` −0.129/−0.068 (p=0.47/0.61)
  = a failure to reject at 19–29% power, CI [−0.455,+0.204], **not** an
  equivalence. pepCα −0.106, p=0.58: pose intact. `v2`−`wide` n.s. both — the
  right number is NOT shown to beat any small min. Survives Holm over all 20
  pairwise tests (`--all-pairs`). `RESULT_phosphate_is_controllable.md`
- **The channel improves the answer WITHOUT ITS DEMAND BEING MET.** Window
  2.2–3.2 Å; **1 of 20 samples over both seeds reached it**, the other 19 sat
  1–4 Å outside — yet the phosphate moved 1.08–1.22 Å closer, p=1.08e-5 both.
  No `free`/`null` pose came within 2.4× of the 2.0 Å floor either. Additive
  learned conditioning, not a geometric constraint; "how often is it satisfied"
  is the wrong question.
- **A PUBLISHED-CONTACT demand works, by content, and replicates.** `g63_prior`
  (P–Arg62 NH1, textbook 3.8–4.3) 2.446/2.469 vs `free` = −0.428, p=0.021; vs
  its own sham **−0.369 (p=0.027) and −0.381 (p=6.7e-4)**. Oracle still buys
  another −0.787. **But the pair is a singleton** — see DEAD.
- **A pair that IS conserved across families: `pep4 OG — Arg62 CZ`.** Spread
  **0.94 Å** over 4 independent deposits (7DYN 5.001, 7CIR 5.431, 7CIS 5.106,
  EPR 4.48–4.51) vs **3.42 Å** for P–Arg62 NH1. EPR is a different peptide,
  family and scaffold, so the pair CHOICE is held out (value only partly — the
  families sit 0.69 Å apart). `g63_invariant` (4.3–5.5) tests it: 3673657/8.
- **The restraint's own anchors are ~3 Å wrong** and it does not move them.
  Groove-180 fits **0.171 Å**; Arg62 side chain 3.16–3.26 (mean, CB…NH2),
  guanidinium alone **~5.1**, moves 0.027 Å `free`→`v2`. Glu163 ~1.6, Glu63
  0.42–0.50. So the ~40% comes IN SPITE of its anchors. **Which anchor carries
  it is NOT identifiable**; 3673665 runs them singly.
  `RESULT_the_anchors_are_wrong_too.md`
- **The inference path reads `min_distance`.** `wide` vs `null` differ in nothing
  but min (2.0 vs 0.0; max 30.0 both) and differ **0.821 Å, p=1.08e-5**. Max-only
  predicts them identical, so max-only is refuted *at inference*; the training-code
  argument for max-only concerned training and v0.5.0's training code is off disk.
- **UPPER BOUND, NOT A METHOD** — the `v2` demand was the crystal's own
  distance. `g63_prior` is better but still deposit-specific (see DEAD);
  `g63_invariant` is the first demand derived from the family, not the record.
- **P4 cannot be sampled; P6 can.** `prune` n=200: P4 median 2.46, **0/200
  <1.5 Å**; P6 **22/200 <1.0**; **0/200 good at both**.
- **PHOSPHORYLATING P6 MOVES P6 THE RIGHT WAY; EVERY MIMIC MOVES IT WRONG.**
  n=20, **zero GPU** — data was already on disk, unscored. proj on the crystal's
  own P6 displacement (5.608 Å): `sep6` **+1.310 (23.4%), 20/20 samples
  positive, p=5e-5**; `sep4_sep6` +1.206, 20/20. Every non-phosphate at P6 goes
  the WRONG way: `asp6` −0.511 (0/20 +ve), `asn6` −1.417 (0/20), `ala6` −0.289,
  `glu6` −0.289; `none` split-half 0.035. **Phosphomimetics dead at P6 as well
  as P4**; `asp4` flat zero at n=20 (p=0.41), `ala4_ala6`'s n=5 positive was
  noise (+0.319→−0.055). CONFOUND: the 2 signal arms are exactly the 2 with a
  spurious internal OXT on residue 6 (C6–N7 1.46–1.59 Å); 3673680/1 control it.
  `RESULT_chem_direction_n20.md`
- **THE COSINE IS NOT A STATISTIC — withdrawn at every dimension.** Scale-free,
  so n shrinks noise magnitude not direction (|cos|₉₅ 0.567/0.577/0.582 at
  k=5/20/1000 while |proj|₉₅ falls 0.402→0.197→0.028). **Per-position its null
  is 0.95 BY CONSTRUCTION** (3-vector ⇒ |cos| uniform on [0,1]), so +0.91 is
  below chance. Isotropic 30-dim 0.355 too lenient by half (matched 0.52–0.58).
  **Pre-register the projection vs a matched-residual null.**
- **Confidence cannot rank poses.** 0.28–4.64 Å inside pLDDT 0.007; ρ=−0.32.
  With `prune` n=200 giving 0/200 good at P4, best-of-N is dead twice over.
- **Parent typing fixes peptide-bond geometry** (22/60→1/60; wrong parent
  24/60) but **collapses the SEP's 10 tokens to 1** under `treatment`/`sham`,
  so identity and side-chain representation cannot be varied independently.
  **`prune` does NOT collapse them** (10 tokens kept) — verified on the cluster,
  which is why it is the usable arm. `RESULT_typing_collapses_tokens.md`

## DEAD
**`reports/DEAD.md`** — failed approaches, 7 retracted claims (4 on 12-12).
Check before re-running anything promising. Single-sequence Protenix cannot
fold MHC-I; Protenix restraints inert on the default ckpt; the basin sweep is
swamped by init noise; phosphomimetics dead at both sites.

## RUNNING
- **3673680/3673681** chem OXT control, 13 arms n=20, potentials ON, one seed,
  differing ONLY in `BOLTZ_PARENT_TYPING` (prune vs off) so a change is
  attributable. Pre-registered: `sep6` proj₆ stays >0 and above its null.
- **3673657/3673658** `g63_invariant`(+sham), the cross-family conserved pair,
  seeds 202/303 — **the first genuinely prospective demand**.
- **3673665** single-pair decomposition (`g63_pair_arg62`/`_glu63`/`_glu163`),
  seed 202 — decides which anchor carries the effect. Watcher armed on all.
- Steering-on eval **impossible** on the hydra path
  (`RESULT_eval_cannot_steer.md`). **Nothing sent to Ernest or Dima.**

## NEXT, in order — presentation **Mon 15 Dec**, freeze Sun 20:00

1. **Read out 3673657/8 (invariant), 3673665 (pairs), 3673680/1 (OXT).** The
   invariant arm decides whether there is a *method*; the pair arms decide what
   to anchor to; the OXT arms decide whether the P6 signal is real. All
   audited, submitted, watched. Nothing else blocks them.
2. **THE TALK, 2–3 slides.** Candidates, strongest first: (a) `v2`−`sham`
   — content at matched tokenization, replicated, Holm-20 clean; (b) the P6
   chemistry result if the OXT control clears it; (c) the channel works
   *without its demand being met*. Do NOT lead with the ~40%: it is an upper
   bound on one record with a crystal-derived demand.
3. **Predictions for the 7 EPR records** — per-record φ error, not just 7DYN.
   Map geometrically via `true` (verify bijective at ~0 Å) or run `boltz
   predict` with its own inputs. **The only route to a multi-record MODEL claim.**
4. **Why typing costs placement with the ester intact** (`prune` 2.56 vs
   `treatment` 3.45). Rescore the EPR ladder batch-free. Reconcile LS6 with
   origin (**50 behind**).

## TRAPS
**`reports/TRAPS.md`** — 20+ entries, each a run already paid for. Read before
configuring a run or quoting a number. The four that bite most: grep the
reports first (`USE_MSA=false` is fatal); "COMPLETED" ≠ did the work; compare
within one seed, read it from the output PATH; one table, one script.
