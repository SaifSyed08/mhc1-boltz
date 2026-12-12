# Restraint content matters, by 0.26 Å — the controlled version

2026-12-12. Jobs 3672188 (n=10, seed 202) and 3672196 (n=30, seeds 303/404/505),
`protenix_base_constraint_v0.5.0`, 7DYN. **Replaces the retracted
`RESULT_triangulation_works.md`**, which claimed 0.58 Å from an experiment whose
restraint set did not match the crystal and whose arms differed in token count.

## What was fixed

The retracted run demanded `ARG62:NH2 — SEP4:O2P` at 2.20–3.20 Å; that pair's
crystal distance is **5.045 Å**. The real 2.7 Å contact is **NH1–O3P** (2.698),
which already falls inside that window, so only the atom names needed changing.
The other two demands — `GLU63:OE2–O2P` (4.471) and `GLU163:OE1–O1P` (4.486) —
were verified correct. **All three were checked, not only the one the audit
named.**

The retracted run also compared against a *free* arm with **404 tokens** against
the restrained arms' 430: an atom-level contact re-tokenizes the named residue,
so restraint count was confounded with input representation. This run drops the
free arm entirely and replaces it with:

- **`v2`** — the three demands at their true crystal values
- **`v2_sham`** — the same three pairs, every window shifted **+4.0 Å**
- **`v2_wide`** — the same three pairs, windows **2.0–30.0 Å**

All three carry **the same three restraints on the same atom pairs**, so
presence, count and tokenization are held constant. **`v2_wide` is the control
the original lacked:** it is a restraint that says nothing.

## Result

| arm | n | P4 phosphorus error | pepCα |
|---|---:|---:|---:|
| `v2` (true values) | 30 | **1.864 ± 0.427** | 0.557 |
| `v2_wide` (presence only) | 30 | **2.124 ± 0.299** | 0.567 |
| `v2_sham` (+4 Å) | 10 | 2.437 ± 0.257 | 0.675 |

**Content effect (`wide` − `v2`) = +0.261 Å, 95% CI [+0.087, +0.455],
permutation p = 0.0055, n=30 per arm.**

It replicates in **every seed separately** — 303: 1.751 vs 1.912; 404: 2.011 vs
2.484; 505: 1.829 vs 1.977. `v2` is better in 3/3.

At n=10 this same contrast was +0.265 Å at **p = 0.134** — the effect size was
right and the test was underpowered. Recorded because the honest move at that
point was to add power rather than to report a null as a finding.

**Wrong content is worse than no content:** `sham` 2.437 against `wide` 2.124.
So the channel is not merely detecting that a restraint exists; it follows the
numbers, for better and for worse.

## The uncomfortable part, which belongs in the result

**The correct restraints are almost never satisfied.** Realized distances in
`v2` (n=10): `ARG62 NH1–O3P` 5.08 ± 1.38 against a demanded 2.2–3.2 (**0/10
inside**); `GLU63 OE2–O2P` 6.71 ± 0.56 against 3.97–4.97 (**0/10**);
`GLU163 OE1–O1P` 4.23 ± 0.65 against 3.99–4.99 (**4/10**).

And **realized-distance accuracy does not predict position accuracy.** Rms
deviation of the three realized distances from their crystal values: `v2` 1.89 Å,
`sham` 2.68, **`wide` 3.00** — yet `wide` has the *second best* phosphate
position. The arm with the worst distances is not the arm with the worst
position.

So the mechanism is **not** "the restraints are satisfied and the phosphate
follows". It is closer to a directional nudge: a demand that points the right way
helps even unsatisfied, and one that points the wrong way hurts. That is
consistent with the retracted report's own direction analysis, where the vector
to the true phosphorus was almost collinear with the Glu63 demand (cos 0.955) and
nearly orthogonal to the Arg62 one.

## Not claimed

- **The restraints are crystal-derived. This is NOT blind prediction.** It is a
  probe showing the constraint channel reads content, not a method for improving
  a structure you do not already know.
- **0.26 Å on a ~2.1 Å error is ~12%.** The phosphate remains badly placed in
  every arm; no arm reaches 1.5 Å.
- One record, one peptide, one checkpoint. The absolute values are seed-sensitive
  (`v2` is 1.659 at seed 202 and 1.864 across 303/404/505 — a shift comparable
  to the effect itself), which is why the effect is only ever quoted as a
  within-seed contrast between arms.
- `v2_sham` was run at n=10 only, so the "wrong content is worse" comparison is
  the weakest of the three.
- Protenix's **default** checkpoint ignores these restraints entirely
  (`RESULT_protenix_constraint_dead.md`); everything here is specific to
  `protenix_base_constraint_v0.5.0`.
- **Not independently audited.**
