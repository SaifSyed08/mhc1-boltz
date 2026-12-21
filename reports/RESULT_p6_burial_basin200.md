# P6 burial tracks backbone state in the model's own samples, cleanly and not via chemistry

2026-12-21. Executes `PREREG_p6_burial_basin200.md`. Method: `scripts/pred_sasa.py`'s
`walk()`/`burial()` functions, reused verbatim, not reimplemented. 200 7CIR-conditioned
samples, jobs 3684866-69 (4 seed blocks x 50). Lee-Richards, probe 1.4 Å, shared SER/SEP
atom set {N,CA,C,O,CB,OG}, position 6 (unmodified SER in every sample here).

## Controls, before any correlation

- **Truth reproduction**: the dump's own 7CIR crystal, re-scored through this pipeline,
  gives 0.9436 in all 4 blocks — matches the pre-registered 0.944 reference exactly.
- **Atom-order verification**: Kabsch residual 0.00000 Å, det +1.000, all 4 blocks (the
  `true` arrays carry no rigid augmentation, so this is the identity transform rather than
  a near-miss — the explicit check still ran and passed, not assumed from the clean numbers).
- **AA array identity**: the 9 near-7CIR AA values recomputed here match the clustering
  report's published values exactly (1.415, 1.317, 1.275, 1.427, 0.824, 1.245, 1.275, 0.947,
  1.485) — confirms this analysis is keyed to the same 200 samples in the same order.

## The two correlations

| test | rho | p (Holm, n=2) | pre-registered bar | verdict |
|---|---:|---:|---|---|
| burial vs AA (dist to 7CIR) | **-0.313** | 6.2e-6 | \|rho\|>0.3, p<0.05 | survives, narrowly |
| burial vs Delta (AA-AB) | **-0.748** | 1.0e-36 | \|rho\|>0.3, p<0.05 | survives, strongly |

Both signs match the pre-registered prediction. Delta is the stronger, more relevant
relationship by a wide margin, as expected (AA alone conflates "close to 7CIR" with "close
to everything," Delta isolates the state axis).

## 9 near-7CIR samples vs. the other 191

| | n | mean burial | median | range |
|---|---:|---:|---:|---|
| near-7CIR (AA<1.50) | 9 | **0.718** | 0.725 | [0.474, 0.844] |
| other | 191 | **0.343** | 0.344 | [0.000, 0.768] |

Mann-Whitney p < 0.0001. **This is a separate claim from the retracted clustering result** —
it does not say these 9 form a mode (that was killed by the distance-matched null in the
adversarial attack earlier tonight). It says: whatever backbone state a sample is in, its P6
burial tracks that state, consistently, across the whole ensemble, not just at this one
cut. The near-7CIR samples are not clustered with each other, but they are, individually,
more buried at P6 than a typical sample — which is the same relationship the rho(burial,
Delta)=-0.75 result already shows continuously.

## Ruled out: this is not a chemistry confound

Burial does not differ between the 51 chemically intact and 149 broken samples (0.348 vs
0.364, Mann-Whitney p=0.33). The near-7CIR group is 5/9 intact, 4/9 broken — roughly the
ensemble's own 51/200 ≈ 25% rate — so the burial-Delta coupling is not secretly a
validity artifact; it holds across both intact and broken geometry.

## Reading this against the caveat in the pre-registration

P6 burial differs sharply between the two crystal endpoints (0.944 vs 0.109) by
construction — that part was never in doubt. What was open is **whether the model's own
output distribution preserves that coupling**, since burial (a SASA computation on one
residue's actual 3D placement) and Delta (a 10-residue Cα RMSD comparison) are independent
geometric computations with no shared formula — a model could easily produce samples where
backbone state and side-chain packing are decoupled, especially given how much of this
ensemble is chemically broken. **It does not decouple.** rho=-0.75 across 200 samples,
unconfounded by chemistry, is a real, substantial empirical finding about how the model's
own samples are structured, not a restatement of the crystal contrast. P6 burial is a
usable state proxy in the predicted ensemble, on this evidence — worth testing as a
selector, with the explicit caveat that its being a byproduct-but-real discriminator (not a
newly discovered independent signal) should be stated whenever it's proposed as one, since
it enters the panel already "knowing" the answer in a way the six original features did not.

## Reproduce

```
python3 /tmp/p6_burial_basin.py   # writes burial.npy, requires freesasa (Mac .venv, not LS6)
```

## Follow-up 1: retrieval table

| | best rmsd | random best-of-k (1000 draws) | gain |
|---|---:|---:|---:|
| top-1 | **0.947** | 2.234 | **+1.287 Å** |
| top-5 | **0.947** | 1.788 | **+0.840 Å** |
| top-10 | **0.824** | 1.587 | **+0.764 Å** |

Per fold (own-block ranking, own-block mean as random-best-of-1): **4/4 beat random**
(basin_16: 1.415 vs 2.322; basin_17: 1.275 vs 2.167; basin_18: 2.143 vs 2.186; basin_19:
0.947 vs 2.254).

This is categorically different from the salt-bridge family's C3 result (+0.038 / 0.000 /
−0.195, 1/4 folds). Burial's top-10 pick reaches the ensemble's own overall minimum
(0.824 Å) and every fold individually beats its own random baseline.

**Checked for the exact failure mode that killed the last feature, before reporting this as
a win**: `phos_arg_any`'s top-1 "success" was a literal 1.99 Å steric clash, not a state
signal. P6's own closest non-bonded contact to the heavy chain, for the top-10 burial
picks, is **2.91–3.74 Å** — matching the crystal's own 3.25 Å, nowhere near the clash range
(<2.2 Å, which only 1/200 samples in the whole ensemble reach, and none of them are in the
top-10). High burial here means genuine close packing like the crystal's, not atoms
overlapping. This retrieval result is not a repeat of that failure.

## Follow-up 2: generalization

**7DYN-conditioned samples (same family, same 200, N=200), truth control passed exactly**
(0.1091 vs the 0.109 reference, all 4 blocks):

| | rho | p | vs 7CIR-conditioned result |
|---|---:|---:|---|
| burial vs rmsd-to-own-truth (7DYN) | **+0.308** | 9.0e-6 | sign-consistent (7DYN's truth is LOW burial, so higher predicted burial correctly means further from it) |
| burial vs Delta (rmsd(7CIR)-rmsd(7DYN)) | **-0.255** | 2.7e-4 | **same sign as 7CIR's -0.748, but does not clear the pre-registered \|rho\|>0.3 bar** |

**Plain statement, as instructed: this does not fully generalize.** The sign holds — burial
still points the right direction on the second conditioning arm — but the effect size
collapses by two-thirds (-0.748 → -0.255) and falls below the threshold that counted as "a
real coupling" on 7CIR. Burial is a strong selector for 7CIR-conditioned samples and only a
marginal, barely-significant one for 7DYN-conditioned samples. Call it: directionally
consistent, not a general-purpose selector as it stands.

**3FQT/3FQU: does not apply, by residue identity, not by a weak correlation.** Checked the
peptide sequences directly (`data/processed/structures/3fqt.npz` / `3fqu.npz`, pulled from
LS6): GLLGSPVRA's phospho-site is position 5 (SER in 3FQT, SEP in 3FQU) — **not position
6**. Position 6 is PRO in both structures, which has no OG atom, so `pred_sasa.py`'s
shared-SER/SEP-atom guard refuses outright rather than scoring a smaller atom set. This is
the same register-mismatch failure mode already on record for 7CIS. "P6 burial" as defined
is specific to the RRFSRSPIRR numbering and has no equivalent site in this family at
position 6. An analogous "remote, unmodified-in-both-arms residue" test could be designed
for GLLGSPVRA, but it would be a different, new test, not a rerun of this one — not done
here, since it wasn't what was asked.

## Follow-up 3: trivial-baseline control

Crude depth proxy: signed distance from the least-squares plane fit to the groove Cα
cloud (A's own truth groove, the exact fixed frame `cross_error_matrix`/`cluster_near7cir`
already use — no new frame construction). Sign fixed so 7CIR's own crystal P6 sits positive.
Computed directly on LS6 from the already-co-registered peptide coordinates (no SASA, no
freesasa dependency). Same 200 7CIR-conditioned samples.

| proxy | rho vs Delta | p | vs burial's -0.748 |
|---|---:|---:|---|
| P6 Cα depth | **+0.9505** | 1.9e-102 | **exceeds it**, not just matches |
| mean peptide Cα depth | **+0.8992** | 5.1e-73 | **exceeds it** |
| P6 burial (SASA) | -0.7475 | 5.0e-37 | reference |

**The decision this was pre-registered to make: burial adds nothing mechanistically.** Both
crude linear proxies beat burial's correlation with Delta outright — not within 0.05 of it,
past it, by 0.15-0.20. A one-line signed-distance calculation on coordinates already in
hand outperforms the full Lee-Richards SASA computation at tracking state. Burial's SASA
machinery is not finding anything a direct coordinate read does not already capture; if
anything it is capturing somewhat less, since rho(burial, P6-depth itself) = -0.730 shows
the two are highly related, not independent.

**Caveat on this specific comparison, stated plainly**: Delta and both depth proxies are
built from the same Kabsch-aligned coordinate frame, so this is a fair test of "does burial
see something a cheap linear read-off of that frame does not," not an independently-sourced
baseline the way, say, a different crystal structure would be. Burial's SASA calculation
does use genuinely separate information (explicit atomic radii, 3D occlusion by every heavy
chain atom) that the depth proxy ignores entirely — it simply doesn't translate into a
stronger correlation here.

**Which claim this licenses, stated per the pre-registration's own framing: burial IS still
a usable oracle-free selector** (follow-up 1's retrieval table stands unchanged — +1.287 Å
at top-1, 4/4 folds) **but NOT on the grounds that SASA-based packing is doing real
mechanistic work beyond backbone position.** The honest description of what is being
selected on is closer to "P6's displacement toward or away from the groove," which a trivial
depth read captures better and far more cheaply (no freesasa/gemmi dependency, computable
directly on LS6 from data already in the Kabsch frame, no Mac round-trip required).
