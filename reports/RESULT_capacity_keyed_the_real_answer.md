# The capacity test, measured on the instrument it was trained with
Jobs 3680472/3/5/6: all four arms re-evaluated with `BOLTZ_KEYED_NOISE=1`, matching how
`paired_training.py` supplied noise during training. 4nny/4nnx, 50 samples, peptide CA.
Arm directories now carry `_keyed`, so these cannot be confused with the unkeyed set.

## The differential loss DOES work -- and the sign flipped when the instrument was fixed
Paired per-sample comparison (`paired_arm_diff.py`, coupling 0.458, pairing removes 54% of the
independent spread):

| instrument | paired mean(diff - ft) | 95% CI | diff better in | verdict |
|---|---|---|---|---|
| unkeyed | **+0.0095** | [-0.0038, +0.0223] | 24/50 | not resolved |
| **keyed** | **-0.0158** | **[-0.0294, -0.0030]** | **33/50** | **diff better** |

On the correct instrument `diff` beats `ft` on the differential endpoint, resolved at 95%. The
unkeyed measurement had the sign backwards and could not resolve it -- the noise re-draw that
unkeyed sampling injects into the state difference was larger than the effect.

## But the trade is 12 to 1 against it
| arm | rmsA | rmsB | **shared m** | **diff d** |
|---|---|---|---|---|
| zeroshot | 0.732 | 0.711 | 0.540 | 0.480 |
| **ft** | 0.369 | 0.419 | **0.314** +/- .009 | **0.238** +/- .005 |
| **diff** | 0.470 | 0.476 | **0.414** +/- .010 | **0.230** +/- .006 |
| sham | 0.747 | 0.767 | 0.355 | 0.670 |

Against `zeroshot`: `ft` improves both halves about equally (m -0.226, d -0.242). `diff`
improves the differential slightly more (-0.250) and the shared term far less (-0.127).

**`diff` buys 0.008 A of differential and pays 0.100 A of shared error.** The gain is real and
resolved; the cost is ~7 SE and twelve times larger. Add the chemistry (47/100 intact against
`ft`'s 57/100) and the differential loss as implemented is a bad trade on every arm of the
budget except the one it optimises.

This is the same conclusion the unkeyed run reached, but it now rests on a measurement that can
actually see the benefit rather than one that reported it with the wrong sign. The argument is
no longer "diff does nothing" -- it is **"diff does the thing, and the thing is not worth what
it costs."** That is a stronger and more useful finding, and it points at the weighting (the
lambda line in `RESULT_hybrid_and_midpoint_algebra.md`) rather than at the objective's validity.

## Keyed vs unkeyed, as a measurement of the contamination itself
`zeroshot` on this pair: keyed m 0.540 / d 0.480, unkeyed m 0.538 / d 0.502. The shared term is
unchanged (0.002) and the differential moves 0.022 -- small here because 4nny/4nnx has a large
true displacement. On the control pair 7s7e/7s7f the same comparison moved d by 0.131. So the
contamination scales inversely with the true signal, exactly as the mechanism predicts.

## What is still not established
* **Generalisation.** `ft` was shown not to transfer off 4nny/4nnx
  (`RESULT_ft_does_not_generalize.md`); nothing here tests whether `diff`'s 0.008 A does.
  These keyed runs dumped all nine bp9 records, so that is answerable with no further GPU time.
* **The per-state and shared differences have not been through the paired test.** They are
  7-11x the paired SE of the differential comparison, so they are very unlikely to be noise,
  but the paired test is cheap and has not been run on them.
* **`sham` remains confounded** until the gradient-matched arm (3680234) finishes. Its keyed
  numbers repeat the selective-damage pattern -- d 0.670 (worse than zeroshot's 0.480) while
  m 0.355 (better than 0.540) -- but step size is still uncontrolled in this arm.
