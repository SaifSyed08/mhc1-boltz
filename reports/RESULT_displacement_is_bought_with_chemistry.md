# Every arm that beats the unguided baseline on displacement does it by breaking the molecule
Re-judging the projection arms on the primary endpoint produced an apparent winner. Pairing
each score with the chemistry of the same dumps destroys it.

## 7ciq/7dyn, displacement RMSE against chemical validity
| arm | disp_err (A) | chemically intact | worst violation shown |
|---|---|---|---|
| **bp_r0 -- unguided** | 2.236 | **98/100** | SEP6 OG-P 1.750 |
| bp_p0pl -- w=0 + plane | 2.191 | 61/100 | C7-N8 1.183 |
| bp_p2plr -- w=2 + plane + rigid removal | 2.149 | 74/100 | C7-N8 1.193 |
| bp_p2rc -- w=2 + rigid + carry, no projection | 2.105 | **3/100** | C3-N4 **0.701** |
| bp_p2all -- w=2 + rigid + carry + C-N | 2.086 | 34/100 | SEP4 OG-P 2.654 **DETACHED** |
| bp_p2plc -- w=2 + plane + carry | **2.074** | 21/100 | SEP4 OG-P 2.662 **DETACHED** |

(zero-motion baseline 2.314 A.)

**The displacement ranking is the near-exact INVERSE of the chemistry ranking.** The best
displacement score in the whole set, 2.074 A, comes from an arm that is chemically valid in 21
of 100 samples and whose phosphate is DETACHED -- OG-P at 2.66 and 5.x A where the bond is
~1.6. The second best, 2.105, is intact in **3 of 100** and contains a C-N bond of 0.701 A,
roughly half a bond length. The only arm with usable chemistry is the unguided one, at 98/100,
and it has the WORST displacement score of the six.

## Why this happens, and why it was predictable
Breaking bonds buys the peptide freedom to move. The displacement endpoint asks how close the
predicted change is to the experimental one; a structure whose bonds no longer constrain it can
travel further toward that answer. The projections that genuinely preserve geometry -- the
plane arms -- score WORSE on displacement precisely because they hold the peptide together.
The trade is not incidental. It is the mechanism.

## The rule this establishes
**A displacement score is meaningless without the chemistry of the same dumps beside it, and
two arms may only be compared at matched validity.** Had this table been reported on
displacement alone, the recommendation would have been `bp_p2plc` -- the arm with a detached
phosphate -- as the project's best result. The endpoint reordering that made displacement
primary was right, and it is not sufficient on its own: a single primary endpoint can be gamed
by a model that stops producing molecules.

## Consequence for the capacity test now running
The fixed-sigma ladder measures displacement error, per-state RMSD and the differential ratio.
**It does not measure chemistry.** An arm could improve every ladder rung by learning to break
bonds, and nothing in the ladder would say so. The sampled evaluation of any surviving
checkpoint must therefore carry a chemistry column, and an arm that improves the ladder while
losing validity is not a candidate. This has been wired into `ls6_captest_eval.slurm`.
