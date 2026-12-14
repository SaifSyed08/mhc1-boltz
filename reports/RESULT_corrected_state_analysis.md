# What still collapses in corrected Boltz-1 predictions?

**The sampled structures miss one of the three crystal conformations entirely by a nearest-reference test.** A robust estimate improved the relative ordering of the states, but it recovered only 2–15% of the observed displacement along the correct directions in the joint comparison. It also overpredicted motion in the controls. No method here meets the joint goal of state dependence, accuracy and physical validity.

## Evidence and scope

I used only the corrected LS6 validation run 3675869, with 21 archived records, ten keyed draws each, seed 20261208, three recycles and 200 diffusion steps. I kept the original eleven comparisons, added the single-versus-double comparison 7CIR/7DYN and used two same-state MLL repeats to quantify experimental variation. The original results were known. The extra comparisons, map checks, variance analysis and joint label tests are exploratory. The three post-cutoff large changes come from **one peptide family** and share observations. No independent family-level success rate can be estimated. No new predictions, relaxation or model training were performed.

For each pair, fit both crystals and all draws to a common reference using resolved Cα positions in the first 180 heavy-chain residues. For each peptide position subtract the first state from the second. Write the experimental vector as T and the average predicted vector as D. All lengths below are RMS over peptide positions in Å. Change error is ‖D−T‖. Predicting zero motion gives error ‖T‖. Signed recovery is the projection D·T / T·T. It can be negative and does not penalize perpendicular error. The direction cosine is reported separately. A displacement estimate has no intrinsic guarantee of valid geometry.

| Comparison | Observed | Mean motion | Change error | Cosine | Signed recovery | Best sampled pair error | Best convex error |
|---|---:|---:|---:|---:|---:|---:|---:|
| 7CIQ → 7CIR | 1.843 | 0.518 | 1.964 | −0.100 | −2.8% | 1.471 | 1.207 |
| 7CIQ → 7DYN | 2.314 | 0.218 | 2.382 | −0.269 | −2.5% | 1.404 | 1.403 |
| 7CIR → 7DYN | 2.534 | 0.492 | 2.161 | 0.799 | 15.5% | 1.418 | 1.413 |

The last two columns use the experimental answers and include failed geometries. They bound this sample bank. The first two mean changes are worse than zero. The third moves in a broadly correct direction but falls well short.

## Where the information is lost

**A shared preference dominates the samples.** Each row below counts which of the three experimental backbones is nearest to each prediction after the common fit. This is a three-way comparison, so the counts differ from a pairwise test.

| Input | Closest to 7CIQ | Closest to 7CIR | Closest to 7DYN | Best own-state RMSD | Pass bond screen | Pass expanded screen |
|---|---:|---:|---:|---:|---:|---:|
| 7CIQ | 1 | 0 | 9 | 1.347 | 4/10 | 1/10 |
| 7CIR | 5 | 0 | 5 | 2.140 | 1/10 | 1/10 |
| 7DYN | 2 | 0 | 8 | 0.460 | 0/10 | 0/10 |

All five bond-passing draws are nearest 7DYN, even though none comes from 7DYN. The 7DYN crystal is close to some sampled coordinates but its own predictions all fail the bond test. The nearest 7CIR draw remains over 2 Å away. These are different failure modes.

The narrow screen requires all peptide C–N distances in 1.20–1.45 Å and phosphoserine O–P in 1.35–1.75 Å. The expanded screen also checks Cα handedness against the reference, deviations over 30° from cis or trans and interface distances below 2 Å. It is a retrospective screen with incomplete stereochemical coverage. **Zero matched indices pass even the narrow screen on each of the three comparisons.** Valid-only matched recovery is undefined. Choosing different indices permits four passing combinations for 7CIQ/7CIR and none involving 7DYN.

**Most coordinate variation is shared across states.** I decomposed the balanced 3 × 10 array into state means, draw-index means and their remaining interaction after subtracting the grand mean. These orthogonal sums of squares account for 7.4%, 73.5% and 19.1% of variation, respectively. With only 7CIQ and 7DYN the state term is 1.7%. These describe one keyed ensemble. The design couples draws deliberately. The analysis cannot identify a particular layer, prove that randomness causes collapse, or infer behavior under a new seed.

Holding one draw index out across states, a nearest-centroid classifier assigned 13/30 predictions to their generating state, against a balanced chance expectation of 10. The analogous two-state test scored 9/20 on 7CIQ/7DYN but 14–18/20 on the five low-motion controls. A reproducible chemical-state signature alone would reward the wrong behavior here. Within-index sign swaps also detect tiny differences in same-state repeats. The swap and Holm columns in diagnostics.csv assume exchangeability and serve only as sensitivity checks.

**Alignment is unlikely to explain the discrepancy.** Fitting either half of the groove or using a predicted receptor as the reference preserved all three signs. Removing the fit altogether and using changes of every peptide-to-groove Cα distance gave projections of −2.7%, −3.0% and +15.1%. Leaving out one matched index at a time gave Cartesian projections from −4.9 to +2.9%, −4.0 to +3.0% and +13.5 to +17.3%. Small negative values are unstable. The shortfall in magnitude persists.

## What selection and rescaling cannot do

Let V contain the 100 differences between any two sampled states in a fixed pair and frame. Divide flattened coordinates by the square root of peptide length. Every difference between two independently weighted averages of whole poses lies in the convex hull of V. Product weights give one direction of the equivalence, and the two marginals of any joint weights give the other.

For any feasible weighted vector P the distance to T is at most ‖T−P‖ at the optimum. Taking u along T−P gives the lower bound max(0, u·T − max over v in V of u·v). The optimizer supplies a feasible point and this second calculation checks its optimality. The gap was below 0.0001 Å for every reported hull. The bounds apply to this finite set under this alignment. They do not constrain unseen samples, nonlinear changes, residue-specific mixing or a different model.

Even independently pooling the individual states leaves minimum errors of 1.347, 1.927 and about 0.308 Å for 7CIQ, 7CIR and 7DYN. Multiplying the mean displacement by any nonnegative scalar cannot improve upon zero for the first two pairs. The best possible scale for 7CIR/7DYN still leaves 1.523 Å change error. Unrestricted projection onto the ten matched difference directions leaves residuals of 0.889, 0.623 and 0.819 Å. That last calculation uses the answer, allows arbitrary signed coefficients and has no physical interpretation as an ensemble.

## Robust estimates and the five low-motion controls

I compared the mean to separate geometric medians, the geometric median of paired differences, shrinkage based on paired variance, and medoids chosen from actual draws. For the paired estimates I kept the midpoint of the two state means fixed. The geometric median minimizes the sum of whole-vector Euclidean distances. The shrinkage factor is the positive part of one minus estimated mean noise power divided by squared mean motion. Medoids minimize the sum of distances to other draws in their state. I repeated medoid selection after each chemistry screen and counted missing pairs as abstentions.

| Summary | Post-cutoff large change error | Covered | Control error | Control motion | Control endpoint error |
|---|---:|---:|---:|---:|---:|
| Zero change at midpoint | 2.230 | 3/3 | 0.155 | 0 | 0.460 |
| Mean | 2.169 | 3/3 | 0.361 | 0.316 | 0.484 |
| Separate medians | 2.243 | 3/3 | 0.349 | 0.304 | 0.486 |
| Paired median | 2.089 | 3/3 | 0.350 | 0.300 | 0.483 |
| Variance shrinkage | 2.155 | 3/3 | 0.342 | 0.294 | 0.481 |
| Medoids | 2.327 | 3/3 | 0.393 | 0.344 | 0.532 |
| Bond-screened medoids | 2.391 | 1/3 | 0.545 | 0.491 | 0.605 |
| Expanded-screen medoids | 2.459 | 1/3 | 0.549 | 0.510 | 0.603 |

All rows cover all five controls. Cells are arithmetic means over available comparisons. Endpoint error averages the two separate peptide Cα RMSDs. The two screened rows cover only 7CIQ/7CIR among the large changes. The average across the three large changes hides the better performance on the added comparison. For the original two alone the paired median reduces mean error from 2.173 to 2.048 Å, only 0.031 Å below zero motion.

| Control | Observed | Mean error | Paired median motion | Paired median error |
|---|---:|---:|---:|---:|
| 7RZD/7RZJ | 0.084 | 0.355 | 0.338 | 0.335 |
| 5IEK/5IEH | 0.114 | 0.467 | 0.458 | 0.474 |
| 7S7E/7S7F | 0.143 | 0.251 | 0.144 | 0.232 |
| 3FQW/3FQX | 0.145 | 0.238 | 0.225 | 0.229 |
| 7S8F/7S8A | 0.290 | 0.493 | 0.337 | 0.478 |

Every nonzero method loses to zero change on every control, including the cleaner 7RZD/7RZJ and 7S7E/7S7F pairs. The five comparisons are not independent. Two are MLL, 5IEK/5IEH has a receptor substitution, and 7S8F/7S8A changes crystal form. Same-state MLL repeats move 0.742 and 0.870 Å experimentally against about 0.001–0.002 Å in predictions. The [MLL and DOT1L study](https://doi.org/10.1038/s41467-023-39425-1) documents sensitivity to experimental conditions.

## Joint state test

Three independent pairwise median estimates need not sum to zero around a cycle. Here the inconsistency was 0.092 Å. I fitted one set of three Cα summaries whose differences are jointly consistent by least squares, preserving the grand mean. For two states this reduces to the paired median. The test uses only predicted coordinates to estimate the differences and scores all six assignments to the reference labels. The predicted-reference alignment reproduces the conclusion.

- With state means, the true assignment ranks fourth of six. The joint RMS error is 1.709 Å. With the consistent medians it ranks first at 1.677 Å, ahead of the runner-up by only 0.021 Å.
- The correct assignment ranks first for the robust estimate in all ten single-index deletions and for the ordinary mean in one. Those ten checks overlap heavily. Among 100 ways to cyclically offset the last two sample orders, only ten give first place for the robust estimate, including the original pairing. These are sensitivity checks, not independent replications or a calibrated significance test.
- The robust summaries have a spread of 0.213 Å around their center versus 1.298 Å experimentally. Their signed recoveries are 3.2%, 2.3% and 14.8% in table order. Their separate errors are 1.761, 2.173 and 0.783 Å. The third change error rises from 2.161 to 2.176 Å. The four-record MLL identity assignment ranks 16th of 24, with two nearly duplicate predictions per state.

Label ordering is a weak success criterion. These summaries have no all-atom output. They fail the control and motion tests.

## How much should the crystals be trusted?

The [primary crystallography paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8931367/) provides the three-state comparison. I checked the deposited coordinates against their [wwPDB validation data](https://www.rcsb.org/docs/general-help/electron-density-maps-and-coefficient-files) and evaluated the lattice independently. These checks were done after observing the failures.

- Position 7 contributes 64% of squared displacement in 7CIQ/7CIR. Position 6 contributes 59% in 7CIQ/7DYN and 71% in 7CIR/7DYN. Their whole-residue real-space correlations are respectively 0.828/0.777, 0.770/0.688 and 0.939/0.688. [RSRZ and RSCC](https://pmc.ncbi.nlm.nih.gov/articles/PMC9547844/) flag uncertainties, and RSRZ is missing for the modified residues. Removing the largest-moving site separately in each comparison leaves 1.162, 1.566 and 1.427 Å of observed motion. Requiring RSCC ≥0.80 in both states instead retains only 0.4%, 31.4% and 0.7% of squared displacement. That sensitivity filter largely removes the phenomenon under study.
- I reconstructed the [archive 2Fo−Fc maps](https://files.rcsb.org/pub/pdb/validation_reports/ci/7cir/) and sampled each normalized map at the deposited N, Cα, C and O positions and the other state's positions after groove alignment. The difference in average density favoring the deposited backbone was 0.404/0.800, 0.702/1.162 and 1.096/1.321 map standard deviations, in both directions for each pair. The ten corresponding control comparisons ranged from 0.011 to 0.222. This is a descriptive check on competing backbones. Phases depend on the refined model, so it cannot replace an omit-map analysis, assign a probability to either pose or establish a unique solution conformation.
- 7CIQ has a different lattice and peptide contacts with neighboring polymer copies. 7CIR and 7DYN share space group P 21 21 21 with closely matched cells. Neither has peptide-to-symmetry-related polymer contacts within 4 Å. Substituting the other deposited backbone after alignment leaves nearest lattice distances of 6.35 and 6.84 Å. Direct backbone crowding is a weak explanation for this contrast. Indirect lattice effects, solvent and experimental conditions remain possible.
- The older 4NNY/4NNX pair has 53.2% mean signed recovery. The 4NNX lattice gives a 3.15 Å nearest backbone contact for its own peptide versus 1.16 Å for aligned 4NNY. This static overlap warns against attributing the difference solely to chemistry. The older 4NO0/4NO2 comparison gives 4.0% recovery and differs in receptor termini and crystal context. The [HLA-A2 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5589570/) documents both large and small responses. The 4NO5/4NO3 comparison has an offset in β2-microglobulin and is descriptive only. All intermediate contrasts are in the full tables.

## Decision

Retain the corrected graph as the baseline. Reject the tested summaries as a general solution. The strongest supported diagnosis is asymmetric coverage of the three experimental states, with weak or misdirected mean changes and frequent chemistry failures. The input repair, rigid-frame checks, selection bounds and control failures rule out several simple explanations on this run. They do not identify the internal cause. A generalization claim requires independent families, repeat sampling, accurate individual endpoints, valid whole structures and preservation of low-motion controls. The present panel cannot establish all of those.

The [Boltz-1 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11601547/) supplies the September 2021 cutoff. Release dates indicate eligibility for training, not checkpoint membership. A [broad phosphorylation comparison](https://doi.org/10.1038/s41467-025-64116-4) and a [separate AlphaFold 3 assessment](https://pubmed.ncbi.nlm.nih.gov/41432299/) motivate evaluating false motion alongside missed changes. Neither identifies the cause in this Boltz run.
