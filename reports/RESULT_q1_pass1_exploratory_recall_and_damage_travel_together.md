# Q1 Pass 1 (EXPLORATORY): recall gain and transfer damage travel together on the Pairformer — except for the frozen trunk

Date: 2026-12-18. Author: saifsyed08.
Jobs 3692428/3692430/3692431/3692432, keyed noise, 50 samples, 12 records.
All four report `rc=1`; **the work succeeded** — same cosmetic arm-name mismatch in the
chemistry reporter (`!! chemistry check produced no row for ...`) as 3684866-69, 3691074
and 3691075/76. Every arm printed its table.

> **THIS IS EXPLORATORY. ONE SEED. `n_families = 1`.**
> Per `PREREG` Amendment 2 no uncertainty is quoted and **no H1/H2 decision is made
> here**; that waits on Pass 2's four fresh seeds, which are not pooled with this one.
> Per Amendment 3, `4no0/4no2` is a **retired, confounded** pair (LILRB1 in 4NO0 only),
> demoted to sensitivity and excluded from every statement below.

## The table

Displacement RMSE, Å. Predicting **no motion** scores 1.698 on 4nny/4nnx and **0.755**
on 3fqt/3fqu. Diffusion comes from `base` in every splice arm.

| arm | Pairformer from | recall 4nny/4nnx | transfer 3fqt/3fqu |
|---|---|---:|---:|
| **zeroshot (pretrained anchor)** | base | **0.975** | **0.778** |
| only_embed | base | 0.973 | 0.785 |
| only_msa | base | 0.970 | 0.777 |
| only_recycle | base | 0.975 | 0.779 |
| without_pairformer | base | 0.966 | 0.784 |
| only_pairformer | **donor** | **0.503** | **0.858** |
| without_embed | donor | 0.498 | 0.856 |
| without_msa | donor | 0.502 | 0.866 |
| without_recycle | donor | 0.496 | 0.861 |
| **FP (whole donor trunk)** | donor | **0.496** | **0.862** |
| **ft (full fine-tune)** | donor | **0.477** | **0.845** |
| **frozentrunk** | base | **0.891** | **0.763** |

**The arms separate perfectly by where the Pairformer came from.** Base Pairformer:
recall 0.966–0.975, transfer 0.777–0.785. Donor Pairformer: recall 0.477–0.503,
transfer 0.845–0.866. Nothing else predicts either column.

Against the pretrained anchor:

| | recall gain | transfer damage |
|---|---:|---:|
| transplant the Pairformer (`only_pairformer`) | **−0.472** | **+0.080** |
| remove it from the donor (`without_pairformer`) | −0.009 | +0.006 |
| whole donor trunk (`FP`) | −0.479 | +0.084 |

The Pairformer accounts for 98.5% of the trunk's recall gain **and 95.2% of its
transfer damage.** Taking it out removes both. On the Pass-1 evidence the two effects
are not separable at part level — which is the outcome the pre-registration named in
advance and said would send this to the block level, not a null.

## The frozen trunk is the one arm that breaks the pattern

- Recall 0.891 against pretrained 0.975 — a gain of 0.084, **16.9% of the full
  fine-tune's 0.498**.
- Transfer 0.763 against pretrained 0.778 — **−0.015, i.e. no damage at all**, and the
  best transfer number of any arm.

Training the diffusion module with the trunk frozen buys about a sixth of the recall
and costs nothing in transfer. That is a dissociation, and it lies on a **different
axis** from the one Q2 subdivides: trunk versus diffusion, not block versus block
inside the Pairformer. As pre-registered, this is **an alternative route to recovery,
and it neither invalidates the Pairformer localisation nor makes the transfer question
moot.**

## The caveat that limits all of it

**No arm beats predicting no motion on the transfer pair.** The null is 0.755; the best
arm is the frozen trunk at 0.763 and the pretrained model is 0.778. So "transfer damage"
is degradation of a baseline that was already failing on 3fqt/3fqu. A fix that removed
all the damage would land back at a model that cannot predict this pair's 0.755 Å change.

Further limits, all pre-registered: one seed, so 0.015 and 0.084 are not yet
distinguishable from seed noise; `n_families = 1`, so none of this speaks to
generalisation; and **3FQU's phosphoserine is modelled at occupancy 0.50 with
side-chain B 77.3** (`MEMO_resolution_weighting_and_sampling_methods.md`), which
weakens the only clean transfer pair we have.

## Sensitivity only — the retired pair

`4no0/4no2` (crystal 2.540, confounded by LILRB1): every arm 2.365–2.440, frozen trunk
best at 2.365, same ordering as above. Consistent, and carries no weight.

## Held out, unscored

`3fqw/3fqx`, `4no5/4no3`, `5iek/5ieh` were predicted and dumped but **not scored** —
`CAPEVAL_PAIRS` was restricted to the selection pairs precisely so these numbers do not
exist until Q2's block selection is committed.
