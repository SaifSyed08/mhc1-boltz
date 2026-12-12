# PARTIAL WITHDRAWAL 2026-12-12

**Section 1, the n=200 sampling floor, STANDS.** All nine of its numbers were
reproduced independently (P4 median 2.460, min 1.978, p5–p95 2.187–2.872, 0/200
below 1.5 Å, 1/200 below 2.0; P6 median 1.987, min 0.343, 22/200 below 1.0,
1/200 below 0.5; both-good 0/200; pepCα median 0.623, 121/200 under 0.66).

**Section 2, the single-restraint conditioning result, IS WITHDRAWN.** Its
headline "0.42 Å of real position" is p = 0.064 against an unmatched control and
p = 0.187 against the matched one; the arms differ in token count (404 vs 412),
so it is not a controlled comparison; its presence-vs-content ratio is an
artefact of min-over-atoms scoring (true ratio ~1:1, not 0.17 vs 1.96); and its
claimed replication across `g63_pull` and `g63_real` is the same computation
twice under one seed. See the retraction banner on
`RESULT_triangulation_works.md` for the measurements.

Also wrong here: "all three at their crystal values" — one of the three
restraints names ARG62:NH2–O2P, whose crystal distance is 5.045 Å, and demands
2.20–3.20 Å.

---

# P4 cannot be sampled and can be partly conditioned

2026-12-11. Two experiments that answer the same question from opposite sides:
can we get the 7DYN phosphate positions right by any means?

## 1. The P4 floor is real, at n=200

`prune` arm, 7DYN, **200 samples** (job 3671167):

| | median | min | p5–p95 |
|---|---:|---:|---|
| peptide Cα RMSD | **0.623 Å** | 0.382 | — |
| P4 phosphorus | 2.460 | **1.978** | 2.19 – 2.87 |
| P6 phosphorus | 1.987 | **0.343** | 0.79 – 3.22 |

| threshold | hits |
|---|---|
| P4 < 1.5 Å | **0 / 200** |
| P4 < 2.0 Å | **1 / 200** |
| P6 < 1.0 Å | **22 / 200 (11%)** |
| P6 < 0.5 Å | 1 / 200 |
| peptide Cα < 0.66 Å (project goal) | **121 / 200 (60.5%)** |

**The 20-sample spread (2.20–2.91 Å) reproduces exactly at n=200 (2.19–2.87).**
Ten times the sampling buys nothing at P4. The floor is **systematic**, and
best-of-N is formally dead there: at this rate, reaching 1.5 Å would take more
samples than we will ever run.

**P6 is the opposite**: 11% of samples beat 1.0 Å. P6 is a sampling problem; P4
is not.

**And no sample solves both.** `P4 < 2.0 Å AND P6 < 1.0 Å`: **0 / 200**. The two
phosphates are never simultaneously right, which is itself a finding — it hints
the two sites are coupled through the peptide, and it means a single "best"
structure does not exist to be selected.

Note the peptide backbone median, 0.623 Å, beats the project's 0.66 Å target on
this record. The backbone was never the problem; see
`RESULT_p4_two_dihedrals.md`.

## 2. Contact conditioning WORKS — on the right checkpoint, with the right control

First positive conditioning result on this project, after three voids. Run on
`protenix_base_constraint_v0.5.0`, the only checkpoint whose contact embedder is
enabled, newly downloaded for this (jobs 3671190, 3671249).

Restraint: P4 phosphate O2P → Glu63 OE2, one distance. Crystal value **4.47 Å**.

| arm | demanded | Glu63 distance | error |
|---|---|---:|---:|
| `g63_free` | — | 8.06 ± 0.23 | +3.59 |
| `g63_push` | 10.0–11.0 | 7.89 ± 0.25 | — |
| **`g63_pull`** | 3.97–4.97 | **5.92 ± 1.21** | **+1.45** |
| `g63_real` | 3.97–4.97, separate job | **5.93 ± 1.21** | **+1.46** |

**push − pull = 1.96 Å = 2.8× the within-arm sd.** The output responds to
restraint *content*, not merely to a constraint being present — and
`g63_real`/`g63_pull`, two independent jobs with the same content, agree to
**0.01 Å**, so this replicates.

The control design matters and is the reason the earlier attempt was void. On
`protenix_base_default_v1.0.0` the *presence* of a constraint block shifts output
by up to 2.71 Å with its content discarded
(`RESULT_protenix_constraint_dead.md`), so comparing against the free arm proves
nothing. Here presence alone is worth only **0.17 Å** (push vs free) against a
content effect of **1.96 Å**.

### What it buys, honestly: much less than it looks

| arm | pepCα | **P4 phosphate error** | P4 backbone Cα |
|---|---:|---:|---:|
| `g63_free` | 0.597 | 2.72 ± 0.20 | 0.52 Å |
| `g63_pull` | 0.674 | **2.30 ± 0.60** | 0.42 Å |

**A 2.14 Å change in the restrained distance converted to only 0.42 Å of real
positional accuracy** (2.72 → 2.30 Å). The pose is not damaged — backbone
improves slightly, pepCα moves within its own spread — but one distance leaves
the phosphate free to approach Glu63 from anywhere on a sphere, and it chose the
wrong approach vector.

**Satisfying a distance restraint is not the same as getting the position
right.** Any future claim must report the position error, not the restrained
distance.

Only 1/10 pull samples landed inside the demanded window, so compliance is
partial even where it is real.

### The implied next step, now running

The crystal pins the phosphate with **three** partners — Arg62 2.70 Å, Glu63
4.47 Å, Glu163 4.49 Å. Three distances triangulate a point where one does not.
Job **3671280** runs `g63_tri` (all three at their crystal values) against
`g63_tri_sham` (the same three pairs, every demand +4 Å) — identical restraint
count and atoms, so presence and count are held constant and only content
differs. That is the control the voided experiment lacked.

## Not claimed

- One record, one peptide. The conditioning arms are n=10.
- Protenix free P4 (2.72 Å) and Boltz-1 `prune` P4 (2.46 Å median at n=200) are
  **different models**; `g63_pull`'s 2.30 Å beating `prune`'s 2.46 Å is not a
  controlled comparison and should not be quoted as one.
- Whether conditioning helps the *RMSD* goal is untested; this is one atom.
- Not independently audited. The 200-sample scoring was initially reported as
  "no scorable structures" because of a key-name typo of mine (`pep_CA` for
  `pep_ca`) with the exception swallowed — fixed, but it is a reminder that a
  silent `except` turns my own bug into a fake null.
