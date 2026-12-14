# RETRACTION: the "independent" geometry evidence was circular, and the specificity criterion cannot fire
Raised by an adversarial audit of the scoring and checking code, 2026-12-14. Both claims verified
numerically by me before retracting; neither rests on the auditor's word.

## 1. Three of the four backbone-geometry flags are set by the projection itself
`scripts/check_backbone_geometry.py` was presented in five slurm scripts and three reports as an
INDEPENDENT check -- geometry the pairwise bands do not touch. That is true of the pairwise bands
and FALSE of the mode they ship inside: `resid` runs classes `("resid", "plane", "cn")`, so every
residue arm also runs the rigid peptide-plane projection. I evaluated the template:

| quantity | what the plane template sets | what the check measures | verdict |
|---|---|---|---|
| omega (CA-C-N-CA) | **180.00 deg** | flags \|omega\| < 150 | **pinned** |
| CA(i)-CA(i+1) | **3.804 A** | band 3.6-4.0 | **pinned, dead centre** |
| CA-C-N | **116.20 deg** | band 112-126 | **pinned** |
| C-N-CA | **121.70 deg** | band 115-130 | **pinned** |
| N-CA-C | 1-3 pair, held by the residue bands | band | **pinned** |
| clash | nothing constrains it | min non-bonded distance | **INDEPENDENT** |

`project_planes` snaps any unit whose template fit RMSD exceeds 0.08 A exactly onto that template,
at every step with sigma <= 30, i.e. to the end of the trajectory.

**Retracted:**
* RESULT_peptide_plane_projection.md -- "omega < 150 deg in 0% of samples and CA-CA out of range in
  0%" was the HEADLINE evidence that the plane removed backbone damage. It is circular. What the
  numbers show is that the projection did what it was written to do, which was never in doubt.
* RESULT_whole_residue_projection.md and RESULT_replication_seeds.md -- the identical
  "omega 0%, CA-CA 0-1%" rows, at every seed. Same defect.
* The comparison against UNPROJECTED arms (unguided 2%/34%, w=2 unprojected 56%/88%) is still
  valid, because those arms are not pinned. What is invalid is reading a projected arm's 0% as
  evidence about guidance.

**What survives:** the clash rate (75% / 73% / 75% at w=2 against 77% / 75% / 69% unguided) and the
side-chain torsion check, which the audit confirms is genuinely independent -- chi1 and chi2 are 1-4
relationships that no class in the projection can set. That check is the one currently FAILING.
So of the geometric evidence, the one independent structural check that can move is the one that
says guidance makes things worse.

## 2. The specificity criterion is passed better by doing nothing
Criterion (3) was "|dpred| responsive/control >= 2.0", recorded as PASS at 2.90. From the project's
own table, the ratio by arm:

| arm | specificity ratio |
|---|---|
| unguided w=0 | **3.26** |
| bp_r0 (w=0 + projection) | 3.15 |
| w=2 unprojected | 2.90 |
| bp_r2 (w=2 + residue) | **2.90** |
| bp_r4 (w=4 + residue) | 2.50 |

**Specificity is maximal with no guidance and falls monotonically with guidance strength.** A
criterion the null passes more comfortably than the treatment is not a control; it cannot fire. It
was written as a floor when the relevant question was whether guidance IMPROVES specificity, and it
does not -- it degrades it at every strength.

This compounds a fact already on record: guidance moves the controls about five times further than
unguided, in the wrong direction (-0.109 and -0.084 A against -0.017 and -0.023). The oracle
analysis now shows that motion is anti-aligned with the truth at cos -0.69 to -0.83
(RESULT_oracle_interpolation_and_rigid_split.md). So claim (2), "responsive pairs move ~2.9x more
than controls", is a property of the baseline model that guidance makes worse.

## 3. Also retracted: w=0 bit-identity, as applied to the headline arms
"At w=0 the pipeline reproduces the unguided baseline bit-identically" was established only for
`ctamp_w0` vs `typing_off`, an arm with NO bond projection. Every headline arm runs
`BOLTZ_BOND_PROJECT=resid` at w=0 too, so bit-identity is impossible there by construction. The
residue arms' actual w=0 agreement is metric-level and imperfect: 0.126 vs 0.131 on 7cir and
**0.167 vs 0.200 on 7dyn, a 16% difference**. The claim is true of unprojected contrast guidance
and false of the configuration every reported result uses.

## 4. Fixed in code
* `check_backbone_geometry.py` reported a row of flawless zeros and exit 0 for a non-existent arm;
  all five slurm scripts consumed it with no `|| rc=1`. I reproduced this exactly, then made it fail
  closed: a record with no readable sample is now an error, zero readable samples refuses to print a
  rate, and the script exits 1. Verified both directions.
* `score_state_contrast.py` said "recovered 1.0 = the crystal displacement exactly". The forward
  direction holds; the converse does not, and that is how it was read. Corrected in the docstring
  and the printed legend, with a pointer to the full-vector error.

## The generalisable rule
**A check cannot validate the component that enforces what it measures, and a pass criterion must be
evaluated against the null before it is adopted.** I wrote both of these defects into the project
myself, and the second one I wrote while believing I was adding rigour: the specificity floor was
chosen without ever computing what the unguided arm scores on it. Every future criterion gets its
null value computed and recorded in the same table, before any arm runs.
