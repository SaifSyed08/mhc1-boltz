# CORRECTED 2026-12-12 (same day) — four fixes from an independent audit

Each was reproduced before being accepted. **The core observation survives:**
7DYN's P4 φ is mis-predicted by **+24.0°, 95% CI [+18.6, +29.3]**, unimodal
(R=0.98), n=20 samples of one record. Four things below it were wrong.

**1. The control median was arithmetically wrong — and the error understated the
effect.** The six unmodified-position |φ error| values are
`[2.31, 2.61, 2.77, 7.74, 10.33, 30.26]`; the median is **5.26°**, not the 7.74
published. The code used `sorted(v)[len(v)//2]`, which takes the *upper* central
value on an even-length list. So P4 stands out by **~4.6×**, not "about 3×". The
ψ control is likewise 3.02, not 3.3. *Use `statistics.median`.*

**2. "The backbone frame is the biggest term (~1.59 Å of 2.56 Å)" is REFUTED.**
Measured as a paired partition on the same 20 structures: frame-only
counterfactual (crystal side chain on predicted N,CA,C) **1.30 Å median /
1.54 mean**; side-chain-only (predicted residue on crystal N,CA,C) **1.46
median / 1.25 mean**. Paired, frame − side chain = **+0.29 ± 1.15 Å, 95% CI
[−0.25, +0.83]**, with the frame larger in only 10/20 samples. **The two are
indistinguishable; neither dominates.** Worse, 1.59 was never measured — it is
what makes 1.59 + 0.49 + 0.15 + 0.33 sum to 2.56, and **vector displacements do
not add linearly** (quadrature gives 1.70). I inherited that figure from an
earlier audit and repeated it without measuring it. The one reproducible number
from that decomposition is the **1.82 ± 0.23 Å residual** after setting χ1 and χ2
to crystal values. Correct statement: *frame and side-chain torsions each account
for roughly half the 2.57 Å error and are indistinguishable in size.*

**3. "REFUTED: the compensating-kink hypothesis" overstates a null.** ρ = +0.012
is right, but the Fisher 95% CI is **[−0.43, +0.45]** — n=20 cannot distinguish
that from a moderate correlation either way. Say **"not detected"**. The variance
argument is the one that carries: sd(e4+e5) = 26.85 against 27.88 under
independence, and propagating the CI bounds any cancellation at **≲15%** of the
summed sd. That still kills the kink as an explanation for "Cα right, frame
wrong", without claiming refutation from a null.

**4. Two smaller errors.** The ψ exclusion at R=0.72 is the right call for the
wrong stated reason — the 20 values are a **broad continuum with no second
mode** (Mardia sd 46°), so the mean is uninformative, but the "sits between
populated modes" explanation was fabricated. And **"Arg5's −30.3° is *larger*
than P4"** is not supported: −30.0 ± 25.4 [−42.0, −18.1] against +24.0 ± 11.4
[+18.6, +29.3] are indistinguishable in magnitude. Also undisclosed: position 10
φ (error −5.2°) and position 1 ψ (error +18.3°, the largest in the peptide) were
omitted from the controls. Including them changes neither median materially, but
the previous χ1 retraction turned on exactly this omission.

**What the EPR follow-up did to the interpretation:** the +24° error points
**8.9° from parallel** with the direction from 7DYN's P4 to the canonical
phosphoserine conformation, closing 27.5% of a 140° gap — so this is **prior
reversion**, not a random backbone error. See `RESULT_epr_p4_phi_conserved.md`,
itself rewritten. Code for both is now in `scripts/backbone.py`; neither report
was reproducible when first published.

---

# The P4 backbone is perturbed too, and it is not a compensating kink

2026-12-12. **Zero GPU.** Follows the audit of the retracted
`RESULT_p4_two_dihedrals.md`, which decomposed `prune`'s 2.56 Å phosphate error
as **backbone frame ≈ 1.59 Å**, χ1 ≈ 0.49, χ2 ≈ 0.15, residual 0.33 — making the
frame the largest term, and one nothing had characterised. Cα distance is 0.44 Å
in every arm and blind to orientation, so the error must live in the backbone
dihedrals. φ and ψ are **internal** coordinates, so no superposition enters.

## φ/ψ error by peptide position (`prune`, n=20, vs 7DYN)

| pos | res | φ err (R) | ψ err (R) |
|---|---|---:|---:|
| 2 | ARG | −2.3 (1.00) | +4.4 (1.00) |
| 3 | PHE | −7.7 (1.00) | +2.7 (1.00) |
| **4** | **SEP** | **+23.9 (0.98)** | +31.2 (**0.72**) |
| **5** | ARG | **−30.3 (0.91)** | −3.3 (0.97) |
| **6** | **SEP** | −12.5 (0.99) | +5.3 (0.99) |
| 7 | PRO | +10.3 (1.00) | −2.6 (0.99) |
| 8 | ILE | +2.6 (0.97) | −6.0 (0.98) |
| 9 | ARG | +2.8 (0.98) | +0.7 (1.00) |
| | *unimodal median, unmodified* | **7.7** | **3.3** |

**P4's φ is off by +23.9° against an unmodified median of 7.7°** — about 3×, and
unimodal (R = 0.98), so the mean is trustworthy. This is a real backbone error at
the phosphosite that Cα distance cannot see, and it is consistent with the frame
being the dominant contributor to the phosphate's misplacement.

**Three honest limits, stated because the retracted report failed on exactly
these:**

- **The modified residues are not uniquely bad.** Arg5 — unmodified — has
  φ error **−30.3°**, *larger* than P4. Any claim of the form "only the modified
  residues are wrong" is false here, as it was for χ1.
- **P4 and P6 differ again.** P6's backbone is close to right (−12.5° / +5.3°)
  while P4's is not. The two phosphosites keep failing differently and must not
  be pooled.
- **P4's ψ is not quotable.** R = 0.72 means the +31.2° mean sits between
  populated modes. The φ value is the one that survives.

## REFUTED: the compensating-kink hypothesis

P4 φ is +24° and P5 φ is −30° — adjacent, opposite sign. The attractive reading
is a local kink that bends one way at the phosphosite and back at the next
residue, leaving Cα positions nearly right while rotating the P4 frame. That
would have been a clean mechanism for "Cα right, frame wrong."

**It is wrong.** Per-sample, in `prune`: Spearman **+0.01**, Pearson −0.10. The
sum's sd is 26.2° against 27.2° expected if independent — no cancellation. And
in `off` the two are *positively* correlated (Spearman **+0.76**) with P5's error
at **+21.4°**, the opposite sign to `prune`. So the opposing means were an
artefact of averaging two independent, sign-unstable errors.

Recorded so it is not retried: the two backbone errors are independent, and P5's
sign does not survive an arm change.

## What this leaves

The phosphate error in the best arm decomposes into a backbone contribution
(largest, ~1.59 Å, now localised to a reproducible +24° φ error at P4 plus a
noisier neighbour), χ1 (~0.5 Å), and χ2 (~0.15 Å). **No single lever fixes it**,
which is consistent with three distance restraints beating one
(`RESULT_triangulation_works.md`, itself unaudited at time of writing).

## Not claimed

- One record, one peptide, one checkpoint, n=20.
- φ/ψ are reported against a single crystal conformation; crystal backbone
  dihedrals carry their own uncertainty, which is not propagated here.
- No causal claim. That P4's φ is wrong does not show the phosphate *causes* it:
  the unmodified Arg5 is worse, which argues against a purely phospho-specific
  story.
- Not independently audited.
