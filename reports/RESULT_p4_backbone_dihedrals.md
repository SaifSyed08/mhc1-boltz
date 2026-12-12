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
