#!/usr/bin/env python3
"""Paired differential supervision: teach Boltz the DIFFERENCE between two states.

THE DEFECT THIS TARGETS, measured on 11 paired crystals (job 3674992). For 12 of
15 same-family state pairs the predicted ensembles are statistically
indistinguishable: the mean pairwise RMSD BETWEEN two chemical states' samples is
no larger than the mean pairwise RMSD WITHIN one state's samples, and the ensemble
means are separated by no more than their own sampling error. For 7CIQ/7DYN,
between (0.926 A) is actually BELOW within (0.939 A) while the crystals differ by
2.314 A over the peptide. The model is not averaging the conformers -- it commits
to one real conformer per peptide family and emits it for every chemical state.

Ordinary fine-tuning cannot be assumed to fix this: its loss is a sum of
independent per-structure terms, so a model that predicts the family's dominant
conformer for both states pays a penalty on one member only, and nothing in the
objective references the DIFFERENCE. This module adds a term that does.

                L = L_abs(A) + L_abs(B) + lambda * L_diff

    L_diff = mean over shared peptide atoms of
             | (xhat_B - xhat_A) - (x_B - x_A) |^2        [in a common frame]

THREE THINGS MUST BE RIGHT OR THE TERM IS NOISE
 1. FRAME. AtomDiffusion.forward applies center_random_augmentation, an
    INDEPENDENT random rotation and translation per batch element, so xhat_A and
    xhat_B arrive in different frames and a naive difference measures the
    augmentation, not the chemistry. Handled by aligning B onto A on the shared
    MHC groove atoms, for the prediction and the truth separately, so both
    differences end up expressed in A's frame and the augmentation cancels
    exactly. This is checked by test_frame_invariance below.
 2. CORRESPONDENCE. The states do not share an atom list: SEP carries
    P O1P O2P O3P that SER has no partner for, and the shared atoms sit at
    different indices. Indices come from build_pair_correspondence.py, never from
    assuming the two records are laid out alike.
 3. COUPLED NOISE AND MATCHED SIGMA. forward() draws an independent sigma per
    batch element and independent Gaussian noise per atom. Two states denoised
    from different noise differ for reasons that have nothing to do with
    phosphorylation, and that difference is larger than the signal. The caller
    must force a shared sigma and copy A's noise onto B's corresponding atoms;
    `couple_pair_noise` below does the copy. WITHOUT THIS THE TERM SUPERVISES
    NOISE.

The alignment rotation is detached, as the existing MSE loss detaches its own:
gradients flow through the coordinates with the frame held fixed, which is both
standard and more stable than differentiating through an SVD.
"""
from __future__ import annotations

import torch


def _kabsch_rt(mobile, target, mask=None):
    """Rotation and translation taking `mobile` onto `target`. Detached.

    Returns (R, t) with the convention  aligned = (mobile - mu_m) @ R.T + mu_t,
    so R is applied to CENTERED coordinates. Determinant correction is applied
    so the result is a proper rotation and never a reflection -- omitting it is
    a classic silent error, and a reflection can fit a structure well while
    inverting its chirality.
    """
    with torch.no_grad():
        m = mobile.detach().float()
        t = target.detach().float()
        if mask is None:
            w = torch.ones(m.shape[:-1], device=m.device, dtype=m.dtype)
        else:
            w = mask.detach().float()
        w = w.unsqueeze(-1)
        wsum = w.sum(dim=-2, keepdim=True).clamp(min=1e-6)
        mu_m = (m * w).sum(dim=-2, keepdim=True) / wsum
        mu_t = (t * w).sum(dim=-2, keepdim=True) / wsum
        mc, tc = (m - mu_m) * w, (t - mu_t)
        cov = mc.transpose(-1, -2) @ tc
        U, _, Vt = torch.linalg.svd(cov)
        d = torch.sign(torch.linalg.det(Vt.transpose(-1, -2) @ U.transpose(-1, -2)))
        eye = torch.eye(3, device=m.device, dtype=m.dtype).expand(
            *cov.shape[:-2], 3, 3).clone()
        eye[..., 2, 2] = d
        R = Vt.transpose(-1, -2) @ eye @ U.transpose(-1, -2)
        return R, mu_m.squeeze(-2), mu_t.squeeze(-2)


def _apply(x, R, mu_m, mu_t):
    """Apply a detached rigid transform, cast into the coordinates' own dtype.

    _kabsch_rt deliberately solves in float32 with autocast disabled, matching
    what weighted_rigid_align already does in the MSE loss, because an SVD under
    bf16 autocast is not reliable. The transform must then come back to the
    dtype the coordinates carry -- float64 in the self tests, bf16 or float32
    under training -- or the matmul raises.
    """
    R = R.to(x.dtype)
    mu_m = mu_m.to(x.dtype)
    mu_t = mu_t.to(x.dtype)
    return (x - mu_m.unsqueeze(-2)) @ R.transpose(-1, -2) + mu_t.unsqueeze(-2)


def differential_loss(
    pred_a, pred_b, true_a, true_b,
    shared_a, shared_b,
    pep_a, pep_b,
    frame_a, frame_b,
    resolved_a=None, resolved_b=None,
    huber_delta=None,
):
    """L_diff for one state pair. All coordinate args are (L, 3) for one structure.

    shared_a/shared_b   corresponding atom indices, any shared atoms (unused here
                        but accepted so callers pass one consistent record)
    pep_a/pep_b         corresponding SHARED PEPTIDE atom indices: where the
                        difference is supervised
    frame_a/frame_b     corresponding MHC groove atom indices: the common frame
    resolved_*          optional per-atom resolved masks; UNRESOLVED ATOMS SIT AT
                        THE ORIGIN in this data and one phantom CA turned a
                        0.000 A self-fit into 3.331 A elsewhere in this project,
                        so they are excluded from both the frame and the loss.
    huber_delta         if set, use a Huber penalty beyond this many angstroms
                        instead of pure squared error, so one badly placed atom
                        cannot dominate the term.
    """
    fa, fb = true_a[frame_a], true_b[frame_b]
    pa_f, pb_f = pred_a[frame_a], pred_b[frame_b]

    fmask = None
    if resolved_a is not None and resolved_b is not None:
        fmask = (resolved_a[frame_a].float() * resolved_b[frame_b].float())
        if fmask.sum() < 30:
            return pred_a.new_zeros(()), pred_a.new_zeros(())

    # B -> A, truth and prediction separately. Each uses ITS OWN structures'
    # groove atoms, so the random augmentation of element B cancels in both
    # differences and the comparison is frame invariant.
    Rt, mt_m, mt_t = _kabsch_rt(fb, fa, fmask)
    Rp, mp_m, mp_t = _kabsch_rt(pb_f, pa_f, fmask)

    d_true = _apply(true_b[pep_b], Rt, mt_m, mt_t) - true_a[pep_a]
    d_pred = _apply(pred_b[pep_b], Rp, mp_m, mp_t) - pred_a[pep_a]

    err = d_pred - d_true
    sq = (err ** 2).sum(dim=-1)

    pmask = None
    if resolved_a is not None and resolved_b is not None:
        pmask = (resolved_a[pep_a].float() * resolved_b[pep_b].float())
        if pmask.sum() < 4:
            return pred_a.new_zeros(()), pred_a.new_zeros(())

    if huber_delta is not None:
        r = torch.sqrt(sq.clamp(min=1e-12))
        sq = torch.where(r <= huber_delta,
                         0.5 * sq,
                         huber_delta * (r - 0.5 * huber_delta))

    if pmask is None:
        loss = sq.mean()
        tgt = (d_true ** 2).sum(dim=-1).mean()
    else:
        n = pmask.sum().clamp(min=1.0)
        loss = (sq * pmask).sum() / n
        tgt = ((d_true ** 2).sum(dim=-1) * pmask).sum() / n
    # tgt is the loss a NO-CHANGE predictor would pay: the squared magnitude of
    # the true displacement. Logging both makes it immediately visible whether
    # the model is beating "predict that nothing moves", which is the comparator
    # the benchmark already reports as do-nothing.
    return loss, tgt


def couple_pair_noise(noise, shared_a, shared_b, idx_a=0, idx_b=1):
    """Copy element A's noise onto element B's CORRESPONDING atoms, in place.

    Same seed is NOT matched noise when the two states have different atom
    counts: a phosphorylated peptide carries four extra atoms, so an identically
    seeded draw consumes the stream differently and the shared atoms receive
    different values. The phosphate's own atoms keep their independent noise --
    they have no partner, and forcing anything there would be meaningless.
    """
    out = noise.clone()
    out[idx_b, shared_b] = out[idx_a, shared_a]
    return out


# ----------------------------------------------------------------- self tests
def _rand_rot(g):
    A = torch.randn(3, 3, generator=g, dtype=torch.float64)
    Q, R = torch.linalg.qr(A)
    Q = Q * torch.sign(torch.diagonal(R)).unsqueeze(0)
    if torch.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


def _case(g, n_frame=150, n_pep=10):
    ta = torch.randn(n_frame + n_pep, 3, generator=g, dtype=torch.float64) * 10
    disp = torch.randn(n_pep, 3, generator=g, dtype=torch.float64) * 0.5
    tb = ta.clone()
    tb[n_frame:] += disp
    fa = list(range(n_frame)); pa = list(range(n_frame, n_frame + n_pep))
    return ta, tb, fa, fa, pa, pa, disp


def _run_tests():
    g = torch.Generator().manual_seed(1212)
    ta, tb, fa, fb, pa, pb, disp = _case(g)
    ok = True

    # TOLERANCE. _kabsch_rt solves in float32 on purpose, so any quantity that
    # passes through the transform carries roughly 1e-7 relative error. Asserting
    # 1e-12 against an analytically computed float64 reference therefore fails on
    # a CORRECT implementation -- the same mistake this project already made once
    # with a 1e-9 self-superposition check that had to become 1e-5. Comparisons
    # against an exact reference use a RELATIVE tolerance; comparisons where both
    # sides traverse the same float32 path (the invariance test) stay exact,
    # because there the errors cancel and a loose bound would hide a real bug.
    REL = 1e-5

    def close(a, b):
        return abs(a - b) <= REL * max(1.0, abs(b))

    def chk(name, cond, extra=""):
        nonlocal ok
        print(f"    {'PASS' if cond else 'FAIL'}  {name}{extra}")
        ok = ok and bool(cond)

    # 1. perfect prediction -> zero
    l, t = differential_loss(ta, tb, ta, tb, fa, fb, pa, pb, fa, fb)
    chk("perfect prediction gives zero", l.item() < 1e-18, f"   ({l.item():.3e})")

    # 2. a NO-CHANGE predictor pays exactly the true displacement's magnitude,
    #    which is the do-nothing baseline the benchmark reports
    l2, t2 = differential_loss(ta, ta, ta, tb, fa, fb, pa, pb, fa, fb)
    want = (disp ** 2).sum(dim=-1).mean()
    chk("no-change predictor equals the do-nothing baseline",
        close(l2.item(), want.item()),
        f"   ({l2.item():.10f} vs {want.item():.10f})")
    chk("tgt reports that same baseline",
        close(t2.item(), want.item()),
        f"   ({t2.item():.10f})")

    # 3. FRAME INVARIANCE -- the test that matters. Rotate and translate the two
    #    structures INDEPENDENTLY, exactly as center_random_augmentation does,
    #    and the loss must not move.
    Ra, Rb = _rand_rot(g), _rand_rot(g)
    sa = torch.randn(3, generator=g, dtype=torch.float64) * 7
    sb = torch.randn(3, generator=g, dtype=torch.float64) * 7
    pred_a, pred_b = ta.clone(), tb.clone()
    pred_a[pa[0]] += 0.4   # make the loss nonzero so invariance is meaningful
    base, _ = differential_loss(pred_a, pred_b, ta, tb, fa, fb, pa, pb, fa, fb)
    aug, _ = differential_loss(pred_a @ Ra.T + sa, pred_b @ Rb.T + sb,
                               ta @ Ra.T + sa, tb @ Rb.T + sb,
                               fa, fb, pa, pb, fa, fb)
    chk("invariant to independent augmentation of A and B",
        abs(base.item() - aug.item()) < 1e-16,
        f"   ({base.item():.12f} vs {aug.item():.12f})")
    chk("the invariance test is not vacuous (loss is nonzero)",
        base.item() > 1e-6, f"   ({base.item():.6f})")

    # 4. predicting the OPPOSITE displacement costs 4x the do-nothing baseline
    pred_b2 = ta.clone(); pred_b2[pa] -= disp
    l4, _ = differential_loss(ta, pred_b2, ta, tb, fa, fb, pa, pb, fa, fb)
    chk("opposite displacement costs 4x do-nothing",
        close(l4.item(), 4 * want.item()),
        f"   ({l4.item():.10f} vs {4 * want.item():.10f})")

    # 5. reflections must be rejected: a mirrored B must NOT align as if proper
    M = torch.eye(3, dtype=torch.float64); M[0, 0] = -1
    Rm, _, _ = _kabsch_rt(tb @ M.T, tb)
    chk("alignment never returns a reflection",
        torch.linalg.det(Rm).item() > 0,
        f"   (det {torch.linalg.det(Rm).item():+.6f})")

    # 6. coupled noise actually lands on corresponding atoms
    nz = torch.randn(2, 20, 3, generator=g, dtype=torch.float64)
    sh_a, sh_b = [0, 1, 5, 9], [2, 3, 7, 11]
    cz = couple_pair_noise(nz, sh_a, sh_b)
    chk("coupled noise copies A onto B's partners",
        torch.allclose(cz[1, sh_b], cz[0, sh_a]))
    keep = [i for i in range(20) if i not in sh_b]
    chk("coupled noise leaves unpartnered atoms alone",
        torch.allclose(cz[1, keep], nz[1, keep]))

    # 7. resolved mask excludes phantom atoms at the origin
    tb_bad = tb.clone(); tb_bad[pa[3]] = 0.0
    res_a = torch.ones(len(ta)); res_b = torch.ones(len(tb)); res_b[pa[3]] = 0
    l7, _ = differential_loss(ta, tb_bad, ta, tb_bad, fa, fb, pa, pb, fa, fb,
                              resolved_a=res_a, resolved_b=res_b)
    chk("a phantom atom at the origin is excluded", l7.item() < 1e-18,
        f"   ({l7.item():.3e})")
    # The companion check must have TEETH. Comparing tb_bad against itself is
    # zero whether or not the mask works, so that form of the test would print
    # PASS for a broken mask -- the same vacuity that let three superposition
    # mutants through a self-check earlier in this project. Here the phantom sits
    # in the TRUTH only, so an unmasked loss must blow up.
    l7b, _ = differential_loss(ta, tb, ta, tb_bad, fa, fb, pa, pb, fa, fb)
    chk("and WOULD corrupt the loss if the mask were ignored",
        l7b.item() > 1.0, f"   ({l7b.item():.3f} unmasked vs "
                          f"{l7.item():.3e} masked)")

    print()
    print("    " + ("ALL CHECKS PASSED" if ok else "*** FAILURES ABOVE ***"))
    return 0 if ok else 1


if __name__ == "__main__":
    import sys
    print(__doc__)
    print("  SELF TESTS (CPU, float64, no model required)")
    sys.exit(_run_tests())
