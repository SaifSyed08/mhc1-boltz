#!/usr/bin/env python3
"""L_diff: analytic gradient, invariances, refusals, and mutants.

The analytic-gradient test is the point of this file. A loss whose gradient is subtly
wrong still trains -- to the wrong place -- and no amount of watching the loss curve go
down reveals it. So the gradient is checked against a closed form derived by hand, and
against finite differences, on coordinates where both are exact.
"""
from __future__ import annotations

import sys

import torch

sys.path.insert(0, "src")
import differential_loss as DL  # noqa: E402

FAILED = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + (f"   {detail}" if detail else ""))
    if not cond:
        FAILED.append(name)


def refuses(fn):
    try:
        fn()
        return False
    except ValueError:
        return True


def main():
    g = torch.Generator().manual_seed(11)
    N = 7
    pp = torch.randn(N, 3, generator=g, dtype=torch.float64)
    pn = torch.randn(N, 3, generator=g, dtype=torch.float64)
    tp = torch.randn(N, 3, generator=g, dtype=torch.float64)
    tn = torch.randn(N, 3, generator=g, dtype=torch.float64)

    print("ANALYTIC GRADIENT")
    # L = mean_over(N*3) [ (dp - dt)^2 ],  dp = pp - pn,  dt = tp - tn
    #   dL/d(pp) = 2 (dp - dt) / (3N),   dL/d(pn) = -2 (dp - dt) / (3N)
    a = pp.clone().requires_grad_(True)
    b = pn.clone().requires_grad_(True)
    loss = DL.differential_loss(a, b, tp, tn)
    loss.backward()
    resid = (pp - pn) - (tp - tn)
    want_a = 2 * resid / (N * 3)
    check("A1 dL/d(pred_p) matches the hand-derived form",
          torch.allclose(a.grad, want_a, atol=1e-12),
          f"max|diff| = {float((a.grad - want_a).abs().max()):.3e}")
    check("A2 dL/d(pred_np) is exactly its negation",
          torch.allclose(b.grad, -want_a, atol=1e-12))
    check("A3 the two gradients cancel (the loss sees only the DIFFERENCE)",
          torch.allclose(a.grad + b.grad, torch.zeros_like(a.grad), atol=1e-14))

    # Finite differences, independent of both the autograd and the hand derivation.
    eps = 1e-6
    i, j = 3, 1
    p1 = pp.clone(); p1[i, j] += eps
    p2 = pp.clone(); p2[i, j] -= eps
    fd = (DL.differential_loss(p1, pn, tp, tn) - DL.differential_loss(p2, pn, tp, tn)) / (2 * eps)
    check("A4 finite differences agree with autograd",
          abs(float(fd) - float(a.grad[i, j])) < 1e-9,
          f"fd = {float(fd):.9f}, autograd = {float(a.grad[i, j]):.9f}")

    print("\nWHAT THE LOSS IS ZERO ON, AND WHAT IT IS NOT")
    check("Z1 zero when the predicted differential equals the crystal differential",
          float(DL.differential_loss(tp, tn, tp, tn)) < 1e-28)
    # A COMMON RIGID SHIFT of both predictions must not be penalised: it cancels in the
    # difference. This is the property that makes the loss about state, not about pose.
    shift = torch.tensor([1.3, -0.7, 2.2], dtype=torch.float64)
    check("Z2 invariant to a shift applied to BOTH predictions",
          abs(float(DL.differential_loss(pp + shift, pn + shift, tp, tn))
              - float(DL.differential_loss(pp, pn, tp, tn))) < 1e-24)
    check("Z3 NOT invariant to a shift of one prediction only (it changes the differential)",
          abs(float(DL.differential_loss(pp + shift, pn, tp, tn))
              - float(DL.differential_loss(pp, pn, tp, tn))) > 1e-3)
    # The control-pair property: identical crystals penalise ANY predicted difference.
    l_ctrl = DL.differential_loss(pp, pn, tp, tp)
    check("Z4 with identical crystals the loss penalises any predicted difference",
          float(l_ctrl) > 0 and abs(float(l_ctrl) - float(((pp - pn) ** 2).mean())) < 1e-24,
          "equals mean((pred_p - pred_np)^2), i.e. pure 'do not move'")
    check("Z5 ... and is zero there only if the two predictions agree",
          float(DL.differential_loss(pp, pp, tp, tp)) < 1e-28)

    print("\nFRAME ALIGNMENT")
    # Rotate the unmodified TRUTH rigidly with its receptor; the loss must be unchanged
    # once the frame is supplied, because that rotation is not a state difference.
    ang = torch.tensor(0.6, dtype=torch.float64)
    rot = torch.tensor([[torch.cos(ang), -torch.sin(ang), 0.0],
                        [torch.sin(ang), torch.cos(ang), 0.0],
                        [0.0, 0.0, 1.0]], dtype=torch.float64)
    frame_p = torch.randn(12, 3, generator=g, dtype=torch.float64)
    base = DL.differential_loss(pp, pn, tp, tn, frame_p=frame_p, frame_np=frame_p)
    moved = DL.differential_loss(pp, pn, tp, tn @ rot.T + shift,
                                frame_p=frame_p, frame_np=frame_p @ rot.T + shift)
    check("F1 a rigid move of the unmodified truth WITH its receptor is absorbed",
          abs(float(base) - float(moved)) < 1e-18,
          f"|diff| = {abs(float(base) - float(moved)):.3e}")
    # ... but a move of the peptide alone is a real displacement and must register.
    unmoved = DL.differential_loss(pp, pn, tp, tn @ rot.T + shift,
                                   frame_p=frame_p, frame_np=frame_p)
    check("F2 a move of the peptide WITHOUT its receptor still registers",
          abs(float(base) - float(unmoved)) > 1e-3)

    print("\nREFUSALS")
    check("R1 refuses two different noise levels",
          refuses(lambda: DL.differential_loss(pp, pn, tp, tn, sigma_p=1.0, sigma_np=2.0)))
    check("R2 accepts equal noise levels",
          not refuses(lambda: DL.differential_loss(pp, pn, tp, tn, sigma_p=1.0, sigma_np=1.0)))
    check("R3 refuses mismatched shared-atom sets",
          refuses(lambda: DL.differential_loss(pp, pn[:-1], tp, tn)))
    check("R4 refuses pred/true shape disagreement",
          refuses(lambda: DL.differential_loss(pp, pn, tp[:-1], tn[:-1])))
    check("R5 refuses all-zero weights",
          refuses(lambda: DL.differential_loss(pp, pn, tp, tn, weights=torch.zeros(N))))
    check("R6 refuses a wrong-length weight vector",
          refuses(lambda: DL.differential_loss(pp, pn, tp, tn, weights=torch.ones(N - 1))))

    print("\nWEIGHTS")
    w = torch.zeros(N, dtype=torch.float64); w[:3] = 1.0
    sub = DL.differential_loss(pp[:3], pn[:3], tp[:3], tn[:3])
    check("W1 a 0/1 weight equals restricting to the selected atoms",
          abs(float(DL.differential_loss(pp, pn, tp, tn, weights=w)) - float(sub)) < 1e-22,
          f"{float(DL.differential_loss(pp, pn, tp, tn, weights=w)):.12f} vs {float(sub):.12f}")

    print("\nTHE REPORTED ENDPOINT")
    npred, ntrue, ratio, cos = DL.differential_ratio(tp, tn, tp, tn)
    check("E1 a perfect differential gives ratio 1 and cosine 1",
          abs(float(ratio) - 1) < 1e-12 and abs(float(cos) - 1) < 1e-12)
    half = tn + 0.5 * (tp - tn)
    _, _, ratio_h, cos_h = DL.differential_ratio(half, tn, tp, tn)
    check("E2 a half-sized differential in the RIGHT direction gives ratio 0.5, cosine 1",
          abs(float(ratio_h) - 0.5) < 1e-12 and abs(float(cos_h) - 1) < 1e-12,
          "this is the 7dyn failure mode: direction right, magnitude short")
    _, _, _, cos_r = DL.differential_ratio(tn - (tp - tn), tn, tp, tn)
    check("E3 a reversed differential gives cosine -1",
          abs(float(cos_r) + 1) < 1e-12)

    print("\nMUTANTS -- each must be CAUGHT")
    # M1: the classic error -- supervise the two structures separately instead of their
    # difference. Equals ||pp-tp||^2 + ||pn-tn||^2, which is BLIND to a shared shift.
    def wrong_separate(a_, b_, c_, d_):
        return ((a_ - c_) ** 2).mean() + ((b_ - d_) ** 2).mean()
    sep0 = wrong_separate(pp, pn, tp, tn)
    sep1 = wrong_separate(pp + shift, pn + shift, tp, tn)
    check("M1 a separate-structures loss is NOT shift-invariant (so Z2 distinguishes them)",
          abs(float(sep0) - float(sep1)) > 1e-3)
    # M2: forget to align the frame -> F1 must fail, which it does by construction.
    check("M2 omitting the frame leaves a rigid move unabsorbed",
          abs(float(DL.differential_loss(pp, pn, tp, tn))
              - float(DL.differential_loss(pp, pn, tp, tn @ rot.T + shift))) > 1e-3)
    # M3: fit the frame on the PEPTIDE instead of the receptor -> removes the very
    # displacement being supervised, driving the loss toward the no-motion answer.
    aligned_on_peptide = DL._apply_fit(tn, tp, tn)
    check("M3 fitting on the peptide itself destroys the displacement",
          float(((tp - aligned_on_peptide) ** 2).mean()) < float(((tp - tn) ** 2).mean()),
          "which is why _apply_fit is called with the RECEPTOR as the frame")

    print()
    if FAILED:
        print(f"FAILED: {len(FAILED)} -> {FAILED}")
        return 1
    print("gradient matches hand derivation and finite differences; invariances, "
          "refusals and mutants all hold")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
