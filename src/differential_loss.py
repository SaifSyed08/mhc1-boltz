"""L_diff: supervise the DIFFERENCE between a phosphorylated and unmodified prediction.

WHAT DEFECT THIS TARGETS, WITH A NUMBER.
The model's predicted differential is the right size where the truth is ~0 and far too
small where the truth is a real rearrangement. Measured on peptide CA, ensemble means
(RESULT_the_model_underproduces_the_differential.md):

    |D_A - D_B| / |xa - xb| :  0.13-0.16 (7ciq/7dyn), 0.27-0.32 (7ciq/7cir),
                               0.56-0.59 (4nny/4nnx), 0.80-0.96 (controls)

Plain structure loss teaches each crystal separately and never sees this ratio. L_diff is
exactly the residual of that ratio, so the fine-tune has a primary endpoint that is not
"lDDT went up". Contrast guidance could only SCALE the differential at inference; it could
not fix its DIRECTION (cos 0.09-0.25 on 7cir), which is why it failed. A paired loss can
fix both, because it has the paired crystals as supervision.

    L_diff = || (D_P[S] - D_NP[S]) - (x*_P[S] - x*_NP[S]) ||^2 / |S|

WHY BOTH MEMBERS MUST SHARE THE NOISE AND THE FRAME.
Evaluated at the SAME noisy coordinates and noise level, the difference of the two
predictions is the conditioning effect. At different noise it is two diverging chains plus
the conditioning effect, and the loss would mostly supervise the divergence. This is the
same discipline the guidance work needed (src/keyed_noise.py), and it is a REFUSAL here,
not a recommendation: `differential_loss` raises if the two sigmas differ.

WHY A CONTROL PAIR IS A FREE REGULARISER.
For a pair whose crystals agree, the target difference is ~0, so the loss penalises any
predicted difference. The model is rewarded for NOT moving where the crystals do not move.
That is the behaviour the guidance track could never get: guidance moved the controls
~5x further than unguided, in the wrong direction.
"""
from __future__ import annotations

import torch


def kabsch_align(mobile: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
    """Rigid transform taking `mobile` onto `target`, applied to `mobile`. Differentiable.

    float64 inside, with the reflection fix, matching src/bond_projection.py so the two
    cannot disagree about what "aligned" means.
    """
    m64, t64 = mobile.double(), target.double()
    cm, ct = m64.mean(0), t64.mean(0)
    h = (m64 - cm).T @ (t64 - ct)
    u, _, vt = torch.linalg.svd(h)
    d = torch.sign(torch.det(vt.T @ u.T))
    corr = torch.diag(torch.stack([torch.ones_like(d), torch.ones_like(d), d]))
    r = vt.T @ corr @ u.T
    return ((m64 - cm) @ r.T + ct).to(mobile.dtype)


def differential_loss(
    pred_p: torch.Tensor,
    pred_np: torch.Tensor,
    true_p: torch.Tensor,
    true_np: torch.Tensor,
    sigma_p=None,
    sigma_np=None,
    frame_p: torch.Tensor | None = None,
    frame_np: torch.Tensor | None = None,
    weights: torch.Tensor | None = None,
) -> torch.Tensor:
    """Mean squared error of the predicted differential against the crystal differential.

    pred_*/true_*: (N, 3) over the SHARED atom set S, in the same order for both members.
    frame_*: optional (M, 3) receptor atoms used to put the two TRUE structures in one
        frame before differencing. Omit only if they are already aligned.
    weights: optional (N,) per-atom weights, e.g. 1 on peptide atoms and 0 elsewhere.

    Refuses rather than warns when the two members were evaluated at different noise, and
    when any shape disagrees: a silently mismatched pair would train on nonsense.
    """
    if sigma_p is not None or sigma_np is not None:
        sp = float(sigma_p) if sigma_p is not None else float("nan")
        sn = float(sigma_np) if sigma_np is not None else float("nan")
        if not (sp == sn):
            raise ValueError(
                f"differential_loss: the two members were evaluated at different noise "
                f"levels (sigma_p={sp}, sigma_np={sn}). Their difference would then be two "
                f"diverging chains plus the conditioning effect, and this loss would mostly "
                f"supervise the divergence. Evaluate both at the same sigma."
            )
    for name, a, b in (("pred", pred_p, pred_np), ("true", true_p, true_np)):
        if a.shape != b.shape:
            raise ValueError(f"differential_loss: {name}_p {tuple(a.shape)} != "
                             f"{name}_np {tuple(b.shape)}; the shared atom set must be "
                             f"identical and in the same order for both members")
    if pred_p.shape != true_p.shape:
        raise ValueError(f"differential_loss: pred {tuple(pred_p.shape)} != "
                         f"true {tuple(true_p.shape)}")

    tn = true_np
    if frame_p is not None and frame_np is not None:
        if frame_p.shape != frame_np.shape:
            raise ValueError("differential_loss: frame_p and frame_np must match in shape")
        # Align the unmodified TRUTH onto the modified truth's frame, using the receptor
        # only, then carry the same transform to its peptide. Fitting on the peptide would
        # remove the very displacement this loss exists to supervise.
        all_np = torch.cat([frame_np, true_np], dim=0)
        n_frame = frame_np.shape[0]
        moved = _apply_fit(frame_np, frame_p, all_np)
        tn = moved[n_frame:]

    d_pred = pred_p - pred_np
    d_true = true_p - tn
    err = (d_pred - d_true) ** 2
    if weights is not None:
        if weights.shape[0] != err.shape[0]:
            raise ValueError("differential_loss: weights must be one per shared atom")
        w = weights.to(err.dtype)[:, None]
        denom = w.sum() * err.shape[-1]
        if float(denom) <= 0:
            raise ValueError("differential_loss: all weights are zero")
        return (err * w).sum() / denom
    return err.mean()


def _apply_fit(mobile_frame, target_frame, points):
    """Fit mobile_frame onto target_frame; apply that transform to `points`."""
    m64, t64, p64 = mobile_frame.double(), target_frame.double(), points.double()
    cm, ct = m64.mean(0), t64.mean(0)
    h = (m64 - cm).T @ (t64 - ct)
    u, _, vt = torch.linalg.svd(h)
    d = torch.sign(torch.det(vt.T @ u.T))
    corr = torch.diag(torch.stack([torch.ones_like(d), torch.ones_like(d), d]))
    r = vt.T @ corr @ u.T
    return ((p64 - cm) @ r.T + ct).to(points.dtype)


def differential_ratio(pred_p, pred_np, true_p, true_np, eps: float = 1e-8):
    """The reported endpoint: (|predicted differential|, |true differential|, ratio, cosine).

    Not a loss. This is the number the capacity test moves, so it lives beside the loss
    rather than in a scoring script, to keep the two from drifting apart.
    """
    dp = (pred_p - pred_np).reshape(-1)
    dt = (true_p - true_np).reshape(-1)
    npred = torch.linalg.norm(dp)
    ntrue = torch.linalg.norm(dt)
    ratio = npred / ntrue.clamp_min(eps)
    cos = (dp @ dt) / (npred.clamp_min(eps) * ntrue.clamp_min(eps))
    return npred, ntrue, ratio, cos
