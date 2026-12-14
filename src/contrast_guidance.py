"""Contrast guidance: amplify what the phosphate does to the denoiser, and nothing else.

THE IDEA. Boltz-1's score model D(x_t, sigma | conditioning) predicts the clean
structure from a noisy one. For a phosphorylated record B and its unmodified
partner A, the quantity

        delta(x_t, sigma) = D_B(x_t | B)  -  D_A(x_t | A)        on shared atoms

is "what the phosphate changes about the prediction". Classifier-free-guidance
style amplification replaces D_B by D_B + w * delta on the shared atoms.

THE ISOLATION REQUIREMENT, which is the whole point of this module. A naive
version would run A and B as two separate trajectories and difference their
outputs. Those trajectories diverge -- same noise, different denoisers, so x_t
differs after the first step -- and the difference then mixes "the conditioning
changed" with "the two chains are at different places". Here BOTH denoisers are
evaluated on the SAME noisy coordinates: B's x_t restricted to the atoms the two
records share. A single trajectory is integrated (B's); A is only ever asked
"what would you predict from where B is?". delta is therefore a pure function of
the conditioning at fixed x_t and sigma, and is exactly zero when the two
conditionings agree.

WHAT IS DELIBERATELY NOT HERE. No alignment of D_A onto D_B. Both are equivariant
functions of the same input, so rigid-body differences between them are part of
the conditioning effect, not an artefact to be fitted away. Only the mean
translation of delta is removed (optionally), so guidance cannot walk the whole
molecule.

Pure array code, written to work on numpy arrays AND torch tensors, so the unit
tests run without a GPU and the same functions run in the sampler.
"""

from __future__ import annotations

import os

import numpy as np


# ---------------------------------------------------------------------------
# array helpers that behave identically on numpy and torch
# ---------------------------------------------------------------------------
def _is_torch(x) -> bool:
    return hasattr(x, "clone") and hasattr(x, "detach")


def _copy(x):
    return x.clone() if _is_torch(x) else x.copy()


def _zeros(shape, like):
    if _is_torch(like):
        import torch

        return torch.zeros(shape, dtype=like.dtype, device=like.device)
    return np.zeros(shape, dtype=like.dtype)


def _mean_atoms(x):
    """Mean over the atom axis (axis 1), keeping it, for (M, N, 3)."""
    return x.mean(dim=1, keepdim=True) if _is_torch(x) else x.mean(axis=1, keepdims=True)


def _as_index(idx, like):
    if _is_torch(like):
        import torch

        return torch.as_tensor(idx, dtype=torch.long, device=like.device)
    return np.asarray(idx, dtype=np.int64)


# ---------------------------------------------------------------------------
# atom correspondence
# ---------------------------------------------------------------------------
def shared_index(keys_b, real_b, keys_a, real_a, context: str = ""):
    """Index arrays pairing every real atom of A with the same atom in B.

    Returns (idx_b, idx_a), equal length, with idx_a ascending, such that
    keys_b[idx_b[i]] == keys_a[idx_a[i]] for every i.

    REFUSES, rather than degrading, when A has a real atom B lacks. Guidance
    needs to feed A the coordinates of B's trajectory; an A atom with no B
    counterpart would have to be invented, and an invented coordinate in a
    denoiser input is exactly the silent corruption this exists to avoid.
    B having atoms A lacks (the phosphate) is the expected case and is fine.
    """
    keys_b = np.asarray(keys_b, dtype=np.uint64)
    keys_a = np.asarray(keys_a, dtype=np.uint64)
    real_b = np.asarray(real_b, dtype=bool)
    real_a = np.asarray(real_a, dtype=bool)

    pos_b = np.flatnonzero(real_b)
    pos_a = np.flatnonzero(real_a)
    kb = keys_b[pos_b]
    ka = keys_a[pos_a]

    order = np.argsort(kb, kind="stable")
    kb_sorted = kb[order]
    where = np.searchsorted(kb_sorted, ka)
    where = np.clip(where, 0, kb_sorted.shape[0] - 1)
    found = kb_sorted[where] == ka
    if not found.all():
        raise ValueError(
            f"{context}: {int((~found).sum())} real atom(s) of the partner have no "
            f"counterpart in the guided record; refusing to invent coordinates for them"
        )
    idx_b = pos_b[order[where]]
    idx_a = pos_a
    # The pairing is the thing every later number rests on, so check it directly.
    if not np.array_equal(keys_b[idx_b], keys_a[idx_a]):
        raise AssertionError(f"{context}: atom pairing is not key-consistent")
    return idx_b.astype(np.int64), idx_a.astype(np.int64)


# ---------------------------------------------------------------------------
# the guidance step
# ---------------------------------------------------------------------------
def partner_input(x_b, idx_b, idx_a, n_a: int):
    """B's noisy coordinates, restricted to shared atoms, laid out as A's input.

    Atoms of A that are padding stay zero; they are masked by A's own
    atom_pad_mask and never read.
    """
    out = _zeros((x_b.shape[0], n_a, x_b.shape[-1]), x_b)
    out[:, _as_index(idx_a, x_b)] = x_b[:, _as_index(idx_b, x_b)]
    return out


def _kabsch_fit(a, b):
    """Rigidly (rotation + translation) fit `a` onto `b`, both (M, n, 3); returns the fitted `a`.

    Batched over M, double precision internally, proper rotations only (det = +1). Works on
    numpy arrays and torch tensors.
    """
    if _is_torch(a):
        import torch

        ca, cb = a.mean(dim=1, keepdim=True), b.mean(dim=1, keepdim=True)
        ac, bc = (a - ca).double(), (b - cb).double()
        U, _S, Vh = torch.linalg.svd(ac.transpose(1, 2) @ bc)
        d = torch.sign(torch.linalg.det(Vh.transpose(1, 2) @ U.transpose(1, 2)))
        d = torch.where(d == 0, torch.ones_like(d), d)
        D = torch.diag_embed(torch.stack([torch.ones_like(d), torch.ones_like(d), d], dim=-1))
        R = Vh.transpose(1, 2) @ D @ U.transpose(1, 2)
        return (ac @ R.transpose(1, 2) + cb.double()).to(a.dtype)
    ca, cb = a.mean(axis=1, keepdims=True), b.mean(axis=1, keepdims=True)
    ac, bc = (a - ca).astype(np.float64), (b - cb).astype(np.float64)
    U, _S, Vh = np.linalg.svd(np.swapaxes(ac, 1, 2) @ bc)
    d = np.sign(np.linalg.det(np.swapaxes(Vh, 1, 2) @ np.swapaxes(U, 1, 2)))
    d = np.where(d == 0, 1.0, d)
    D = np.zeros((a.shape[0], 3, 3))
    D[:, 0, 0] = D[:, 1, 1] = 1.0
    D[:, 2, 2] = d
    R = np.swapaxes(Vh, 1, 2) @ D @ np.swapaxes(U, 1, 2)
    return (ac @ np.swapaxes(R, 1, 2) + cb).astype(a.dtype)


def contrast_delta(den_b, den_a, idx_b, idx_a, remove_mean: bool = True, remove_rigid: bool = False):
    """D_B - D_A on shared atoms, shape (M, n_shared, 3).

    remove_mean   subtract the mean translation (the original behaviour).
    remove_rigid  subtract the best rigid motion (rotation + translation): the delta is
                  D_B - fit(D_A -> D_B). Added after measuring that at sigma >= 30 about 87%
                  of |D_B - D_A|^2 is rigid motion (~1 degree), which the groove-aligned
                  scorer removes but amplified guidance would otherwise apply.
    """
    b = den_b[:, _as_index(idx_b, den_b)]
    a = den_a[:, _as_index(idx_a, den_a)]
    if remove_rigid:
        return b - _kabsch_fit(a, b)
    d = b - a
    if remove_mean:
        d = d - _mean_atoms(d)
    return d


def carry_map(ref_pos, space_uid, real, idx_b):
    """For every REAL atom of B that has no partner counterpart (the phosphate), the shared
    atom it is attached to: returns (unshared_idx, parent_pos), where parent_pos indexes into
    the order of `idx_b`.

    The parent is the nearest SHARED atom, by distance in the REFERENCE conformer
    (`ref_pos`, which is noise-free), among atoms of the same residue (`ref_space_uid`). SEP's
    P is bonded to OG, and its three oxygens are bonded to P, so all four resolve to OG: the
    phosphate moves with the atom it hangs off, instead of being left behind. Refuses when an
    unshared atom has no shared atom in its residue, rather than guessing.
    """
    ref_pos = np.asarray(ref_pos, dtype=np.float64)
    space_uid = np.asarray(space_uid).astype(np.int64)
    real = np.asarray(real, dtype=bool)
    idx_b = np.asarray(idx_b, dtype=np.int64)
    shared = np.zeros(real.shape[0], dtype=bool)
    shared[idx_b] = True
    pos_of = {int(a): k for k, a in enumerate(idx_b)}
    un = np.flatnonzero(real & ~shared)
    parents = []
    for u in un:
        cand = idx_b[space_uid[idx_b] == space_uid[u]]
        if cand.size == 0:
            raise ValueError(f"carry_map: unshared atom {int(u)} has no shared atom in its residue")
        j = cand[np.linalg.norm(ref_pos[cand] - ref_pos[u], axis=1).argmin()]
        parents.append(pos_of[int(j)])
    return un.astype(np.int64), np.asarray(parents, dtype=np.int64)


def window_weight(sigma: float, w: float, sigma_min: float, sigma_max: float) -> float:
    """w inside [sigma_min, sigma_max], 0 outside. Noise levels are descending."""
    return float(w) if (sigma_min <= sigma <= sigma_max) else 0.0


def guide(x_noisy_b, den_b, denoise_a, idx_b, idx_a, n_a, w, remove_mean=True,
          remove_rigid=False, carry=None):
    """One guidance step. Returns (guided_den_b, delta).

    `denoise_a(x_a)` must evaluate the PARTNER's denoiser at the noise level the
    caller is currently using. It is handed B's own noisy coordinates, so both
    denoisers see the same x_t.

    The partner is evaluated even when w == 0 -- the pilot needs delta with no
    guidance applied -- and w == 0 returns den_b bit-for-bit.
    """
    x_a = partner_input(x_noisy_b, idx_b, idx_a, n_a)
    den_a = denoise_a(x_a)
    delta = contrast_delta(den_b, den_a, idx_b, idx_a, remove_mean=remove_mean,
                           remove_rigid=remove_rigid)
    if w == 0:
        return den_b, delta
    out = _copy(den_b)
    ib = _as_index(idx_b, out)
    out[:, ib] = out[:, ib] + w * delta
    if carry is not None:
        # atoms with no partner counterpart (the phosphate) move WITH the shared atom they hang
        # off, by that atom's delta, so the covalent bond to it is not stretched by w * delta.
        u_idx, parent_pos = carry
        iu = _as_index(u_idx, out)
        ip = _as_index(parent_pos, out)
        out[:, iu] = out[:, iu] + w * delta[:, ip]
    return out, delta


# ---------------------------------------------------------------------------
# configuration from the environment (read once per sample() call by the patch)
# ---------------------------------------------------------------------------
def parse_pairs(text: str) -> dict[str, str]:
    """'7cir:7ciq,7dyn:7ciq' -> {'7cir': '7ciq', '7dyn': '7ciq'} (guided : partner)."""
    out: dict[str, str] = {}
    for item in [t for t in text.replace(" ", "").split(",") if t]:
        if item.count(":") != 1:
            raise ValueError(f"BOLTZ_CONTRAST_PAIRS entry {item!r} is not guided:partner")
        b, a = item.split(":")
        if not b or not a or b == a:
            raise ValueError(f"BOLTZ_CONTRAST_PAIRS entry {item!r} is malformed")
        if b in out:
            raise ValueError(f"{b!r} appears twice in BOLTZ_CONTRAST_PAIRS")
        out[b] = a
    return out


def config_from_env() -> dict:
    """Read the contrast configuration. Absent BOLTZ_CONTRAST_PAIRS means OFF."""
    pairs_txt = os.environ.get("BOLTZ_CONTRAST_PAIRS", "")
    if not pairs_txt.strip():
        return {"on": False}
    w_txt = os.environ.get("BOLTZ_CONTRAST_W")
    if w_txt is None:
        raise ValueError(
            "BOLTZ_CONTRAST_PAIRS is set but BOLTZ_CONTRAST_W is not. Refusing to "
            "default the strength: an unstated w would make the arm name a lie."
        )
    feats_dir = os.environ.get("BOLTZ_CONTRAST_FEATS", "")
    if not feats_dir:
        raise ValueError("BOLTZ_CONTRAST_FEATS (partner feature cache dir) is not set")
    return {
        "on": True,
        "pairs": parse_pairs(pairs_txt),
        "w": float(w_txt),
        "sigma_min": float(os.environ.get("BOLTZ_CONTRAST_SIGMA_MIN", "0")),
        "sigma_max": float(os.environ.get("BOLTZ_CONTRAST_SIGMA_MAX", "1e9")),
        "remove_mean": os.environ.get("BOLTZ_CONTRAST_REMOVE_MEAN", "1") not in ("0", "false"),
        "feats_dir": feats_dir,
        "log_dir": os.environ.get("BOLTZ_CONTRAST_LOG", ""),
        "log_every": int(os.environ.get("BOLTZ_CONTRAST_LOG_EVERY", "10")),
    }


class StepLog:
    """Per-step record of the two denoised predictions, for the pilot analysis.

    Stores full denoised coordinates (float16) at every `every`-th step rather
    than a pre-digested statistic, so the direction analysis can use the same
    groove-frame machinery as the final-sample scorer and cannot disagree with it
    by construction of a second implementation.
    """

    def __init__(self, every: int):
        self.every = max(1, int(every))
        self.steps, self.sigma, self.den_b, self.den_a = [], [], [], []

    def add(self, step_idx, sigma, den_b, den_a):
        if step_idx % self.every != 0:
            return
        self.steps.append(int(step_idx))
        self.sigma.append(float(sigma))
        self.den_b.append(den_b.detach().cpu().numpy().astype(np.float16))
        self.den_a.append(den_a.detach().cpu().numpy().astype(np.float16))

    def write(self, path, idx_b, idx_a):
        np.savez_compressed(
            path,
            steps=np.array(self.steps),
            sigma=np.array(self.sigma),
            den_b=np.stack(self.den_b) if self.den_b else np.zeros(0),
            den_a=np.stack(self.den_a) if self.den_a else np.zeros(0),
            idx_b=np.asarray(idx_b),
            idx_a=np.asarray(idx_a),
        )


def extras_from_env(feats, idx_b, batch_index: int = 0) -> dict:
    """Optional behaviours, each off unless named:

        BOLTZ_CONTRAST_REMOVE_RIGID=1   remove rotation as well as translation from the delta
        BOLTZ_CONTRAST_CARRY=1          move unshared (phosphate) atoms with their parent atom

    Returns {"rigid": bool, "carry": None | (unshared_idx, parent_pos)}. The carry map is
    derived from THIS record's own features on every call.
    """
    rigid = os.environ.get("BOLTZ_CONTRAST_REMOVE_RIGID", "").strip() in ("1", "true", "on")
    want_carry = os.environ.get("BOLTZ_CONTRAST_CARRY", "").strip() in ("1", "true", "on")
    carry = None
    if want_carry:
        def _np(x):
            return x.detach().cpu().numpy() if hasattr(x, "detach") else np.asarray(x)

        carry = carry_map(
            _np(feats["ref_pos"][batch_index]),
            _np(feats["ref_space_uid"][batch_index]),
            _np(feats["atom_pad_mask"][batch_index]).astype(bool).ravel(),
            _np(idx_b),
        )
    if rigid or want_carry:
        n = 0 if carry is None else int(carry[0].size)
        print(f"[contrast] extras: remove_rigid={rigid} carry={want_carry} (unshared atoms carried: {n})", flush=True)
    return {"rigid": rigid, "carry": carry}
