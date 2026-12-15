"""Couple two training forwards so their difference is the CONDITIONING effect.

Boltz has no trunk-only entry point: the trunk lives inside `Boltz.forward`, which then
calls `AtomDiffusion.forward`, and that function draws its own noise level, its own noise
and its own random augmentation (see PLAN_finetune_track.md section D). Calling it twice
for a phospho/unmodified pair therefore compares two different frames at two different
noise levels, and the difference is dominated by that rather than by the phosphorylation.

Rather than reimplement the trunk -- which would duplicate upstream code and drift from it
-- this module installs a patched `AtomDiffusion.forward` that takes sigma, noise and
augmentation from a shared `Coupling`. `Boltz.forward` is then called normally once per
member, so all of upstream's trunk code is reused unchanged, and the only thing this module
owns is the coupling itself. This mirrors how the guidance work patches `AtomDiffusion.sample`.

THE SHARED ATOMS GET BIT-IDENTICAL NOISE, THE REST DO NOT.
The two members do not have the same atoms: the phosphorylated one carries four more
(P, O1P, O2P, O3P). So "the same noise" is only definable on the shared set, and it is
supplied by `src/keyed_noise.py`, keyed on atom identity rather than on position in the
tensor -- the same machinery the guidance work needed, for the same reason.
"""
from __future__ import annotations

import contextlib
from dataclasses import dataclass, field

import torch


@dataclass
class Coupling:
    """Shared randomness for one paired step. Built once, consumed by both members."""

    sigma: float
    salt: int = 0                                      # per-STEP salt; see noise_for
    noise_by_key: dict = field(default_factory=dict)   # atom key -> (3,) noise
    augmentation: torch.Tensor | None = None           # one (4, 4) transform, or None
    calls: list = field(default_factory=list)          # member tag -> captured outputs
    _sigmas_seen: list = field(default_factory=list)

    def noise_for(self, keys, device, dtype) -> torch.Tensor:
        """(N, 3) noise for the given atom keys, identical wherever a key repeats.

        A key absent from the table is a per-member atom (a phosphate atom) and is drawn
        here, then cached, so that repeated calls within one step stay consistent.
        """
        rows = []
        for k in keys:
            k = int(k)
            if k not in self.noise_by_key:
                # The seed mixes the atom key with this coupling's SALT. Without the salt,
                # the draw is a pure function of the atom key, so a fresh Coupling per step
                # -- even with the cache cleared -- reproduces the SAME noise every step, and
                # a 200-step run trains on one noise realisation repeated 200 times. The
                # salt is what makes the draw vary ACROSS steps while staying identical
                # BETWEEN the two members of one step, which is the whole point.
                seed = (k * 0x9E3779B97F4A7C15 + self.salt * 0xBF58476D1CE4E5B9)
                g = torch.Generator(device="cpu").manual_seed(seed & 0x7FFFFFFFFFFFFFFF)
                self.noise_by_key[k] = torch.randn(3, generator=g, dtype=torch.float64)
            rows.append(self.noise_by_key[k])
        return torch.stack(rows).to(device=device, dtype=dtype)

    def record_sigma(self, s: float) -> None:
        """Refuse the step if the two members ever see different noise levels."""
        self._sigmas_seen.append(float(s))
        if len(set(self._sigmas_seen)) > 1:
            raise RuntimeError(
                f"Coupling: the two members were run at different noise levels "
                f"{sorted(set(self._sigmas_seen))}. Their difference would then be two "
                f"diverging chains plus the conditioning effect. This is the failure the "
                f"coupling exists to prevent, so the step is refused rather than trained on."
            )

    def assert_both_members_ran(self, expected: int = 2) -> None:
        if len(self.calls) != expected:
            raise RuntimeError(
                f"Coupling: {len(self.calls)} member(s) ran, expected {expected}. A paired "
                f"loss computed from one member is not a paired loss; refusing the step."
            )


def patched_forward(coupling: Coupling, tag: str, keys_fn):
    """Build a replacement for AtomDiffusion.forward that uses `coupling`'s randomness.

    keys_fn(feats) -> a sequence of per-atom integer identity keys.
    """

    def _forward(self, s_inputs, s_trunk, z_trunk, relative_position_encoding,
                 feats, multiplicity=1):
        coupling.record_sigma(coupling.sigma)
        # DO NOT LEAVE feats["coords"] RESHAPED. This wrote the flattened (B*N, L, 3) view
        # back into the dict, so the SECOND forward on the same feats read (1, 3136, 3) as
        # B=1, N=3136, L=3 and tried to reshape 9408 elements into [3136, 3, 3]. Every first
        # call succeeded, which is why a ONE-STEP selftest could not see it: the corruption
        # only shows on the second forward through the same dict. The original shape is
        # restored in a finally block below, so the dict a caller hands in is the dict it
        # gets back.
        orig_coords = feats["coords"]
        atom_coords = orig_coords
        if atom_coords.dim() == 4:
            B, N, L = atom_coords.shape[0:3]
            atom_coords = atom_coords.reshape(B * N, L, 3)
        elif atom_coords.dim() == 3:
            # Already flat: treat it as (B*N, L, 3) with N == 1 rather than re-splitting it.
            N = 1
        else:
            raise ValueError(
                f"coords has shape {tuple(atom_coords.shape)}; expected 4-D (B, N, L, 3) or "
                f"3-D (B*N, L, 3). Guessing here is how the reshape bug happened.")
        atom_coords = atom_coords.repeat_interleave(max(multiplicity // N, 1), 0)
        feats["coords"] = atom_coords

        # ONE augmentation for both members, or none. Upstream calls
        # center_random_augmentation here with its own randomness; that is trap 2.
        if coupling.augmentation is not None:
            r = coupling.augmentation[:3, :3].to(atom_coords)
            t = coupling.augmentation[:3, 3].to(atom_coords)
            atom_coords = atom_coords @ r.T + t

        keys = keys_fn(feats)
        noise = coupling.noise_for(keys, atom_coords.device, atom_coords.dtype)
        noise = noise.unsqueeze(0).expand_as(atom_coords) if noise.dim() == 2 else noise
        sigma = torch.full((atom_coords.shape[0],), coupling.sigma,
                           device=atom_coords.device, dtype=atom_coords.dtype)
        noised = atom_coords + sigma.view(-1, 1, 1) * noise

        denoised, _ = self.preconditioned_network_forward(
            noised, sigma, training=True,
            network_condition_kwargs=dict(
                s_inputs=s_inputs, s_trunk=s_trunk, z_trunk=z_trunk,
                relative_position_encoding=relative_position_encoding,
                feats=feats, multiplicity=multiplicity),
        )
        out = dict(noised_atom_coords=noised, denoised_atom_coords=denoised,
                   sigmas=sigma, aligned_true_atom_coords=atom_coords)
        coupling.calls.append((tag, out))
        feats["coords"] = orig_coords      # leave the caller's dict as we found it
        return out

    return _forward


@contextlib.contextmanager
def coupled(diffusion_cls, coupling: Coupling, tag: str, keys_fn):
    """Install the patched forward for the duration of one member's forward pass."""
    original = diffusion_cls.forward
    diffusion_cls.forward = patched_forward(coupling, tag, keys_fn)
    try:
        yield
    finally:
        diffusion_cls.forward = original
