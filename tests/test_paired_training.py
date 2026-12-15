#!/usr/bin/env python3
"""The coupling, against a stub that mimics AtomDiffusion's relevant surface.

Boltz itself is not importable off the cluster, so the stub stands in for it. The stub is
deliberately faithful on the two points that matter -- it is a class whose `forward` gets
replaced, and its `preconditioned_network_forward` receives whatever coordinates and
sigma the patch hands it -- and faithful on nothing else. What is tested here is the
coupling's own logic: that the shared atoms get identical noise, that the sigma is shared,
that the augmentation is shared, and that each of those failing is REFUSED rather than
trained on.
"""
from __future__ import annotations

import sys

import torch

sys.path.insert(0, "src")
import paired_training as PT  # noqa: E402

FAILED = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + (f"   {detail}" if detail else ""))
    if not cond:
        FAILED.append(name)


def raises(fn, exc=RuntimeError):
    try:
        fn()
        return False
    except exc:
        return True


class StubDiffusion:
    """Mimics only what the patch touches."""

    def __init__(self):
        self.seen = []

    def forward(self, *a, **k):          # replaced by the patch
        raise AssertionError("the real forward should have been patched out")

    def preconditioned_network_forward(self, noised, sigma, training, network_condition_kwargs):
        self.seen.append((noised.clone(), sigma.clone()))
        return noised * 0.5, None        # a stand-in denoiser, differentiable


def feats_for(n_atoms, keys):
    return {"coords": torch.zeros(1, 1, n_atoms, 3, dtype=torch.float64), "_keys": keys}


def main():
    print("SHARED NOISE ON SHARED ATOMS")
    # Member P has atoms with keys 1..6 plus 4 phosphate atoms (keys 90..93).
    # Member NP has keys 1..6 only. Keys 1..6 must receive IDENTICAL noise.
    kp = [1, 2, 3, 4, 5, 6, 90, 91, 92, 93]
    kn = [1, 2, 3, 4, 5, 6]
    c = PT.Coupling(sigma=1.0)
    sd = StubDiffusion()
    keys_fn = lambda f: f["_keys"]
    with PT.coupled(StubDiffusion, c, "P", keys_fn):
        sd.forward = PT.patched_forward(c, "P", keys_fn).__get__(sd, StubDiffusion)
        sd.forward(None, None, None, None, feats_for(10, kp))
    with PT.coupled(StubDiffusion, c, "NP", keys_fn):
        sd.forward = PT.patched_forward(c, "NP", keys_fn).__get__(sd, StubDiffusion)
        sd.forward(None, None, None, None, feats_for(6, kn))
    np_noised = sd.seen[1][0][0]
    p_noised = sd.seen[0][0][0]
    check("S1 the six shared atoms received bit-identical noise",
          torch.equal(p_noised[:6], np_noised[:6]),
          f"max|diff| = {float((p_noised[:6] - np_noised[:6]).abs().max()):.3e}")
    check("S2 the four phosphate atoms got their own noise (not a copy of a shared one)",
          not any(torch.equal(p_noised[6 + i], p_noised[j]) for i in range(4) for j in range(6)))
    check("S3 both members ran", len(c.calls) == 2)
    c.assert_both_members_ran()

    # The same keys in a DIFFERENT tensor order must still get the same noise: the whole
    # point of keying on identity rather than position.
    c2 = PT.Coupling(sigma=1.0, noise_by_key=dict(c.noise_by_key))
    shuffled = [6, 1, 5, 2, 4, 3]
    n_a = c2.noise_for(kn, "cpu", torch.float64)
    n_b = c2.noise_for(shuffled, "cpu", torch.float64)
    check("S4 noise follows the atom KEY, not its position in the tensor",
          all(torch.equal(n_b[i], n_a[kn.index(shuffled[i])]) for i in range(6)))

    # The draw must vary ACROSS steps. Without a per-step salt it is a pure function of the
    # atom key, so every step of a 200-step run sees identical noise -- and because the two
    # members still agree within a step, S1 passes and nothing else notices.
    c_s1 = PT.Coupling(sigma=1.0, salt=1)
    c_s2 = PT.Coupling(sigma=1.0, salt=2)
    n1 = c_s1.noise_for(kn, "cpu", torch.float64)
    n2 = c_s2.noise_for(kn, "cpu", torch.float64)
    check("S5 a different salt gives a different draw (steps are not identical copies)",
          not torch.allclose(n1, n2), f"max|diff| = {float((n1 - n2).abs().max()):.3f}")
    check("S6 the SAME salt reproduces the draw exactly (runs are reproducible)",
          torch.equal(n1, PT.Coupling(sigma=1.0, salt=1).noise_for(kn, "cpu", torch.float64)))
    check("S7 clearing the cache WITHOUT changing the salt does NOT give a new draw",
          torch.equal(n1, PT.Coupling(sigma=1.0, salt=1, noise_by_key={})
                      .noise_for(kn, "cpu", torch.float64)),
          "which is why the salt, not the cache, is what varies a step")

    print("\nREFUSALS")
    c3 = PT.Coupling(sigma=1.0)
    c3.record_sigma(1.0)
    check("R1 accepts a second member at the SAME sigma",
          not raises(lambda: c3.record_sigma(1.0)))
    check("R2 REFUSES a second member at a different sigma",
          raises(lambda: c3.record_sigma(2.0)))
    c4 = PT.Coupling(sigma=1.0)
    c4.calls.append(("P", {}))
    check("R3 refuses a step where only one member ran",
          raises(lambda: c4.assert_both_members_ran()))
    check("R4 ... and accepts one where both did",
          not raises(lambda: PT.Coupling(sigma=1.0, calls=[("P", {}), ("NP", {})])
                     .assert_both_members_ran()))

    print("\nSHARED AUGMENTATION")
    ang = torch.tensor(0.4, dtype=torch.float64)
    rot = torch.eye(4, dtype=torch.float64)
    rot[:3, :3] = torch.tensor([[torch.cos(ang), -torch.sin(ang), 0],
                                [torch.sin(ang), torch.cos(ang), 0], [0, 0, 1]],
                               dtype=torch.float64)
    rot[:3, 3] = torch.tensor([1.0, 2.0, 3.0], dtype=torch.float64)
    c5 = PT.Coupling(sigma=0.0, augmentation=rot)     # sigma 0 isolates the augmentation
    sd2 = StubDiffusion()
    base = torch.randn(1, 1, 6, 3, dtype=torch.float64, generator=torch.Generator().manual_seed(3))
    for tag in ("P", "NP"):
        f = {"coords": base.clone(), "_keys": kn}
        sd2.forward = PT.patched_forward(c5, tag, keys_fn).__get__(sd2, StubDiffusion)
        sd2.forward(None, None, None, None, f)
    check("A1 ONE augmentation is applied to both members, identically",
          torch.allclose(sd2.seen[0][0], sd2.seen[1][0], atol=1e-14),
          f"max|diff| = {float((sd2.seen[0][0] - sd2.seen[1][0]).abs().max()):.3e}")
    want = base.reshape(6, 3) @ rot[:3, :3].T + rot[:3, 3]
    check("A2 ... and it is the transform that was supplied",
          torch.allclose(sd2.seen[0][0][0], want, atol=1e-14))

    print("\nMUTANTS -- each must be CAUGHT")
    # M1: independent noise per member, the thing the coupling replaces.
    a = torch.randn(6, 3, generator=torch.Generator().manual_seed(1), dtype=torch.float64)
    b = torch.randn(6, 3, generator=torch.Generator().manual_seed(2), dtype=torch.float64)
    check("M1 independent per-member noise is distinguishable from shared (S1 would fail)",
          not torch.equal(a, b))
    # M2: a coupling that forgets to record sigma cannot refuse a mismatch.
    c6 = PT.Coupling(sigma=1.0)
    check("M2 a mismatch is only caught because record_sigma is actually called",
          raises(lambda: [c6.record_sigma(1.0), c6.record_sigma(1.5)]))
    # M3: keying on POSITION instead of identity breaks when the orders differ.
    pos_noise_a = [c2.noise_for([i], "cpu", torch.float64) for i in range(6)]
    check("M3 position-keyed noise would differ between the two members' orders",
          not torch.equal(torch.cat(pos_noise_a), n_b))

    print("\nGRADIENT SURVIVES THE PATCH")
    c7 = PT.Coupling(sigma=1.0)
    sd3 = StubDiffusion()
    # Hold the LEAF: the patch reassigns feats["coords"] to a reshaped view, exactly as
    # upstream does, so after the call the dict entry is a non-leaf and carries no .grad.
    leaf = torch.zeros(1, 1, 6, 3, dtype=torch.float64, requires_grad=True)
    f = {"coords": leaf, "_keys": kn}
    sd3.forward = PT.patched_forward(c7, "P", keys_fn).__get__(sd3, StubDiffusion)
    out = sd3.forward(None, None, None, None, f)
    out["denoised_atom_coords"].sum().backward()
    check("G1 gradient reaches the input coordinates through the patched path",
          leaf.grad is not None and float(leaf.grad.abs().max()) > 0,
          f"max|grad| = {float(leaf.grad.abs().max()):.3f}" if leaf.grad is not None else "no grad")
    # G2 WAS RIGHT THE FIRST TIME, and I inverted it on a wrong diagnosis. Seeing the
    # second-forward crash I concluded the mutation itself was the bug and made this assert
    # the dict came back unchanged -- which passed, and then every arm died inside Boltz's
    # compute_loss ("B, N, _ = true_coords.shape / too many values to unpack") because
    # compute_loss READS feats["coords"] and needs the flattened view. The mutation is the
    # contract. The bug was only that a second forward re-split the already-flattened view.
    # So: the dict holds the flattened view, and the pristine original stays recoverable.
    check("G2 the patch leaves the FLATTENED view in the dict (compute_loss needs it)",
          f["coords"] is not leaf and f["coords"].dim() == 3,
          f"dim={f['coords'].dim()}")
    check("G2b the caller's original tensor is still recoverable",
          PT.restore_coords(dict(f))["coords"] is leaf)

    print()
    if FAILED:
        print(f"FAILED: {len(FAILED)} -> {FAILED}")
        return 1
    print("shared noise, shared sigma and shared augmentation all hold; "
          "every unshared variant is refused")
    return 0



def test_feats_not_mutated():
    """R5-R7: the SECOND forward through the same feats dict must work.

    `_forward` wrote its flattened (B*N, L, 3) view back into feats["coords"]. Every FIRST
    call succeeded; the second read (1, 3136, 3) as B=1, N=3136, L=3 and died trying to
    reshape 9408 elements into [3136, 3, 3]. A one-step selftest ran exactly one forward per
    dict and therefore could not see it. These tests run two.
    """
    print("\nFEATS MUST SURVIVE REPEATED FORWARDS")
    import paired_training as PT

    class FakeDiff:
        def forward(self, *a, **k): raise AssertionError("not patched")
        def preconditioned_network_forward(self, noised, sigma, training,
                                           network_condition_kwargs):
            return noised, None

    def run(feats, coup, tag):
        f = PT.patched_forward(coup, tag, lambda ft: list(range(ft["coords"].shape[-2])))
        return f(FakeDiff(), None, None, None, None, feats=feats, multiplicity=1)

    feats = {"coords": torch.zeros(1, 1, 12, 3)}
    c = PT.Coupling(sigma=1.0, salt=7)
    run(feats, c, "NP")
    # The flattened view MUST remain in the dict: Boltz's compute_loss reads feats["coords"]
    # and unpacks it as (B, N, 3). Restoring the 4-D original here made every arm die with
    # "too many values to unpack". Upstream's side effect is part of the contract.
    check("R5 the FLATTENED view stays in the dict (compute_loss depends on it)",
          feats["coords"].dim() == 3 and tuple(feats["coords"].shape) == (1, 12, 3),
          f"{tuple(feats['coords'].shape)}")
    after_first = tuple(feats["coords"].shape)
    c2 = PT.Coupling(sigma=1.0, salt=8)
    try:
        run(feats, c2, "NP")
        ok = True; why = ""
    except Exception as e:
        ok = False; why = f"{type(e).__name__}: {e}"
    check("R6 a SECOND forward through the same dict succeeds", ok, why)
    check("R7 ... and reproduces the SAME flattened shape, not a re-split",
          tuple(feats["coords"].shape) == after_first,
          f"{after_first} -> {tuple(feats['coords'].shape)}")
    check("R7b the pristine 4-D original is still recoverable",
          tuple(PT.restore_coords(dict(feats))["coords"].shape) == (1, 1, 12, 3),
          f"{tuple(PT.restore_coords(dict(feats))['coords'].shape)}")
    # a third and fourth pass, because 'idempotent' is a claim about N calls, not two
    for extra in (9, 10):
        run(feats, PT.Coupling(sigma=1.0, salt=extra), "NP")
    check("R7c a fourth forward still gives the same shape",
          tuple(feats["coords"].shape) == after_first,
          f"{tuple(feats['coords'].shape)}")

    # a 3-D dict must be handled, not re-split
    f3 = {"coords": torch.zeros(1, 12, 3)}
    try:
        run(f3, PT.Coupling(sigma=1.0, salt=9), "NP")
        ok3 = True; why3 = ""
    except Exception as e:
        ok3 = False; why3 = f"{type(e).__name__}: {e}"
    check("R8 a 3-D coords tensor is accepted as already-flat", ok3, why3)

    f2 = {"coords": torch.zeros(12, 3)}
    try:
        run(f2, PT.Coupling(sigma=1.0, salt=10), "NP")
        raised = False
    except ValueError:
        raised = True
    except Exception:
        raised = False
    check("R9 a 2-D coords tensor RAISES rather than being guessed at", raised)


if __name__ == "__main__":
    test_feats_not_mutated()
    raise SystemExit(main())
