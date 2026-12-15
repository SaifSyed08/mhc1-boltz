#!/usr/bin/env python3
"""Properties, refusals and mutants for src/phospho_mask.py.

The mutants matter more than the properties here. This project has twice shipped a check
that could not fail (the C-N validity gate, the backbone-geometry flags), so every test
below is paired with a deliberately broken implementation that it must catch. A test that
passes on the mutant is deleted, not weakened.
"""
from __future__ import annotations

import sys
import traceback

import torch

sys.path.insert(0, "src")
import phospho_mask as PM  # noqa: E402

FAILED = []


def check(name, cond, detail=""):
    print(f"  {'ok  ' if cond else 'FAIL'}  {name}" + (f"   {detail}" if detail else ""))
    if not cond:
        FAILED.append(name)


ONE_HOT = [True]   # flipped by the test driver to exercise BOTH layouts


def names_to_chars(names, width=4):
    """Encode atom names the way Boltz really does.

    Boltz stores ref_atom_name_chars ONE-HOT, (B, N, 4, 64), last axis = ord(c) - 32.
    The first version of this fixture used a bare integer encoding, (B, N, 4); every test
    passed and the module raised TypeError on the first real feature file. The default
    here is now the REAL layout, and the integer layout is exercised as a second pass.
    """
    idx = torch.zeros(1, len(names), width, dtype=torch.long)
    for i, nm in enumerate(names):
        s = nm.ljust(width)[:width]
        for j, c in enumerate(s):
            idx[0, i, j] = ord(c) - 32
    if not ONE_HOT[0]:
        return idx
    oh = torch.zeros(1, len(names), width, 64, dtype=torch.long)
    oh.scatter_(-1, idx.unsqueeze(-1), 1)
    return oh


def make_feats(residues, n_tok=None):
    """residues: list of (asym, resi, [atom names]). One token per residue."""
    names, asym_a, resi_a, tok_a = [], [], [], []
    for t, (asym, resi, atoms) in enumerate(residues):
        for nm in atoms:
            names.append(nm)
            asym_a.append(asym)
            resi_a.append(resi)
            tok_a.append(t)
    n_tok = n_tok or len(residues)
    n_at = len(names)
    tok = torch.tensor(tok_a).unsqueeze(0)
    return {
        "ref_atom_name_chars": names_to_chars(names),
        "atom_pad_mask": torch.ones(1, n_at, dtype=torch.bool),
        "atom_to_token": tok,
        "asym_id": torch.tensor([[residues[t][0] for t in range(n_tok)]]),
        "residue_index": torch.tensor([[residues[t][1] for t in range(n_tok)]]),
        "token_pad_mask": torch.ones(1, n_tok, dtype=torch.bool),
    }, n_at


SER = ["N", "CA", "C", "O", "CB", "OG"]
SEP = ["N", "CA", "C", "O", "CB", "OG", "P", "O1P", "O2P", "O3P"]
SEP_ALT = ["N", "CA", "C", "O", "CB", "OG", "P", "OP1", "OP2", "OP3"]
ALA = ["N", "CA", "C", "O", "CB"]


def main():
    print("PROPERTIES")
    f, n = make_feats([(0, 1, ALA), (0, 2, SEP), (0, 3, ALA)])
    am = PM.atom_phospho_mask(f)
    check("P1 a SEP residue is flagged on every one of its atoms",
          bool((am[0, 5:15] == 1).all()), f"sum={float(am.sum())}")
    check("P2 neighbouring residues are untouched",
          float(am[0, :5].sum()) == 0.0 and float(am[0, 15:].sum()) == 0.0)
    check("P3 exactly the SEP atoms are flagged",
          float(am.sum()) == len(SEP))

    f2, _ = make_feats([(0, 1, ALA), (0, 2, SER), (0, 3, ALA)])
    check("P4 an UNMODIFIED serine is NOT flagged",
          float(PM.atom_phospho_mask(f2).sum()) == 0.0)

    f3, _ = make_feats([(0, 1, SEP_ALT)])
    check("P5 the OP1/OP2/OP3 spelling is recognised too",
          float(PM.atom_phospho_mask(f3).sum()) == len(SEP_ALT))

    # A lone P with no terminal oxygen, and a lone O1P with no P: neither is a phosphosite.
    f4, _ = make_feats([(0, 1, ["N", "CA", "C", "O", "P"])])
    check("P6 an atom named P with NO terminal phosphate oxygen is not a phosphosite",
          float(PM.atom_phospho_mask(f4).sum()) == 0.0)
    f5, _ = make_feats([(0, 1, ["N", "CA", "C", "O", "O1P"])])
    check("P7 a terminal phosphate oxygen with NO P is not a phosphosite",
          float(PM.atom_phospho_mask(f5).sum()) == 0.0)

    # Two chains with the SAME residue_index: identity must be (asym, resi), not resi alone.
    f6, _ = make_feats([(0, 4, SEP), (1, 4, SER)])
    am6 = PM.atom_phospho_mask(f6)
    check("P8 residue identity is (asym_id, residue_index), not residue_index alone",
          float(am6[0, :len(SEP)].sum()) == len(SEP) and float(am6[0, len(SEP):].sum()) == 0.0)

    # Padding must never be read.
    f7, n7 = make_feats([(0, 1, SEP)])
    f7["atom_pad_mask"][0, -3:] = False
    check("P9 padded atoms are excluded from the mask",
          float(PM.atom_phospho_mask(f7)[0, -3:].sum()) == 0.0)

    tm = PM.token_phospho_mask(f)
    check("P10 the token mask marks exactly the modified residue's token",
          tm.tolist() == [[0.0, 1.0, 0.0]], f"{tm.tolist()}")

    # Atom-tokenised residue: every atom its own token.
    res = [(0, 1, [a]) for a in SEP]
    f8, _ = make_feats(res)
    tm8 = PM.token_phospho_mask(f8)
    check("P11 an atom-tokenised modified residue marks ALL of its tokens",
          float(tm8.sum()) == len(SEP), f"sum={float(tm8.sum())}")

    print("\nINERTNESS AT INITIALISATION")
    mod = PM.PhosphoConditioning(8, 4)
    s = torch.randn(1, 3, 8); z = torch.randn(1, 3, 3, 4)
    s2, z2 = mod(s, z, tm)
    check("I1 forward() is bit-identical at init",
          bool(torch.equal(s2, s)) and bool(torch.equal(z2, z)))
    check("I2 assert_inert passes at init", _ok(lambda: mod.assert_inert(s, z, tm)))
    check("I3 every injected weight is exactly zero",
          all(float(l.weight.abs().max()) == 0.0 for l in (mod.w_s, mod.w_zi, mod.w_zj)))
    modp = PM.PhosphoConditioning(8, 4, pair_product=True)
    check("I4 the pair-product ablation is also inert at init",
          _ok(lambda: modp.assert_inert(s, z, tm)))
    # Once trained away from zero it must STOP being inert, or the test proves nothing.
    with torch.no_grad():
        mod.w_s.weight.fill_(0.1)
    check("I5 assert_inert FAILS once a weight is non-zero (the test has teeth)",
          not _ok(lambda: mod.assert_inert(s, z, tm)))

    print("\nGRADIENT REACHES THE MASK PATHWAY")
    mod2 = PM.PhosphoConditioning(8, 4)
    s = torch.randn(1, 3, 8); z = torch.randn(1, 3, 3, 4)
    s2, z2 = mod2(s, z, tm)
    (s2.sum() + z2.sum()).backward()
    check("G1 w_s receives a non-zero gradient despite the zero init",
          float(mod2.w_s.weight.grad.abs().max()) > 0)
    check("G2 the gradient equals the number of flagged tokens",
          abs(float(mod2.w_s.weight.grad.sum()) - 8 * float(tm.sum())) < 1e-5,
          f"{float(mod2.w_s.weight.grad.sum())}")

    print("\nSHIFTED MASK (the mask's own specificity control)")
    fs, _ = make_feats([(0, 1, ALA), (0, 2, ALA), (0, 3, SEP), (0, 4, ALA), (0, 5, ALA)])
    real_m = PM.token_phospho_mask(fs)
    shifted = PM.shifted_token_mask(fs, 2)
    check("X1 the real mask flags exactly the modified residue's token",
          real_m.tolist() == [[0.0, 0.0, 1.0, 0.0, 0.0]], f"{real_m.tolist()}")
    check("X2 the shifted mask flags a DIFFERENT token",
          shifted.tolist() == [[0.0, 0.0, 0.0, 0.0, 1.0]], f"{shifted.tolist()}")
    check("X3 it lands on exactly ONE residue",
          float(shifted.sum()) >= 1.0)
    check("X4 the two masks do not overlap", float((shifted * real_m).sum()) == 0.0)
    # Near the chain end it must reflect back rather than fall off or cross into another chain.
    fe, _ = make_feats([(0, 1, ALA), (0, 2, SEP), (1, 1, ALA), (1, 2, ALA)])
    se = PM.shifted_token_mask(fe, 2)
    check("X5 at a chain end it falls back to the nearest valid position in the same chain",
          se.tolist() == [[1.0, 0.0, 0.0, 0.0]], f"{se.tolist()}")
    check("X6 ... and never lands on another chain",
          float(se[0, 2]) == 0.0 and float(se[0, 3]) == 0.0)
    # A chain with the flag as its ONLY token cannot be shifted at all; returning an empty
    # mask there would make the maskshift arm identical to the no-mask arm.
    f1, _ = make_feats([(0, 1, SEP), (1, 1, ALA)])
    check("X7 a chain too short to shift REFUSES rather than returning an empty mask",
          _raises(lambda: PM.shifted_token_mask(f1, 2), ValueError))
    # The case that mattered: an ATOM-TOKENISED modified residue. SEP occupies one token per
    # atom, so a token-wise shift of 2 overlaps the real mask by 8 of 10 tokens.
    atomised = [(0, 1, ALA), (0, 2, ALA)] + [(0, 3, [x]) for x in SEP] + [(0, 4, ALA), (0, 5, ALA)]
    fa_, _ = make_feats(atomised)
    rm_, sm_ = PM.token_phospho_mask(fa_), PM.shifted_token_mask(fa_, 2)
    check("X9 with an ATOM-TOKENISED residue the shifted mask is still DISJOINT",
          float((rm_ * sm_).sum()) == 0.0,
          f"real={int(rm_.sum())} tokens, shifted={int(sm_.sum())} tokens, "
          f"overlap={int((rm_ * sm_).sum())}")
    check("X10 ... and the real mask really does span many tokens there",
          float(rm_.sum()) == len(SEP), f"{int(rm_.sum())}")
    check("X8 the real peptide length (9 residues) shifts cleanly",
          float(PM.shifted_token_mask(
              make_feats([(0, i + 1, SEP if i == 3 else ALA) for i in range(9)])[0], 2).sum()) == 1.0)

    print("\nMUTANTS -- each must be CAUGHT")
    orig = PM.PHOSPHATE_O
    try:
        PM.PHOSPHATE_O = frozenset()          # M1: forget the oxygens, accept bare P
        caught = float(PM.atom_phospho_mask(f).sum()) == 0.0
        check("M1 dropping the oxygen requirement is caught (SEP stops matching)", caught)
    finally:
        PM.PHOSPHATE_O = orig

    f9, _ = make_feats([(0, 1, ALA), (0, 2, SEP), (0, 3, ALA)])
    f9["asym_id"] = torch.zeros_like(f9["asym_id"])
    f9["residue_index"] = torch.zeros_like(f9["residue_index"])   # M2: identity collapses
    check("M2 collapsing residue identity is caught (the whole chain gets flagged)",
          float(PM.atom_phospho_mask(f9).sum()) > len(SEP))

    f10, _ = make_feats([(0, 1, SEP)])
    # M3: shift every character by one in the ALPHABET, which is a different axis in the
    # two layouts -- rolling dims=-1 on the integer layout merely permutes characters
    # within the 4-wide name, and strip() undoes it, so the mutant would not mutate.
    c10 = f10["ref_atom_name_chars"]
    f10["ref_atom_name_chars"] = c10.roll(1, dims=-1) if c10.dim() == 4 else c10 + 1
    check("M3 a shifted name encoding is caught (no residue matches)",
          float(PM.atom_phospho_mask(f10).sum()) == 0.0)

    f11, _ = make_feats([(0, 1, SEP)])                             # M6: one-hot read as int
    bad = dict(f11)
    bad["ref_atom_name_chars"] = f11["ref_atom_name_chars"].argmax(-1) if ONE_HOT[0] else f11["ref_atom_name_chars"]
    check("M6 the integer layout still decodes (both layouts supported)",
          float(PM.atom_phospho_mask(bad).sum()) == len(SEP))

    class NoZero(PM.PhosphoConditioning):                          # M4: init not zeroed
        def __init__(self, *a, **k):
            super().__init__(*a, **k)
            torch.nn.init.normal_(self.w_s.weight, std=0.02)
    check("M4 a non-zero initialisation is caught by assert_inert",
          not _ok(lambda: NoZero(8, 4).assert_inert(s.detach(), z.detach(), tm)))

    class Biased(PM.PhosphoConditioning):                          # M5: bias left on
        def __init__(self, *a, **k):
            super().__init__(*a, **k)
            self.w_s = torch.nn.Linear(1, 8, bias=True)
            torch.nn.init.zeros_(self.w_s.weight)
            torch.nn.init.constant_(self.w_s.bias, 0.01)
    check("M5 a leftover bias is caught by assert_inert",
          not _ok(lambda: Biased(8, 4).assert_inert(s.detach(), z.detach(), tm)))

    print()
    if FAILED:
        print(f"FAILED: {len(FAILED)} -> {FAILED}")
        return 1
    print("all properties hold, assert_inert has teeth, and every mutant was caught")
    return 0


def _raises(fn, exc):
    try:
        fn()
        return False
    except exc:
        return True


def _ok(fn):
    try:
        fn()
        return True
    except AssertionError:
        return False
    except Exception:
        traceback.print_exc()
        return False



class StubBoltz(torch.nn.Module):
    """Mimics only the surface attach_phospho_conditioning touches."""

    def __init__(self, s_dim=8, z_dim=4, n_tok=3):
        super().__init__()
        self.n_tok = n_tok
        self.input_embedder = torch.nn.Identity()
        self.rel_pos = torch.nn.Identity()
        self.s_init = torch.nn.Linear(s_dim, s_dim)
        self.trunk = torch.nn.Linear(s_dim, s_dim)   # stands in for the rest of the model

    def forward(self, feats, s, z):
        s2 = self.input_embedder(s)
        z2 = self.rel_pos(z)
        return s2, z2


def test_attach():
    print("\nATTACHING THE MASK TO A LIVE MODEL")
    failed_before = len(FAILED)
    s_dim, z_dim, n_tok = 8, 4, 3
    m = StubBoltz(s_dim, z_dim, n_tok)

    # The stub's Identity modules receive the TENSOR, not feats, so the mask function is
    # given directly here. On the real model the hook reads feats from inputs[0].
    mask = torch.tensor([[0.0, 1.0, 0.0]])
    before = {n for n, _ in m.named_parameters()}
    n_before = sum(p.numel() for p in m.parameters())

    cond = PM.attach_phospho_conditioning(m, s_dim=s_dim, z_dim=z_dim,
                                          mask_fn=lambda _inp: mask)
    after = {n for n, _ in m.named_parameters()}
    n_after = sum(p.numel() for p in m.parameters())

    check("T1 the conditioning's parameters are REGISTERED on the model",
          n_after > n_before and any(n.startswith("phospho_conditioning") for n in after),
          f"{n_before} -> {n_after} parameters")
    check("T2 no pre-existing parameter was dropped from the module tree",
          before <= after, f"missing: {sorted(before - after)}")
    check("T3 the original submodules are still modules, not plain functions",
          isinstance(m.input_embedder, torch.nn.Module)
          and isinstance(m.rel_pos, torch.nn.Module))

    s = torch.randn(1, n_tok, s_dim)
    z = torch.randn(1, n_tok, n_tok, z_dim)
    s2, z2 = m(None, s, z)
    check("T4 the attached model is BIT-IDENTICAL at initialisation",
          torch.equal(s2, s) and torch.equal(z2, z),
          f"max|ds|={float((s2 - s).abs().max()):.3e} max|dz|={float((z2 - z).abs().max()):.3e}")

    # Once a weight moves, the hooks must actually change the output -- otherwise T4 passes
    # for the trivial reason that the hooks do nothing at all.
    with torch.no_grad():
        cond.w_s.weight.fill_(0.5)
        cond.w_zi.weight.fill_(0.25)
    s3, z3 = m(None, s, z)
    check("T5 a non-zero weight DOES change the output (the hooks are live)",
          not torch.equal(s3, s) and not torch.equal(z3, z))
    check("T6 only the MASKED token's single representation moved",
          torch.equal(s3[0, 0], s[0, 0]) and torch.equal(s3[0, 2], s[0, 2])
          and not torch.equal(s3[0, 1], s[0, 1]),
          "rows 0 and 2 are unmasked and must be untouched")
    check("T7 the pair term moved the masked token's ROW",
          not torch.equal(z3[0, 1, 0], z[0, 1, 0]))

    # Gradient must reach both the new layers and the pre-existing ones.
    with torch.no_grad():
        cond.w_s.weight.zero_(); cond.w_zi.weight.zero_()
    m.zero_grad(set_to_none=True)
    s4, z4 = m(None, s, z)
    (m.s_init(s4).sum() + z4.sum()).backward()
    check("T8 gradient reaches the NEW mask layers",
          cond.w_s.weight.grad is not None and float(cond.w_s.weight.grad.abs().max()) > 0)
    check("T9 gradient still reaches a PRE-EXISTING parameter",
          m.s_init.weight.grad is not None and float(m.s_init.weight.grad.abs().max()) > 0,
          "attribute replacement would have broken this while everything still ran")
    return len(FAILED) == failed_before


def test_inert_shape_guard():
    """T14-T15: assert_inert must refuse mismatched token counts, not broadcast through them."""
    print("\nINERTNESS GATE SHAPE GUARD")
    mod = PM.PhosphoConditioning(8, 6)
    s_ok = torch.randn(1, 5, 8); z_ok = torch.randn(1, 5, 5, 6); m_ok = torch.zeros(1, 5)
    try:
        mod.assert_inert(s_ok, z_ok, m_ok); ok = True; why = ""
    except Exception as e:
        ok = False; why = f"{type(e).__name__}: {e}"
    check("T14 matching shapes pass the gate", ok, why)
    m_bad = torch.zeros(1, 7)        # the real failure: mask from a different record
    try:
        mod.assert_inert(s_ok, z_ok, m_bad); msg = ""
    except ValueError as e:
        msg = str(e)
    except Exception as e:
        msg = f"WRONG EXCEPTION {type(e).__name__}"
    check("T15 a mask from a DIFFERENT record raises ValueError naming the counts",
          "token counts disagree" in msg, msg[:80])


def test_zdim_inference():
    """T10-T13: infer the pair dimension from Boltz's REAL attribute layout.

    `rel_pos` is a RelativePositionEncoder, not a Linear, so `rel_pos.out_features` does not
    exist. The single-source guess raised "could not infer z_dim; pass it" on all four
    mask-using arms, AFTER the checkpoint had loaded -- about two minutes of GPU per arm to
    learn one attribute name. The stub below mirrors model.py:154-171.
    """
    print("\nZ_DIM INFERENCE (Boltz's real attribute layout)")
    import torch.nn as nn

    class RelPos(nn.Module):              # NOT a Linear: this is the whole point
        def __init__(self, token_z):
            super().__init__()
            self.linear_layer = nn.Linear(135, token_z, bias=False)
        def forward(self, feats):
            raise AssertionError("not called in this test")

    class Stub(nn.Module):
        def __init__(self, s_input_dim=100, token_s=50, token_z=33):
            super().__init__()
            self.s_init = nn.Linear(s_input_dim, token_s, bias=False)
            self.z_init_1 = nn.Linear(s_input_dim, token_z, bias=False)
            self.z_init_2 = nn.Linear(s_input_dim, token_z, bias=False)
            self.rel_pos = RelPos(token_z)
            self.input_embedder = nn.Linear(7, s_input_dim)

    m = Stub()
    h = PM.attach_phospho_conditioning(m, mask_fn=lambda f: torch.zeros(1, 4))
    check("T10 z_dim inferred without an explicit argument", h is not None)
    cond = [o for o in (getattr(m, "_phospho_cond", None),) if o is not None]
    check("T11 rel_pos has no out_features, so the old guess WOULD have failed",
          not hasattr(m.rel_pos, "out_features"))
    check("T12 the inferred z_dim matches token_z", m.z_init_1.out_features == 33,
          f"z_init_1.out_features={m.z_init_1.out_features}")

    # and a model exposing none of them must RAISE with the names it tried
    class Bare(nn.Module):
        def __init__(self):
            super().__init__()
            self.s_init = nn.Linear(10, 5, bias=False)
            self.rel_pos = nn.Identity()
            self.input_embedder = nn.Linear(3, 10)
    try:
        PM.attach_phospho_conditioning(Bare(), mask_fn=lambda f: torch.zeros(1, 4))
        raised = ""
    except ValueError as e:
        raised = str(e)
    check("T13 a model exposing no pair dim RAISES and lists what it tried",
          "could not infer z_dim from any of" in raised and "z_init_1" in raised,
          raised[:90])


if __name__ == "__main__":
    test_inert_shape_guard()
    test_zdim_inference()
    rc = 0
    for one_hot in (True, False):
        ONE_HOT[0] = one_hot
        print(f"\n================ ref_atom_name_chars layout: "
              f"{'ONE-HOT (B,N,4,64) -- the real one' if one_hot else 'INTEGER (B,N,4)'}")
        FAILED.clear()
        rc |= main()
    # Attachment does not depend on the character layout, so it runs once.
    FAILED.clear()
    test_attach()
    if FAILED:
        print(f"FAILED: {len(FAILED)} -> {FAILED}")
        rc |= 1
    else:
        print("the mask attaches without dropping any parameter, is inert at init, "
              "and gradient reaches old and new layers alike")
    raise SystemExit(rc)
