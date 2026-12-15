"""Token-level phosphorylation mask, and the three zero-initialised layers that inject it.

WHY A MASK AT ALL, GIVEN BOLTZ ALREADY SEES THE PHOSPHATE.
Boltz-1 receives the phosphate's atoms, names and reference geometry through the atom
encoder, so the mask adds almost no INFORMATION. What it can add is a token-level handle
that lets the trunk route that information. Whether that matters is empirical and is what
arms B and D of the capacity test measure (PLAN_finetune_track.md). I do not predict a
Phospho-Tune-sized gain, because Phospho-Tune's base model (AF2) sees sequence only.

WHY THE MASK IS DERIVED FROM ATOM NAMES AND NOT FROM A RESIDUE TYPE.
Boltz-1 tokenises standard residues one token per residue and non-standard residues one
token per ATOM, and the project has already been burned once by changing how a modified
residue is typed (RESULT_parent_typing_fails_and_sham_explains_why.md: retyping SEP->SER
moved the peptide). So this module reads the phosphate's ATOM NAMES -- a residue is
phosphorylated iff it carries an atom named P together with at least one terminal
phosphate oxygen -- and NOTHING is added, removed or retyped. The mask is a feature
alongside the existing ones, never a change to tokenisation.

WHY ZERO INITIALISATION IS LOAD-BEARING.
W_s, W_zi and W_zj all start at exactly zero, so a freshly constructed model is
BIT-IDENTICAL to stock Boltz-1 and the first training step is a free inertness test. Any
difference at step 0 is a bug, not a result. `assert_inert` below is that test, and the
capacity test runs it before the first optimiser step.
"""
from __future__ import annotations

import torch
from torch import nn

# Terminal phosphate oxygens, spelled both ways the PDB uses.
PHOSPHATE_O = frozenset({"O1P", "O2P", "O3P", "OP1", "OP2", "OP3"})
PHOSPHO_RESIDUES = frozenset({"SEP", "TPO", "PTR", "OSE", "E7P"})  # for reference/reporting only


def atom_names(feats) -> list[list[str]]:
    """Per-batch list of atom names decoded from ref_atom_name_chars.

    Boltz stores this ONE-HOT, shape (B, N_atoms, 4, 64), where the last axis indexes
    ord(c) - 32. An earlier version of this function assumed an integer encoding of shape
    (B, N_atoms, 4); it passed every synthetic test and raised TypeError on the first real
    feature file. Both layouts are accepted now, and tests/test_phospho_mask.py exercises
    the one-hot path explicitly -- the synthetic fixture alone was testing a fiction.
    """
    chars = feats["ref_atom_name_chars"]
    if chars.dim() == 4:                      # (B, N, 4, 64) one-hot -> (B, N, 4) indices
        chars = chars.argmax(dim=-1)
    if chars.dtype.is_floating_point:
        chars = chars.round().long()
    out = []
    for b in range(chars.shape[0]):
        names = []
        for row in chars[b]:
            s = "".join(chr(int(c) + 32) for c in row.tolist()).strip()
            names.append(s)
        out.append(names)
    return out


def atom_phospho_mask(feats) -> torch.Tensor:
    """(B, N_atoms) float mask: 1 on every atom of a phosphorylated residue.

    A residue is phosphorylated iff it carries an atom named exactly "P" AND at least one
    terminal phosphate oxygen. Requiring BOTH is deliberate: "P" alone also matches a
    phosphate ion or a nucleotide backbone phosphorus, and a lone O1P can appear in a
    partially modelled ligand. Residue identity is (asym_id, residue_index), the same key
    the bond projection and the scorers use.
    """
    pad = feats["atom_pad_mask"].bool()
    a2t = feats["atom_to_token"]
    tok = a2t.argmax(dim=-1) if a2t.dim() == 3 else a2t
    asym = torch.gather(feats["asym_id"], 1, tok)
    resi = torch.gather(feats["residue_index"], 1, tok)
    names = atom_names(feats)

    mask = torch.zeros(pad.shape, dtype=torch.float32, device=pad.device)
    for b in range(pad.shape[0]):
        has_p, has_o = set(), set()
        for i in range(pad.shape[1]):
            if not bool(pad[b, i]):
                continue
            key = (int(asym[b, i]), int(resi[b, i]))
            nm = names[b][i]
            if nm == "P":
                has_p.add(key)
            elif nm in PHOSPHATE_O:
                has_o.add(key)
        hit = has_p & has_o
        if not hit:
            continue
        for i in range(pad.shape[1]):
            if bool(pad[b, i]) and (int(asym[b, i]), int(resi[b, i])) in hit:
                mask[b, i] = 1.0
    return mask


def token_phospho_mask(feats) -> torch.Tensor:
    """(B, N_tokens) float mask: 1 on every token holding at least one phosphorylated atom.

    Scattered from the atom mask through atom_to_token, so it is correct whether the
    residue was tokenised as one token or as one token per atom.
    """
    am = atom_phospho_mask(feats)
    a2t = feats["atom_to_token"]
    tok = a2t.argmax(dim=-1) if a2t.dim() == 3 else a2t
    n_tok = feats["token_pad_mask"].shape[1] if "token_pad_mask" in feats else int(tok.max()) + 1
    out = torch.zeros(am.shape[0], n_tok, dtype=am.dtype, device=am.device)
    out.scatter_reduce_(1, tok, am, reduce="amax", include_self=True)
    if "token_pad_mask" in feats:
        out = out * feats["token_pad_mask"].to(out.dtype)
    return out


class PhosphoConditioning(nn.Module):
    """s_inputs += W_s(m);  z += W_zi(m)_i + W_zj(m)_j.  All three start at EXACTLY zero."""

    def __init__(self, s_dim: int, z_dim: int, pair_product: bool = False):
        super().__init__()
        self.w_s = nn.Linear(1, s_dim, bias=False)
        self.w_zi = nn.Linear(1, z_dim, bias=False)
        self.w_zj = nn.Linear(1, z_dim, bias=False)
        # `m_i * m_j` is an ABLATION, not the default: it can only fire on
        # phospho-phospho token pairs, which in a single-site peptide is one cell.
        self.pair_product = pair_product
        self.w_zij = nn.Linear(1, z_dim, bias=False) if pair_product else None
        for layer in (self.w_s, self.w_zi, self.w_zj, self.w_zij):
            if layer is not None:
                nn.init.zeros_(layer.weight)

    def forward(self, s_inputs, z, m):
        """m: (B, N_tokens) float. Returns (s_inputs, z) with the mask injected."""
        mm = m.unsqueeze(-1)
        s_inputs = s_inputs + self.w_s(mm)
        z = z + self.w_zi(mm)[:, :, None, :] + self.w_zj(mm)[:, None, :, :]
        if self.pair_product:
            z = z + self.w_zij((mm[:, :, None, :] * mm[:, None, :, :]))
        return s_inputs, z

    @torch.no_grad()
    def assert_inert(self, s_inputs, z, m, tol: float = 0.0) -> None:
        """Refuse to proceed unless the module is a no-op at construction.

        Run BEFORE the first optimiser step. tol=0.0 on purpose: zero-initialised linear
        layers with no bias give exactly x + 0, so anything other than bit-identity is a
        bug (a bias left on, a non-zero init, a dtype promotion), not a tolerance question.
        """
        # Shapes first, with a message. A mismatch here used to surface as a broadcast
        # error from inside forward (382 against 391 tokens), which reads as a bug in the
        # conditioning rather than in the caller's fixture.
        if not (s_inputs.shape[1] == z.shape[1] == z.shape[2] == m.shape[1]):
            raise ValueError(
                f"assert_inert: token counts disagree -- s_inputs {tuple(s_inputs.shape)}, "
                f"z {tuple(z.shape)}, mask {tuple(m.shape)}. All three must describe the "
                f"SAME record; sizing s from one record and the mask from another is how "
                f"this first failed.")
        s2, z2 = self.forward(s_inputs, z, m)
        ds = float((s2 - s_inputs).abs().max())
        dz = float((z2 - z).abs().max())
        if ds > tol or dz > tol:
            raise AssertionError(
                f"PhosphoConditioning is NOT inert at initialisation: max|ds| = {ds:.3e}, "
                f"max|dz| = {dz:.3e}. The model must start bit-identical to stock Boltz-1, "
                f"so any step-0 difference is a bug and not a result."
            )


def attach_phospho_conditioning(model, s_dim=None, z_dim=None, mask_fn=None):
    """Inject the mask into a live Boltz1 without touching tokenisation. Returns the module.

    WHERE IT HOOKS, AND WHY THERE. Boltz1.forward computes
        s_inputs = self.input_embedder(feats)
        z_init   = z_init_1(s_inputs)_i + z_init_2(s_inputs)_j + self.rel_pos(feats) + ...
    so adding W_s(m) to `input_embedder`'s OUTPUT reaches the single representation and,
    through z_init_1/z_init_2, the pair representation as well; adding the row/column terms
    to `rel_pos`'s output reaches the pair representation directly. Together that is
    Phospho-Tune's three layers, with no token added, removed or retyped.

    WHY FORWARD HOOKS AND NOT ATTRIBUTE REPLACEMENT. Replacing `model.input_embedder` with a
    plain function removes that submodule from the module tree, and its parameters silently
    drop out of `model.parameters()` -- so the input embedder would stop being trained while
    everything still ran. A forward hook leaves the tree intact.
    """
    if mask_fn is None:
        mask_fn = token_phospho_mask
    if s_dim is None:
        s_dim = model.s_init.in_features
    # INFERRING THE PAIR DIMENSION. `model.rel_pos` is a RelativePositionEncoder, not a
    # Linear, so it has no `out_features` and the single-source guess here failed on every
    # mask-using arm with "could not infer z_dim; pass it" -- after the checkpoint had
    # loaded. Boltz exposes token_z in several places (model.py:155-171):
    #     self.z_init_1 = nn.Linear(s_input_dim, token_z, bias=False)
    #     self.rel_pos  = RelativePositionEncoder(token_z)  ->  .linear_layer out_features
    # so they are tried in order and the one that answered is printed, because a silently
    # inferred dimension is a dimension nobody checks.
    z_src = "passed in"
    if z_dim is None:
        sources = (
            ("model.z_init_1.out_features", lambda: model.z_init_1.out_features),
            ("model.z_init_2.out_features", lambda: model.z_init_2.out_features),
            ("model.rel_pos.linear_layer.out_features",
             lambda: model.rel_pos.linear_layer.out_features),
            ("model.rel_pos.out_features", lambda: model.rel_pos.out_features),
        )
        tried = []
        for path, get in sources:
            try:
                z_dim = int(get())
                z_src = path
                break
            except Exception as e:
                tried.append(f"{path} ({type(e).__name__})")
        if z_dim is None:
            raise ValueError(
                "attach_phospho_conditioning: could not infer z_dim from any of: "
                + "; ".join(tried)
                + f". The model's top-level attributes are: "
                + ", ".join(sorted(k for k in dir(model) if not k.startswith('_'))[:40])
                + ". Pass z_dim explicitly.")
    print(f"[phospho] z_dim={z_dim} (from {z_src}), s_dim={s_dim}", flush=True)

    cond = PhosphoConditioning(s_dim, z_dim)
    dev = next(model.parameters()).device
    cond.to(dev)

    def s_hook(module, inputs, output):
        feats = inputs[0]
        m = mask_fn(feats).to(device=output.device, dtype=output.dtype)
        return output + cond.w_s(m.unsqueeze(-1))

    def z_hook(module, inputs, output):
        feats = inputs[0]
        m = mask_fn(feats).to(device=output.device, dtype=output.dtype).unsqueeze(-1)
        out = output + cond.w_zi(m)[:, :, None, :] + cond.w_zj(m)[:, None, :, :]
        if cond.pair_product:
            out = out + cond.w_zij(m[:, :, None, :] * m[:, None, :, :])
        return out

    h1 = model.input_embedder.register_forward_hook(s_hook)
    h2 = model.rel_pos.register_forward_hook(z_hook)
    # Registering as a submodule puts its parameters into model.parameters(), so the
    # optimiser trains them, and leaves the step-0 inertness gate able to find it.
    model.phospho_conditioning = cond
    cond._hooks = (h1, h2)
    return cond


def shifted_token_mask(feats, shift: int = 2):
    """The mask moved to a DIFFERENT RESIDUE of the same chain: Phospho-Tune's own control.

    Phospho-Tune showed its mask was doing something specific by moving it two residues and
    watching the model modify the wrong serine. This is the mask's counterpart to the
    permuted-target `sham` arm: without it, a gain from the mask cannot be distinguished
    from the benefit of handing the model ANY extra per-token input.

    THE SHIFT IS BY RESIDUE, NOT BY TOKEN, and that distinction is not cosmetic. Boltz
    tokenises a non-standard residue one token per ATOM, so SEP occupies ten consecutive
    tokens (376-385 in 4nnx). A first version shifted by two TOKENS and produced 378-387 --
    eight of which still flag the real phosphoserine. The control was 80% a copy of the
    thing it was controlling for, while every synthetic test passed, because the synthetic
    fixture gave each residue a single token.

    The replacement mask covers every token of the target residue, so it points at one wrong
    residue cleanly. It does NOT preserve the token count: the target is usually a standard
    residue with one token, where SEP has ten. That asymmetry is unavoidable and is the
    weaker property to give up -- a control that points at the wrong residue with the wrong
    number of tokens is still a control; one that points at the right residue is not.
    """
    m = token_phospho_mask(feats)
    out = torch.zeros_like(m)
    a2t = feats["atom_to_token"]
    tok = a2t.argmax(dim=-1) if a2t.dim() == 3 else a2t
    pad = feats["token_pad_mask"].bool() if "token_pad_mask" in feats else None
    for b in range(m.shape[0]):
        flagged = (m[b] > 0).nonzero(as_tuple=True)[0]
        if flagged.numel() == 0:
            continue
        asym = feats["asym_id"][b]
        resi = feats["residue_index"][b]
        # residues carrying the flag, and the chain they sit in
        hit = {(int(asym[i]), int(resi[i])) for i in flagged.tolist()}
        for (ch, r0) in sorted(hit):
            same_chain = [j for j in range(m.shape[1])
                          if int(asym[j]) == ch and (pad is None or bool(pad[b, j]))]
            residues = sorted({int(resi[j]) for j in same_chain})
            targets = [r0 + shift, r0 - shift]
            targets += [r0 + d for d in range(shift - 1, 0, -1)]
            targets += [r0 - d for d in range(shift - 1, 0, -1)]
            tgt = next((t for t in targets
                        if t in residues and (ch, t) not in hit), None)
            if tgt is None:
                raise ValueError(
                    f"shifted_token_mask: chain {ch} has no residue to shift the flag from "
                    f"{r0} onto (residues present: {residues[:12]}...). An empty or "
                    f"overlapping shifted mask would make the maskshift arm a copy of the "
                    f"arm it controls, so this is refused rather than returned."
                )
            for j in same_chain:
                if int(resi[j]) == tgt:
                    out[b, j] = 1.0
    return out
