#!/usr/bin/env python3
"""Give a modified residue a token identity WITHOUT collapsing it to one token.

    python3 patches/atom_parent_typing.py <repo_root>         # apply
    python3 patches/atom_parent_typing.py <repo_root> --check  # report only

Env-gated, default off: with `BOLTZ_ATOM_TYPING` unset or "off" the tokenizer
takes exactly the upstream path.

THE ARCHITECTURAL CONSTRAINT THIS REMOVES
-----------------------------------------
Read out of pristine upstream v1.0.0, `src/boltz/data/tokenize/boltz.py`, not
inferred from behaviour:

    if res["is_standard"]:
        ...  res_type=res["res_type"],          # one token for the residue
    else:
        # We use the unk protein token as res_type
        unk_token = const.unk_token["PROTEIN"]
        unk_id = const.token_ids[unk_token]
        for i, atom in enumerate(atom_data):
            ...  res_type=unk_id,               # one token per atom, identity GONE

So Boltz-1 offers a modified residue exactly two options, and they are mutually
exclusive:

  is_standard=True   identity is carried (`res["res_type"]` is read), but the
                     residue becomes ONE token, its atoms stop being tokens, and
                     the OG-P phosphoester bond becomes a self-loop. Measured
                     consequence: the phosphate detaches, OG-P 3.9-4.2 A against
                     a 1.54 A bond, in 120 of 120 samples
                     (reports/RESULT_typing_detaches_phosphate.md).

  is_standard=False  the atoms keep their own tokens and the bond graph is
                     intact, but EVERY one of those tokens is typed `unk`. The
                     residue's own `res_type` field is never read. A
                     phosphoserine, a phosphothreonine and an O-sulfo-serine are
                     the same token sequence.

**Identity and per-atom geometry cannot both be had.** That is a stronger and
more specific statement than "SEP is typed UNK"
(reports/RESULT_there_is_no_phospho_token.md), and it explains a result the
project already had but could not account for: `RESULT_chem_intervention.md`
found Boltz-1 discriminates standard substitutions at P4 (ASP p=0.004) but not
phosphate against alanine (p=0.20, 0.14). A standard substitution changes
`res_type`; phosphorylation cannot reach it at all.

THE FIX
-------
Break the coupling. In the non-standard branch, type each atom token by the
residue's PARENT standard residue instead of `unk`. Everything else is
untouched: one token per atom, the bond graph, centers, disto atoms, frames,
coordinates, atom order, and the processed npz on disk.

Parameter-free. It reuses the parent's already-trained embedding row, adds no
vocabulary entry, and needs no retraining -- which matters here beyond
convenience, because every phosphopeptide structure in this benchmark is in
TRAIN (reports/RESULT_the_finetune_was_never_evaluable.md), so a training-based
fix is very hard to make interpretable and an inference-time one is not subject
to that objection at all.

WHY THIS PATCH AND NOT patches/parent_typing.py
-----------------------------------------------
That patch edits `data/parse/schema.py`, which only the `boltz predict` path
calls. `scripts/retype_processed.py` exists precisely because setting
`BOLTZ_PARENT_TYPING=treatment` on an eval job "runs cleanly, changes nothing,
and produces numbers identical to the off arm -- a false negative that looks
like a real result". This patch edits the TOKENIZER, which both the prediction
and the training/validation paths go through, so it is live on the eval path
with no data rewriting.

ARMS (BOLTZ_ATOM_TYPING)
------------------------
  off     upstream. The default.
  parent  every atom token of the modified residue gets the parent's token:
          SEP -> SER, TPO -> THR, PTR -> TYR, SEP-like analogues below.
  shared  only atoms whose NAME also exists in the parent residue get the
          parent's token; P/O1P/O2P/O3P stay `unk`. More chemically literal --
          the phosphate really is not part of a serine -- and it separates
          "the residue is a serine" from "these particular atoms are serine
          atoms".
  sham    the WRONG parent (TRP), atom lists and tokenisation identical to
          `parent`. This is the control that separates "any change to the token"
          from "the right identity", and a freshly invented token could not play
          that role because it would carry no trained identity at all.

The sham matters more than usual here: `parent` changes ~10 of a 10-mer
peptide's ~19 tokens, so almost any difference it produces would otherwise be
attributable to perturbing the token sequence rather than to naming it
correctly.
"""

from __future__ import annotations

import os
import sys

TARGET = os.path.join("boltz-src", "src", "boltz", "data", "tokenize", "boltz.py")

OLD = """                # Non-standard are tokenized per atom
                else:
                    # We use the unk protein token as res_type
                    unk_token = const.unk_token["PROTEIN"]
                    unk_id = const.token_ids[unk_token]
"""

NEW = '''                # Non-standard are tokenized per atom
                else:
                    # We use the unk protein token as res_type
                    unk_token = const.unk_token["PROTEIN"]
                    unk_id = const.token_ids[unk_token]

                    # LOCAL PATCH (atom-parent-typing state). Inert unless
                    # BOLTZ_ATOM_TYPING is set. See
                    # patches/atom_parent_typing.py.
                    #
                    # Upstream types EVERY atom token of a non-standard residue
                    # `unk`, and never reads the residue's own res_type, so a
                    # modified residue can have per-atom tokens and a bond graph
                    # OR a chemical identity, never both. This gives the atom
                    # tokens the parent standard residue's token instead, which
                    # is parameter-free: it reuses an embedding row that is
                    # already trained, adds no vocabulary, and needs no
                    # retraining.
                    _at_mode = _atom_typing_mode()
                    _at_id = unk_id
                    _at_shared = None
                    if _at_mode != "off":
                        _rname = res["name"]
                        if not isinstance(_rname, str):
                            _rname = (
                                _rname.decode() if isinstance(_rname, bytes)
                                else str(_rname)
                            )
                        _rname = _rname.strip().upper()
                        _parent = _atom_typing_parent(_rname, _at_mode)
                        if _parent is not None:
                            _ptok = const.token_ids.get(_parent)
                            if _ptok is None:
                                raise KeyError(
                                    f"BOLTZ_ATOM_TYPING={_at_mode} maps {_rname} to "
                                    f"{_parent!r}, which is not in const.token_ids. "
                                    f"Refusing rather than silently falling back to "
                                    f"unk, which would look like a null result."
                                )
                            _at_id = _ptok
                            if _at_mode == "shared":
                                _at_shared = set(
                                    const.ref_atoms.get(_parent, [])
                                )
'''

OLD2 = """                            res_idx=res["res_idx"],
                            res_type=unk_id,"""

NEW2 = """                            res_idx=res["res_idx"],
                            res_type=(
                                _at_id
                                if (
                                    _at_shared is None
                                    or _atom_name_of(atom) in _at_shared
                                )
                                else unk_id
                            ),"""

OLD3 = """class BoltzTokenizer(Tokenizer):"""

NEW3 = '''def _atom_typing_mode():
    """off | parent | shared | sham. Read fresh so a test can flip it."""
    m = os.environ.get("BOLTZ_ATOM_TYPING", "off").strip().lower()
    if m in ("", "0", "false"):
        return "off"
    if m not in ("off", "parent", "shared", "sham"):
        raise ValueError(
            f"BOLTZ_ATOM_TYPING={m!r} is not one of off|parent|shared|sham. "
            f"Refusing rather than defaulting to off, because an unrecognised "
            f"arm name that silently becomes the control is exactly how a null "
            f"result gets manufactured."
        )
    return m


# Parent standard residue per modified code. Deliberately a small, explicit
# table rather than a CCD lookup: a wrong parent is a wrong experiment, and the
# three that matter here are the three the project actually has data for.
# TPO and PTR appear in ZERO training records (reports/LEDGER_every_direction.md)
# and are listed only so an unexpected record raises instead of silently
# reverting to unk.
_AT_PARENT = {
    "SEP": "SER",    # phosphoserine
    "TPO": "THR",    # phosphothreonine
    "PTR": "TYR",    # phosphotyrosine
    "OSE": "SER",    # O-sulfo-serine, present in the EPR family (7S7D)
    "E7P": "SER",    # phosphonate analogue, present in the EPR family (7S79)
}
# One wrong identity for every code, with the same atom list and the same
# tokenisation, so the sham differs from the treatment ONLY in which trained
# identity is asserted.
_AT_SHAM = {k: "TRP" for k in _AT_PARENT}


def _atom_typing_parent(code, mode):
    if mode == "sham":
        return _AT_SHAM.get(code)
    return _AT_PARENT.get(code)


def _atom_name_of(atom):
    """Atom names are char-code arrays (ord(c) - 32), not strings.

    Read as strings they yield an empty name, every membership test fails, and
    the `shared` arm silently degenerates into upstream. That decoder has cost
    this project time twice, so it raises on a type it does not understand
    rather than returning something falsy.
    """
    v = atom["name"]
    if isinstance(v, str):
        return v.strip()
    if isinstance(v, bytes):
        return v.decode().strip()
    try:
        return "".join(chr(int(c) + 32) for c in v if int(c)).strip()
    except TypeError as exc:
        raise TypeError(
            f"cannot decode atom name of type {type(v)!r} for the `shared` arm"
        ) from exc


class BoltzTokenizer(Tokenizer):'''

EDITS = [
    ("the mode gate and parent lookup", OLD, NEW),
    ("the per-atom res_type", OLD2, NEW2),
    ("the helpers", OLD3, NEW3),
]


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    root = sys.argv[1]
    check = "--check" in sys.argv[2:]
    path = os.path.join(root, TARGET)
    if not os.path.exists(path):
        print(f"!! no {path}")
        return 1

    src = open(path, encoding="utf-8").read()
    if "BOLTZ_ATOM_TYPING" in src:
        print("== already applied")
        return 0
    if "\nimport os" not in src and "\nimport os\n" not in src:
        # The tokenizer does not import os upstream; add it with the helpers.
        EDITS[2] = (EDITS[2][0], EDITS[2][1], "import os\n\n\n" + EDITS[2][2])
        print("== note: adding `import os` with the helper block")

    for label, old, _new in EDITS:
        n = src.count(old)
        if n != 1:
            print(f"!! anchor for {label} matched {n} times, expected 1")
            print(f"!! anchor head: {old.splitlines()[0]!r}")
            return 1
    print(f"== all {len(EDITS)} anchors matched exactly once")
    if check:
        print("== --check given, nothing written")
        return 0

    for label, old, new in EDITS:
        src = src.replace(old, new, 1)
        print(f"   applied: {label}")
    open(path, "w", encoding="utf-8").write(src)
    print(f"== wrote {path}")
    print("== declare the state, then add the elif to scripts/ls6_unfrozen.slurm:")
    print("     git -C boltz-src diff > patches/boltz-src-with-atomtyping.expected.diff")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
