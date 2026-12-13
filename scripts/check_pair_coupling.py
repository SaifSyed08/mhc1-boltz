#!/usr/bin/env python3
"""Does keyed noise actually COUPLE a given pair of records? Check, do not assume.

Keyed noise gives two records identical noise on every atom whose
(chain, residue index, atom name) triple they share. Whether that is most of the
complex or almost none of it is a property of the DEPOSITS -- if two members of a
family were deposited with different residue numbering, a different number of
resolved residues, or chains in a different order, the triples do not line up and
the "coupled" run is silently no more coupled than an unkeyed one.

That is a silent failure of exactly the kind this project keeps paying for, so it
is checked here, offline, before any GPU time is spent, and the number is
reported per pair rather than assumed.

Reads data/processed/structures/<rid>.npz -- the same arrays the featurizer reads,
so the triples computed here are the triples the sampler will key on. Chain roles
come from data/chain_selection.json where available, which the correspondence
audit established is authoritative (0 mismatches against the heuristic over 1084
records); the role is reported but NOT used to filter, because the coupling
question is about every atom in the batch.

Usage:
    python3 -I scripts/check_pair_coupling.py                # the phosbench pairs
    python3 -I scripts/check_pair_coupling.py 7ciq 7dyn      # one pair
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import keyed_noise as kn  # noqa: E402

STRUCT = os.path.join("data", "processed", "structures")

# The 11 paired structures of reports/RESULT_the_benchmark.md, in the order that
# report prints them: least state-sensitive first. `d_xtal` is that report's
# measured peptide Calpha change, carried here so the controls are visible as
# controls rather than as "other pairs".
PAIRS = [
    ("7rzd", "7rzj", 0.084, "control: no rearrangement"),
    ("5iek", "5ieh", 0.113, "control: no rearrangement"),
    ("7s7e", "7s7f", 0.143, "control: no rearrangement"),
    ("3fqw", "3fqx", 0.145, "control: no rearrangement"),
    ("7s8f", "7s8a", 0.290, "control: at the crystal-form floor"),
    ("4no5", "4no3", 0.504, "borderline"),
    ("3fqt", "3fqu", 0.755, "marginal"),
    ("4nny", "4nnx", 1.698, "RESPONSIVE"),
    ("7ciq", "7cir", 1.843, "RESPONSIVE"),
    ("7ciq", "7dyn", 2.314, "RESPONSIVE (the target)"),
    ("4no0", "4no2", 2.540, "RESPONSIVE (largest)"),
]


def decode_name(raw) -> str:
    """Atom and residue names are char-code arrays (ord(c) - 32), not strings.

    Read as strings they silently yield an empty atom set -- the decoder note in
    RESULT_the_benchmark.md exists because this has cost time twice.
    """
    if isinstance(raw, (bytes, np.bytes_)):
        return raw.decode().strip()
    if isinstance(raw, str):
        return raw.strip()
    arr = np.asarray(raw).ravel()
    return "".join(chr(int(c) + 32) for c in arr if int(c) != 0).strip()


def triples(rid: str):
    """Return (list of (asym_id, res_idx, atom_name), present_mask, roles)."""
    p = os.path.join(STRUCT, f"{rid}.npz")
    if not os.path.exists(p):
        return None
    d = np.load(p, allow_pickle=True)
    chains, residues, atoms = d["chains"], d["residues"], d["atoms"]
    mask = d["mask"] if "mask" in d.files else np.ones(len(chains), dtype=bool)

    raw_asym, raw_resi, names, present, roles = [], [], [], [], {}
    for ci in range(len(chains)):
        ch = chains[ci]
        if not bool(mask[ci]):
            continue  # a masked chain never reaches the tokenizer
        asym = int(ch["asym_id"])
        roles[asym] = decode_name(ch["name"])
        r0, rn = int(ch["res_idx"]), int(ch["res_num"])
        for ri in range(r0, r0 + rn):
            res = residues[ri]
            a0, an = int(res["atom_idx"]), int(res["atom_num"])
            for ai in range(a0, a0 + an):
                raw_asym.append(asym)
                raw_resi.append(int(res["res_idx"]))
                names.append(decode_name(atoms[ai]["name"]))
                present.append(bool(atoms[ai]["is_present"]))

    # Canonicalise exactly as the sampler does, so the triples reported here are
    # the triples it will key on -- not a parallel reimplementation. Keying on
    # the raw indices is what coupled 7rzd/7rzj at only 0.729.
    rank, rel = kn.canonicalize_chain_ids(
        np.array(raw_asym, dtype=np.int64), np.array(raw_resi, dtype=np.int64)
    )
    out = [(int(rank[i]), int(rel[i]), names[i]) for i in range(len(names))]
    return out, np.array(present, dtype=bool), roles


def main() -> int:
    if not os.path.isdir(STRUCT):
        print(f"!! {STRUCT} not found; run from the repo root")
        return 1

    sel = {}
    selp = os.path.join("data", "chain_selection.json")
    if os.path.exists(selp):
        try:
            sel = json.load(open(selp))
        except Exception:
            sel = {}

    pairs = PAIRS
    if len(sys.argv) == 3:
        pairs = [(sys.argv[1], sys.argv[2], float("nan"), "ad hoc")]

    print("=" * 86)
    print("pair coupling under atom-identity-keyed noise")
    print("  key          : (chain ordinal among KEPT chains, residue index from that")
    print("                 chain's start, atom name) -- canonicalised exactly as the")
    print("                 sampler does, via keyed_noise.canonicalize_chain_ids")
    print("  'shared'     : atoms whose key exists in BOTH records -> identical noise")
    print("  'A only'     : atoms unique to A (for a phospho pair, expect ~4 per site in B)")
    print("  pass         : shared is nearly all of the smaller record, and the")
    print("                 unshared atoms are the modification, not the receptor")
    print("=" * 86)
    print(f"{'pair':<13} {'d_xtal':>6}  {'|A|':>5} {'|B|':>5} {'shared':>6} {'A only':>6} "
          f"{'B only':>6} {'cover':>6}  note")

    bad = []
    for a, b, dx, note in pairs:
        ta, tb = triples(a), triples(b)
        if ta is None or tb is None:
            missing = a if ta is None else b
            print(f"{a}/{b:<7} {dx:>6}  -- npz absent for {missing}")
            continue
        ka, kb = set(ta[0]), set(tb[0])
        if len(ka) != len(ta[0]) or len(kb) != len(tb[0]):
            # Duplicate triples inside ONE record would make its own keys collide,
            # which keyed_noise refuses at runtime. Surface it here instead.
            print(f"{a}/{b:<7} {dx:>6}  !! duplicate keys within a record "
                  f"(A {len(ta[0])-len(ka)}, B {len(tb[0])-len(kb)})")
            bad.append((a, b, "duplicate keys"))
            continue
        shared = ka & kb
        cover = len(shared) / max(1, min(len(ka), len(kb)))
        flag = "" if cover >= 0.95 else "  <-- NOT COUPLED"
        if cover < 0.95:
            bad.append((a, b, f"cover {cover:.3f}"))
        print(f"{a}/{b:<7} {dx:>6.3f}  {len(ka):>5} {len(kb):>5} {len(shared):>6} "
              f"{len(ka-kb):>6} {len(kb-ka):>6} {cover:>6.3f}  {note}{flag}")

        # What are the unshared atoms? For a clean phospho pair they should be
        # the phosphate and nothing else. Naming them is the difference between
        # "4 atoms differ" and "4 atoms differ AND they are the right 4".
        only_b = sorted(kb - ka)
        if only_b and len(only_b) <= 14:
            desc = ", ".join(f"{c}:{r}:{n}" for c, r, n in only_b)
            print(f"{'':<13} {'':>6}  B-only atoms: {desc}")
        only_a = sorted(ka - kb)
        if only_a and len(only_a) <= 14:
            desc = ", ".join(f"{c}:{r}:{n}" for c, r, n in only_a)
            print(f"{'':<13} {'':>6}  A-only atoms: {desc}")

        # And the keys must be collision-free as the sampler will build them,
        # which is a different question from being distinct as python tuples.
        for rid, t in ((a, ta), (b, tb)):
            asym = np.array([x[0] for x in t[0]], dtype=np.int64)
            resi = np.array([x[1] for x in t[0]], dtype=np.int64)
            width = max(len(x[2]) for x in t[0]) or 1
            chars = np.array(
                [[ord(ch) - 32 for ch in x[2].ljust(width)[:width]] for x in t[0]],
                dtype=np.int64,
            )
            try:
                kn.assert_keys_unique(kn.atom_keys_from_ids(asym, resi, chars), context=rid)
            except ValueError as exc:
                print(f"{'':<13} {'':>6}  !! {exc}")
                bad.append((a, b, f"hash collision in {rid}"))

    print()
    if bad:
        print("NOT USABLE AS COUPLED PAIRS:")
        for a, b, why in bad:
            print(f"  {a}/{b}: {why}")
        print("A pair that does not couple must be aligned before it is scored, or")
        print("dropped. Scoring it anyway measures the chemistry plus a fresh noise")
        print("field, which is the confound keyed noise exists to remove.")
    else:
        print("every pair couples: the keyed field is shared across each pair")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
