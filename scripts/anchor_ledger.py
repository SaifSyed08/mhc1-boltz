#!/usr/bin/env python3
"""Truth-free register detection for peptide-MHC class I: the anchor H-bond ledger.

THE PROBLEM THIS ADDRESSES
--------------------------
A register error -- the peptide seated one position along the groove -- is the
failure mode nothing in this project can currently detect without the answer.
Model confidence is useless for it (within-record Spearman -0.084 for
predicted lDDT, +0.072 for groove RMSD). Buried surface area is useless for a
stateable reason: a shifted peptide is still inside the groove, so it buries
the same surface. We measured that directly -- 8d5q sample2 sits at 2.32 A,
3.2x its siblings, and has the HIGHEST buried fraction and the MOST contacts
of the three (RESULT_interface_rerank.md). Every GLOBAL interface score fails
the same way by construction: ipTM, pDockQ, VoroMQA, GNN rescorers. Do not
spend time on them.

WHAT A REGISTER SHIFT CANNOT HIDE
---------------------------------
Class I MHC clamps the peptide by its TERMINI, not by its middle, through a
hydrogen-bond network that is conserved across alleles:

  A pocket, to the peptide's N-terminal amine:  Tyr7, Tyr59, Tyr171
                      to the P1 carbonyl O:     Tyr159
                      to the N-terminal amine:  Glu63 (direct or water-mediated)
  F pocket, to the C-terminal carboxylate:      Tyr84, Thr143, Lys146

These contacts are position-locked to the peptide's ENDS. Shift the peptide
one residue and the termini move ~3.5 A along the groove axis, so the ledger
breaks even though burial, fold and every global score are unchanged. That is
exactly the complement of the BSA failure, and the reason to expect it to work
where BSA did not.

So: count how many of the canonical donor-acceptor pairs are satisfied. No
ground truth, no deposit, no model internals -- only output coordinates.

Prior art, and what is new: Nerli & Sgourakis pick the register using mean
peptide-core pLDDT and report rho = 0.55/0.42 against true peptide RMSD, i.e.
they use confidence, and only moderately well. The CORE Score (2026) shows
ensemble agreement beats confidence by AUC 0.866 vs 0.757 on small molecules
and states that extension to peptides "remains to be evaluated". A literature
sweep found no source using anchor-pocket H-bond occupancy as a reference-free
pMHC quality signal.

THE SELF-CHECK THAT MAKES THIS HONEST
-------------------------------------
The canonical positions are only meaningful if the heavy chain is numbered
canonically. So every position is verified to carry the residue it should
(Tyr7 really is a tyrosine, and so on) BEFORE any distance is measured, and a
structure whose numbering disagrees is reported as unusable rather than
scored. Without that, an offset numbering silently produces a low ledger score
for every pose and the signal would look real. This project has already been
bitten once by a numbering offset, in 7S79/7S7D.

Usage:
  python3 scripts/anchor_ledger.py <structure.cif|.pdb> [...] \\
      [--mhc-chain A] [--peptide-chain C] [--cutoff 3.5]
"""
from __future__ import annotations

import argparse
import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from geometry_audit import read_cif_chains, read_pdb  # noqa: E402

# (heavy-chain position, expected residue, its atoms) -> peptide target.
# "NTERM" = the alpha-amino nitrogen of peptide residue 1.
# "CTERM" = the alpha-carboxyl oxygens of the last peptide residue.
# "P1_O"  = the backbone carbonyl oxygen of peptide residue 1.
# The last field says whether the position is CONSERVED across class I. This
# distinction is load-bearing and I got it wrong first time: position 63 is
# POLYMORPHIC (Glu in HLA-A*02, Asn in B*27 and others), so 5 of 10 deposits
# carry Asn63 and treating that as a numbering failure threw away half the
# calibration set. A mismatch at a conserved position means the numbering is
# offset and the structure is unusable; a mismatch at a polymorphic one means
# that pair does not apply here and leaves the DENOMINATOR, so alleles stay
# comparable. The five tyrosines are the ones that are genuinely invariant.
A_POCKET = [
    (7,   "TYR", ("OH",),        "NTERM", True),
    (59,  "TYR", ("OH",),        "NTERM", True),
    (171, "TYR", ("OH",),        "NTERM", True),
    (159, "TYR", ("OH",),        "P1_O",  True),
    (63,  "GLU", ("OE1", "OE2"), "NTERM", False),
]
F_POCKET = [
    (84,  "TYR", ("OH",),        "CTERM", True),
    (143, "THR", ("OG1",),       "CTERM", False),
    (146, "LYS", ("NZ",),        "CTERM", False),
]
LEDGER = A_POCKET + F_POCKET


# CALIBRATED ON 9 DEPOSITED CRYSTALS (the epr validation truth set, chains
# A1/C1, 2026-12-10). Per pair: observed median, min, max in Angstrom.
#
# The calibration changed the method. A binary "is this an H-bond" count was
# the wrong instrument, because three of the eight pairs are NOT direct bonds
# in crystals and never reach 3.5 A:
#
#   TYR59->NTERM   0/9 within 3.5, median 4.36, range 4.20-4.73
#   GLU63->NTERM   0/4 within 3.5, median 4.96, range 4.62-5.19
#   LYS146->CTERM  2/9 within 3.5, median 4.65, range 2.74-6.40
#
# Tyr59 and Glu63 bridge the peptide's N-terminal amine THROUGH AN ORDERED
# WATER, so a water-free predicted structure cannot satisfy them and scoring
# them as broken penalises every pose equally -- no signal, just a lower
# ceiling. Counting H-bonds would have thrown that away.
#
# But Tyr59's range is only 0.53 A wide across nine independent crystals.
# That is not noise, it is a POSITION with a reproducible value, and it is
# informative for exactly the same reason the direct bonds are. So the right
# instrument is an ENVELOPE: does each distance land where crystals put it?
# A register shift moves the peptide's termini ~3.5 A along the groove axis,
# which leaves every one of the eight envelopes at once -- including Tyr59's.
#
# LYS146 is the one pair to distrust: 2.74-6.40 A is genuinely variable and
# carries little information. It is kept, with a wide envelope, and flagged.
REFERENCE = {
    ("TYR", 159): (2.63, 2.51, 2.69),
    ("THR", 143): (2.78, 2.63, 4.72),
    ("TYR", 171): (2.79, 2.69, 3.03),
    ("TYR", 84):  (2.92, 2.50, 3.40),
    ("TYR", 7):   (2.97, 2.81, 3.09),
    ("TYR", 59):  (4.36, 4.20, 4.73),
    ("GLU", 63):  (4.96, 4.62, 5.19),
    ("LYS", 146): (4.65, 2.74, 6.40),
}
# How far outside the observed [min, max] a distance may fall and still count
# as inside the envelope. Deposits are a 9-structure sample, so the true
# spread is wider than observed; 0.75 A is deliberately generous, so that
# leaving the envelope means something.
ENVELOPE_SLACK = 0.75
N_CALIBRATION = 9


def in_envelope(expect: str, pos: int, d: float) -> bool:
    ref = REFERENCE.get((expect, pos))
    if ref is None:
        return False
    _med, lo, hi = ref
    return (lo - ENVELOPE_SLACK) <= d <= (hi + ENVELOPE_SLACK)


def dist(a, b) -> float:
    return math.sqrt(sum((p - q) ** 2 for p, q in zip(a, b)))


def load(path: pathlib.Path, mhc: str, pep: str):
    if path.suffix == ".cif":
        chains = read_cif_chains(path)
        return chains.get(mhc), chains.get(pep)
    return read_pdb(path, mhc), read_pdb(path, pep)


def peptide_targets(pep_res):
    """The three peptide anchor groups, by name, or None if absent."""
    out = {}
    first_num, first_name, first_at = pep_res[0]
    last_num, last_name, last_at = pep_res[-1]
    if "N" in first_at:
        out["NTERM"] = [first_at["N"]]
    if "O" in first_at:
        out["P1_O"] = [first_at["O"]]
    cterm = [last_at[a] for a in ("O", "OXT") if a in last_at]
    if cterm:
        out["CTERM"] = cterm
    return out


def score(path: pathlib.Path, mhc_chain: str, pep_chain: str, cutoff: float):
    mhc_res, pep_res = load(path, mhc_chain, pep_chain)
    if not mhc_res or not pep_res:
        return {"file": str(path), "error":
                f"missing chain (mhc={mhc_chain} pep={pep_chain})"}

    by_num = {num: (name, at) for num, name, at in mhc_res}
    targets = peptide_targets(pep_res)

    # Numbering self-check FIRST. A canonical position that does not carry the
    # canonical residue means this structure is not canonically numbered, and
    # every distance below would be measured against the wrong atom.
    wrong, inapplicable = [], []
    for pos, expect, _atoms, _tgt, conserved in LEDGER:
        got = by_num.get(pos, (None,))[0]
        if got == expect:
            continue
        if conserved:
            wrong.append(f"{pos}: expected {expect}, found {got or 'nothing'}")
        else:
            inapplicable.append(pos)
    if wrong:
        return {"file": str(path), "error":
                "heavy chain is not canonically numbered; "
                + "; ".join(wrong[:4]),
                "n_wrong": len(wrong)}

    satisfied, detail, applicable, in_env = 0, [], 0, 0
    for pos, expect, atoms, tgt, conserved in LEDGER:
        if pos in inapplicable:
            detail.append(f"{expect}{pos}->{tgt}: not applicable to this "
                          f"allele (found {by_num.get(pos,('nothing',))[0]})")
            continue
        applicable += 1
        name, at = by_num[pos]
        tgt_coords = targets.get(tgt)
        if not tgt_coords:
            detail.append(f"{expect}{pos}->{tgt}: target atom absent")
            continue
        best = None
        for a in atoms:
            if a not in at:
                continue
            for t in tgt_coords:
                d = dist(at[a], t)
                best = d if best is None or d < best else best
        if best is None:
            detail.append(f"{expect}{pos}->{tgt}: donor atom absent")
            continue
        ok = best <= cutoff
        satisfied += int(ok)
        env = in_envelope(expect, pos, best)
        in_env += int(env)
        ref = REFERENCE.get((expect, pos))
        refs = f"crystals {ref[1]:.2f}-{ref[2]:.2f}" if ref else "no reference"
        detail.append(f"{expect}{pos}->{tgt}: {best:.2f}  "
                      f"{'IN ' if env else 'OUT'} envelope  ({refs})")

    a_app = [x for x in A_POCKET if x[0] not in inapplicable]
    f_app = [x for x in F_POCKET if x[0] not in inapplicable]
    a_sat = sum(1 for (pos, e, atoms, tgt, c) in a_app
                if _pair_ok(by_num, targets, pos, atoms, tgt, cutoff))
    f_sat = sum(1 for (pos, e, atoms, tgt, c) in f_app
                if _pair_ok(by_num, targets, pos, atoms, tgt, cutoff))
    return {"file": str(path), "ledger": satisfied, "of": applicable,
            "envelope": in_env, "env_frac": in_env / applicable if applicable else 0.0,
            "a_pocket": a_sat, "a_of": len(a_app),
            "f_pocket": f_sat, "f_of": len(f_app), "detail": detail,
            "frac": satisfied / applicable if applicable else 0.0}


def _pair_ok(by_num, targets, pos, atoms, tgt, cutoff) -> bool:
    if pos not in by_num:
        return False
    at = by_num[pos][1]
    tc = targets.get(tgt)
    if not tc:
        return False
    for a in atoms:
        if a in at and any(dist(at[a], t) <= cutoff for t in tc):
            return True
    return False


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+", type=pathlib.Path)
    ap.add_argument("--mhc-chain", default="A")
    ap.add_argument("--peptide-chain", default="C")
    ap.add_argument("--cutoff", type=float, default=3.5,
                    help="hydrogen-bond donor-acceptor distance, Angstrom")
    ap.add_argument("--detail", action="store_true",
                    help="print every pair for every structure")
    a = ap.parse_args()

    rows, errors = [], []
    for f in a.files:
        r = score(f, a.mhc_chain, a.peptide_chain, a.cutoff)
        (errors if "error" in r else rows).append(r)

    if errors:
        print(f"!! {len(errors)} structure(s) could not be scored:")
        for e in errors[:6]:
            print(f"   {pathlib.Path(e['file']).name}: {e['error']}")
        if len(errors) > 6:
            print(f"   ... and {len(errors) - 6} more")
        print("   NOT scored -- an offset numbering would give every pose a "
              "low ledger and the signal would look real.\n")

    if rows:
        print(f"{'structure':<40}{'envelope':>10}{'Hbonds':>9}"
              f"{'A':>6}{'F':>6}")
        print("-" * 71)
        for r in sorted(rows, key=lambda x: x["env_frac"]):
            nm = pathlib.Path(r["file"]).parent.name or pathlib.Path(r["file"]).name
            print(f"{nm[:38]:<40}{r['envelope']}/{r['of']:<8}"
                  f"{r['ledger']}/{r['of']:<7}"
                  f"{r['a_pocket']}/{r['a_of']:<4}{r['f_pocket']}/{r['f_of']:<4}")
        ev = [r["env_frac"] for r in rows]
        hb = [r["frac"] for r in rows]
        print(f"\n n={len(ev)}  ENVELOPE mean {sum(ev)/len(ev):.3f} "
              f"min {min(ev):.3f} max {max(ev):.3f}"
              f"   (H-bond count mean {sum(hb)/len(hb):.3f})")
        print(f" envelope calibrated on n={N_CALIBRATION} deposited crystals, "
              f"slack {ENVELOPE_SLACK} A -- a value near 1.0 for crystals is "
              f"the calibration passing, not a result")
        if a.detail:
            for r in rows:
                print(f"\n{pathlib.Path(r['file']).name}")
                for d in r["detail"]:
                    print(f"   {d}")
    return 0 if rows else 1


if __name__ == "__main__":
    raise SystemExit(main())
