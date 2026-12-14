#!/usr/bin/env python3
"""Intra-residue bond check at MODIFIED residues (those with a phosphate P atom), added after the
adversarial audit showed the C-N / O-P gate passes samples whose phospho-residue backbone is
stretched (N-CA out of range in 189/250 p2cn samples vs 57 unguided).

Bands (generous, A): N-CA 1.30-1.65, CA-C 1.30-1.70, CA-CB 1.30-1.80, CB-OG|OG1|OH 1.20-1.80,
OG-P 1.30-1.80 (O-P to the phosphate oxygens: P-O1P/O2P/O3P 1.30-1.80). A sample FAILS if any
checked bond at any modified residue is out of band, a modified residue lacks an atom, or any
coordinate is non-finite. Unreadable samples are COUNTED as failures (not skipped).

    python3 scripts/check_residue_bonds.py <ids,comma> <arm_dir> [<arm_dir> ...]
Also prints the share of samples failing each bond, and the same on the crystals (--truth first).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_chem_validity import read_dump  # noqa: E402

BANDS = {"N-CA": (1.30, 1.65), "CA-C": (1.30, 1.70), "CA-CB": (1.30, 1.80), "CB-OG": (1.20, 1.80),
         "OG-P": (1.30, 1.80), "P-O1P": (1.30, 1.80), "P-O2P": (1.30, 1.80), "P-O3P": (1.30, 1.80)}
OXY = ("OG", "OG1", "OH")


def fails(st):
    """set of failing bond names over all modified residues; 'MISSING' if an atom is absent."""
    out = set()
    seen = False
    for ch, rs in st.items():
        for rn, at in rs.items():
            if "P" not in at:
                continue
            seen = True
            ox = next((o for o in OXY if o in at), None)
            if ox is None or not all(k in at for k in ("N", "CA", "C", "CB")):
                out.add("MISSING")
                continue
            pairs = {"N-CA": ("N", "CA"), "CA-C": ("CA", "C"), "CA-CB": ("CA", "CB"), "CB-OG": ("CB", ox),
                     "OG-P": (ox, "P")}
            for o in ("O1P", "O2P", "O3P"):
                if o in at:
                    pairs["P-" + o] = ("P", o)
            for name, (a, b) in pairs.items():
                d = float(np.linalg.norm(at[a] - at[b]))
                lo, hi = BANDS[name]
                if not np.isfinite(d) or not lo <= d <= hi:
                    out.add(name)
    if not seen:
        out.add("NO_MODIFIED_RESIDUE")
    return out


def main():
    if sys.argv[1] == "--truth":
        from check_backbone_geometry import read_truth
        print("CALIBRATION on the crystal structures (a sane check fails ~none):")
        for rid in sys.argv[2].split(","):
            print(f"  {rid}: fails {sorted(fails(read_truth(rid, sys.argv[3]))) or 'none'}")
        return
    ids = sys.argv[1].split(",")
    print(f"{'arm':<12}{'samples':>8}{'fail any':>10}  per-bond share of samples failing")
    for arm in sys.argv[2:]:
        n = bad = 0
        cnt = {}
        for rid in ids:
            for k in range(50):
                try:
                    st = read_dump(rid, arm, k)
                    f = fails(st)
                except IndexError:
                    break
                except Exception:
                    f = {"UNREADABLE"}
                n += 1
                bad += bool(f)
                for b in f:
                    cnt[b] = cnt.get(b, 0) + 1
        print(f"{Path(arm).name:<12}{n:>8}{bad / max(n, 1):>10.0%}  " +
              " ".join(f"{b} {c / n:.0%}" for b, c in sorted(cnt.items(), key=lambda t: -t[1])))


if __name__ == "__main__":
    main()
