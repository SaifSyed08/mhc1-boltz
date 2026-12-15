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
        # ARG 3 IS AN ARM DIRECTORY, NOT A DATA ROOT. read_truth builds a score_phosbench
        # Rec(rid, arm_dir), which needs the dump's atom set to pick the crystal's matching
        # atoms -- so the crystal calibration is read THROUGH an arm. Passing data/processed
        # here fails with a FileNotFoundError for .../structures/<rid>/coords.npz, which
        # looks like missing crystal data rather than a wrong argument.
        #   correct:  --truth 7cir,7dyn runs/eval_val99/bp_r2
        print("CALIBRATION on the crystal structures (a sane check fails ~none):")
        for rid in sys.argv[2].split(","):
            print(f"  {rid}: fails {sorted(fails(read_truth(rid, sys.argv[3]))) or 'none'}")
        return
    ids = sys.argv[1].split(",")
    print(f"{'arm':<12}{'samples':>8}{'bond fail':>10}  per-bond share of samples failing")
    print("  'bond fail' excludes samples that merely have no modified residue; those are "
          "reported in brackets.")
    for arm in sys.argv[2:]:
        n = bad = unread = 0
        missing = []
        cnt = {}
        for rid in ids:
            # PROBE FIRST. An absent record used to fall into the `except Exception` branch
            # fifty times over and be recorded as fifty UNREADABLE samples: that inflated the
            # denominator by 50 per missing record AND reported a 100% bond-failure rate that
            # was really a missing file. A record that is not there is named, not counted.
            try:
                read_dump(rid, arm, 0)
            except IndexError:
                missing.append(f"{rid}(no samples)")
                continue
            except Exception as e:
                missing.append(f"{rid}({type(e).__name__})")
                continue
            for k in range(50):
                try:
                    st = read_dump(rid, arm, k)
                    f = fails(st)
                except IndexError:
                    break
                except Exception:
                    f = {"UNREADABLE"}
                    unread += 1
                n += 1
                # "fail any" counts BOND failures only. A sample whose only entry is
                # NO_MODIFIED_RESIDUE has no phosphosite to measure, which is the correct
                # state for an unmodified record and must not enter the failure rate.
                bad += bool(f - {"NO_MODIFIED_RESIDUE"})
                for b in f:
                    cnt[b] = cnt.get(b, 0) + 1
        d = max(n, 1)
        # NO_MODIFIED_RESIDUE IS NOT A BOND FAILURE for a record that has no phosphosite.
        # Counting it as one made this tool report "fail any 61%" on a pair whose actual
        # bond-failure rate was 11%: the other 50% was 7ciq, the UNMODIFIED member, correctly
        # reporting that it has nothing to measure. Read as a chemistry gate that is a false
        # alarm on half the samples. It is now reported on its own, outside the rate.
        nomod = cnt.pop("NO_MODIFIED_RESIDUE", 0)
        line = (f"{Path(arm).name:<12}{n:>8}{bad / d:>10.0%}  " +
                " ".join(f"{b} {c / d:.0%}" for b, c in sorted(cnt.items(),
                                                               key=lambda t: -t[1])))
        if nomod:
            line += (f"  [{nomod}/{n} samples have NO modified residue -- correct for an "
                     f"unmodified record, NOT a bond failure]")
        if unread:
            line += f"  !! {unread}/{n} samples UNREADABLE and counted in the denominator"
        if missing:
            line += f"  !! absent, NOT counted: {','.join(missing)}"
        if n == 0:
            line = (f"{Path(arm).name:<12}{0:>8}{'n/a':>10}  !! NOTHING READ for this arm; "
                    f"the 0% above is not a pass. absent: {','.join(missing) or 'unknown'}")
        print(line)


if __name__ == "__main__":
    main()
