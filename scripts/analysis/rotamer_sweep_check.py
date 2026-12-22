#!/usr/bin/env python3
"""Independent re-check of the audit's rotamer-sweep claim: does ANY rotation of the
transplanted phosphate around the OG-P axis clear the clash? Rotate O1P/O2P/O3P around
the P-OG bond axis in the local frame (P's position is fixed by the OG-P bond length/
direction, which is rigid; only the oxygens' azimuthal angle around that axis is free),
sweep 0-360 deg, report the best (max min-distance) orientation found."""
import sys
import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402
from mechanism_clash_test import (  # noqa: E402
    load_true, local_frame, to_local, to_global, get_phospho_local_geom,
    P4_RES, P6_RES,
)

def sweep(st, target_resnum, donor_geom):
    """Rotate donor_geom's O1P/O2P/O3P around the local x-axis (OG->P direction) by
    angle theta, 0-360 in 2-degree steps; P itself doesn't rotate (it's on the axis).
    Returns the best (largest min-distance) orientation."""
    nti = st["name_to_idx"]
    ca = st["coords"][nti[(target_resnum, "CA")]]
    cb = st["coords"][nti[(target_resnum, "CB")]]
    og = st["coords"][nti[(target_resnum, "OG")]]
    origin, xax, yax, zax = local_frame(ca, cb, og)

    p_local = donor_geom["P"]
    px = p_local[0]  # component along the OG-P axis; the P atom's own position doesn't change under rotation about that axis

    resnum_dump = st["resnum_dump"]
    other_mask = resnum_dump != target_resnum
    other_coords = st["coords"][other_mask]

    best = (-1.0, None)
    for deg in range(0, 360, 2):
        th = np.radians(deg)
        c, s = np.cos(th), np.sin(th)
        new_atoms_local = {"P": p_local}
        for name in ("O1P", "O2P", "O3P"):
            v = donor_geom[name]
            # rotate the (y,z) components about the x-axis by angle th
            y2 = v[1] * c - v[2] * s
            z2 = v[1] * s + v[2] * c
            new_atoms_local[name] = np.array([v[0], y2, z2])
        new_atoms_global = {n: to_global(v, origin, xax, yax, zax) for n, v in new_atoms_local.items()}
        dmins = []
        for pos in new_atoms_global.values():
            d = np.linalg.norm(other_coords - pos, axis=1)
            dmins.append(d.min())
        worst_of_group = min(dmins)  # the tightest contact at this orientation
        if worst_of_group > best[0]:
            best = (worst_of_group, deg)
    return best


cir = load_true("7cir")
# need 7ciq from an arm that actually has it (per audit finding)
import mechanism_clash_test as M
M.ARM = "runs/eval_val99/pb_off"
ciq = load_true("7ciq")

p4_resnum_cir = cir["pos_to_resnum"][P4_RES]
p6_resnum_cir = cir["pos_to_resnum"][P6_RES]
p6_resnum_ciq = ciq["pos_to_resnum"][P6_RES]

cir_p4_geom = get_phospho_local_geom(cir, p4_resnum_cir)

best_cir = sweep(cir, p6_resnum_cir, cir_p4_geom)
best_ciq = sweep(ciq, p6_resnum_ciq, cir_p4_geom)

print(f"7CIR: best achievable min-distance over full 360deg oxygen sweep = {best_cir[0]:.3f} A at {best_cir[1]} deg")
print(f"7CIQ: best achievable min-distance over full 360deg oxygen sweep = {best_ciq[0]:.3f} A at {best_ciq[1]} deg")
