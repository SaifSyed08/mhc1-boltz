import sys
import numpy as np
sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP
from openmm_minimize import build_metadata
from mechanism_clash_test import (load_true, get_phospho_local_geom, transplant_onto,
                                   P4_RES, P6_RES)
import json

cir = load_true("7cir")
dyn = load_true("7dyn")

p4_resnum_cir = cir["pos_to_resnum"][P4_RES]
p6_resnum_cir = cir["pos_to_resnum"][P6_RES]
p4_resnum_dyn = dyn["pos_to_resnum"][P4_RES]
p6_resnum_dyn = dyn["pos_to_resnum"][P6_RES]

cir_p4_geom = get_phospho_local_geom(cir, p4_resnum_cir)
cir_hyp_p6 = transplant_onto(cir, p6_resnum_cir, cir_p4_geom)  # clashing hypothetical

nti_dyn = dyn["name_to_idx"]
coords_dyn = dyn["coords"]
dyn_real_p6 = {name: coords_dyn[nti_dyn[(p6_resnum_dyn, name)]] for name in ("P", "O1P", "O2P", "O3P")}

# peptide backbone CA trace for both structures (positions 1-10)
def pep_ca_trace(st):
    out = []
    for pos in range(1, 11):
        resnum = st["pos_to_resnum"].get(pos)
        if resnum is None:
            out.append(None)
            continue
        key = (resnum, "CA")
        if key in st["name_to_idx"]:
            out.append(st["coords"][st["name_to_idx"][key]].tolist())
        else:
            out.append(None)
    return out

cir_trace = pep_ca_trace(cir)
dyn_trace = pep_ca_trace(dyn)

# nearby groove heavy atoms (chain 0) within 8 A of the hypothetical P6 phosphate (7CIR)
def nearby_groove(st, center, radius, chain_id=0):
    coords = st["coords"]
    reschain = st["reschain_dump"]
    resolved = st["resolved_dump"]
    an = st["an_dump"]
    resn = st["resname_dump"]
    resnum = st["resnum_dump"]
    mask = (reschain == chain_id) & resolved
    idx = np.where(mask)[0]
    out = []
    for i in idx:
        d = float(np.linalg.norm(coords[i] - center))
        if d <= radius:
            out.append({"coord": coords[i].tolist(), "resname": resn[i], "resnum": int(resnum[i]),
                        "atom": an[i], "dist": d})
    return out

p_center = cir_hyp_p6["P"]
nearby_cir = nearby_groove(cir, p_center, 7.0, chain_id=0)

p_center_dyn = dyn_real_p6["P"]
nearby_dyn = nearby_groove(dyn, p_center_dyn, 7.0, chain_id=0)

out = {
    "cir_hyp_p6": {k: v.tolist() for k, v in cir_hyp_p6.items()},
    "dyn_real_p6": {k: v.tolist() for k, v in dyn_real_p6.items()},
    "cir_pep_trace": cir_trace,
    "dyn_pep_trace": dyn_trace,
    "nearby_groove_cir": nearby_cir,
    "nearby_groove_dyn": nearby_dyn,
    "p6_resnum_cir": int(p6_resnum_cir),
    "p6_resnum_dyn": int(p6_resnum_dyn),
}
with open("/tmp/clash_geom.json", "w") as f:
    json.dump(out, f)
print("groove near cir:", len(nearby_cir), "groove near dyn:", len(nearby_dyn))
print("closest in cir:", min(nearby_cir, key=lambda r: r["dist"]) if nearby_cir else None)
