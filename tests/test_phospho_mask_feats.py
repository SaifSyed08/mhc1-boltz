#!/usr/bin/env python3
"""REAL-FEATURES PATH -- run on LS6, where $WORK/ct_feats lives.

REAL-FEATURES PATH. The synthetic tests prove the logic; this proves my assumptions
about Boltz's actual feature layout (dtypes, atom_to_token rank, char encoding). A wrong
assumption here would make the mask silently empty on real data and every synthetic test
would still pass."""
import sys, os, torch
sys.path.insert(0, "src")
import phospho_mask as PM
import os
FEATS=os.environ["WORK"]+"/ct_feats"
EXPECT={"7cir":1,"7dyn":2,"7ciq":0,"4nnx":1,"4nny":0,"3fqu":1,"3fqt":0,"7s8a":1,"7s8f":0,"7rzj":1}
print("%-8s%10s%12s%14s%14s%10s" % ("record","expect","atoms flagged","residues","token mask sum","verdict"))
bad=0
for rid,n_exp in EXPECT.items():
    p=f"{FEATS}/{rid}.pt"
    if not os.path.exists(p): print("%-8s  (no cache)"%rid); continue
    f=torch.load(p,map_location="cpu")
    am=PM.atom_phospho_mask(f); tm=PM.token_phospho_mask(f)
    # count distinct flagged residues
    a2t=f["atom_to_token"]; tok=a2t.argmax(-1) if a2t.dim()==3 else a2t
    asym=torch.gather(f["asym_id"],1,tok); resi=torch.gather(f["residue_index"],1,tok)
    res={(int(asym[0,i]),int(resi[0,i])) for i in range(am.shape[1]) if am[0,i]>0}
    ok = len(res)==n_exp
    bad += (not ok)
    print("%-8s%10d%14d%12d%14.0f%10s" % (rid,n_exp,int(am.sum()),len(res),float(tm.sum()),
          "ok" if ok else "MISMATCH"))
print()
print("atom_to_token rank =", f["atom_to_token"].dim(),
      "| ref_atom_name_chars dtype =", f["ref_atom_name_chars"].dtype)
print("FAILED" if bad else "every record's phosphosite count matches the deposit")
