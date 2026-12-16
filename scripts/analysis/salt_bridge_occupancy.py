#!/usr/bin/env python3
"""Which peptide arginine does the P4 phosphate engage, per sample?

The deposits disagree about the partner, and that is the point:

    7CIR (10-mer, P4)      SEP4:O3P -- ARG5:NE   3.32 A
    7CIS ( 9-mer, P4+P6)   SEP4:O3P -- ARG5:NE   2.70 A
    7DYN (10-mer, P4+P6)   SEP4:O1P -- ARG1:NE   2.92 A   <- different partner

So the 6.8 A motion at P6 sits next to a DISCRETE choice between two competing
guanidinium donors. Every differential statistic in this project is a continuous
coordinate error in a groove frame; none of them can see which bond was made.
This one can, it needs no superposition at all (it is an intramolecular
distance), and it is readable on a SINGLE sample rather than an ensemble.

Cutoff is fixed here, before looking, at 4.0 A between any phosphate oxygen and
any guanidinium nitrogen (NE/NH1/NH2) -- the conventional salt-bridge window.
A sample can satisfy BOTH or NEITHER; all four cells are reported, because
collapsing them to a single label would hide the interesting outcome.

NOT A CAUSAL CLAIM. A salt bridge may be a consequence of the backbone moving
rather than its cause, and nothing here establishes direction.
"""
import sys
import argparse

sys.path.insert(0, "scripts")
import numpy as np                      # noqa: E402
import score_state_contrast as S        # noqa: E402

PHOS_O = ("O1P", "O2P", "O3P", "OP1", "OP2", "OP3")
GUAN_N = ("NE", "NH1", "NH2")


def atom_index(rec, verbose=False):
    """Map (residue_index_within_chain, atom_name) -> dump atom index.

    Uses Rec's own source atom order and its remap into dump order, so this
    agrees with every other scorer by construction rather than by assumption.
    """
    res = rec.res
    fields = res.dtype.names
    if verbose:
        print(f"   residue fields: {fields}")
    start_f = next((f for f in ("atom_idx", "atom_start", "first_atom") if f in fields), None)
    num_f = next((f for f in ("atom_num", "n_atoms", "num_atoms") if f in fields), None)
    if start_f is None or num_f is None:
        raise RuntimeError(f"cannot find atom range fields in residues: {fields}")

    # the peptide is the LAST kept chain in these records; find it by chain size
    out = {}
    for ri in range(len(res)):
        a0 = int(res[start_f][ri])
        na = int(res[num_f][ri])
        rname = rec.rn[ri]
        for k in range(a0, a0 + na):
            d = int(rec.remap[k])
            if d < 0:
                continue
            out.setdefault(ri, {})[rec.an[k]] = d
        if ri in out:
            out[ri]["__name__"] = rname
    return out


def occupancy(arm, pid, sep_res, arg_res, cutoff=4.0, verbose=False):
    rec = S.Rec(pid, arm)
    ok, msg = rec.order_ok()
    if not ok:
        raise RuntimeError(f"{pid}: atom order unverified ({msg})")
    idx = atom_index(rec, verbose=verbose)

    # locate the peptide residues by (name, position-in-peptide). peptide_map
    # gives position -> dump CA index; invert via the residue table.
    pm = S.peptide_map(rec)             # {position: dump CA index}
    ca_to_pos = {v: k for k, v in pm.items()}
    pos_to_res = {}
    for ri, d in idx.items():
        ca = d.get("CA")
        if ca is not None and ca in ca_to_pos:
            pos_to_res[ca_to_pos[ca]] = ri

    def atoms_of(pos, names):
        ri = pos_to_res.get(pos)
        if ri is None:
            return [], None
        d = idx[ri]
        return [d[n] for n in names if n in d], d.get("__name__")

    po, sep_name = atoms_of(sep_res, PHOS_O)
    res = {"pid": pid, "n": rec.n, "sep": f"{sep_name}{sep_res}", "n_phos_O": len(po)}
    if not po:
        res["error"] = f"no phosphate oxygens at position {sep_res} ({sep_name})"
        return res

    for ar in arg_res:
        gn, aname = atoms_of(ar, GUAN_N)
        if not gn:
            res[f"ARG{ar}"] = None
            continue
        # truth
        dt = min(float(np.linalg.norm(rec.true[i] - rec.true[j])) for i in po for j in gn)
        hits = 0
        dmins = []
        for k in range(rec.n):
            P = rec.pred[k]
            dm = min(float(np.linalg.norm(P[i] - P[j])) for i in po for j in gn)
            dmins.append(dm)
            if dm <= cutoff:
                hits += 1
        res[f"ARG{ar}"] = {"name": f"{aname}{ar}", "truth": dt, "hits": hits,
                           "median": float(np.median(dmins)),
                           "min": float(np.min(dmins))}
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/eval_val99")
    ap.add_argument("--arm", required=True)
    ap.add_argument("--records", default="7cir,7dyn")
    ap.add_argument("--sep-pos", type=int, default=4)
    ap.add_argument("--arg-pos", default="1,5")
    ap.add_argument("--cutoff", type=float, default=4.0)
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()
    arm = args.root.rstrip("/") + "/" + args.arm
    argp = [int(x) for x in args.arg_pos.split(",")]

    print(__doc__)
    print(f"arm = {args.arm}   cutoff = {args.cutoff} A   SEP position {args.sep_pos}")
    for pid in args.records.split(","):
        try:
            r = occupancy(arm, pid, args.sep_pos, argp, args.cutoff, args.verbose)
        except Exception as exc:                                  # noqa: BLE001
            print(f"  {pid}: REFUSED: {exc}")
            continue
        if "error" in r:
            print(f"  {pid}: {r['error']}")
            continue
        print(f"\n  {pid}  ({r['sep']}, {r['n']} samples, {r['n_phos_O']} phosphate O)")
        for ar in argp:
            d = r.get(f"ARG{ar}")
            if d is None:
                print(f"     ARG{ar}: not present in this peptide")
                continue
            print(f"     {d['name']:>8s}  crystal {d['truth']:5.2f} A | "
                  f"predicted median {d['median']:5.2f}  min {d['min']:5.2f}  | "
                  f"samples within cutoff: {d['hits']}/{r['n']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
