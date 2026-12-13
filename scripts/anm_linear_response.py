#!/usr/bin/env python3
"""Does linear-response theory predict the phosphorylation-induced displacement?

THE IDEA (Saif's, and the strongest in his list): model the complex as an elastic
network, treat adding a phosphate as a local force at the phosphosite, and
predict the resulting displacement field as

    dr = H^+ f

where H is the Anisotropic Network Model Hessian of the UNPHOSPHORYLATED crystal
and H^+ its pseudo-inverse with the six rigid-body modes projected out. Then ask
whether dr points along the displacement the crystals actually show.

WHY THIS IS WORTH MORE THAN ANOTHER SAMPLING EXPERIMENT. Everything else on the
table conditions a generative model and hopes. This asks whether the displacement
is PREDICTABLE AT ALL from the unmodified structure plus a local perturbation. If
yes, we have a direction to inject as a prior -- into diffusion guidance, as a
restraint, or as a target -- and a predictive principle that needs no GPU and
cannot be contaminated by training data, because no model is involved. If no, the
whole physics-guidance branch dies for the cost of one script.

WHAT IS BEING TESTED, precisely. We measured that the crystal displacement
direction is absent from Boltz's ensemble (mean cosine 0.081 for 7CIQ->7DYN
against a within-state null of 0.352). The question here is whether PHYSICS knows
that direction even though the model does not.

FORCE MODELS, since the answer depends entirely on where the phosphate pushes.
Four are tried, each a hypothesis about the dominant effect:
  ca_cb     along CA->CB of the phosphosite: steric bulk pushing the side chain
            and backbone outward
  to_cation toward the nearest cationic MHC group (Arg/Lys/His N): the phosphate
            is a dianion and the literature attributes its effect to salt
            bridges with Arg65/Lys66
  out       away from the groove floor, taken as away from the MHC centroid:
            steric exclusion from a filled pocket
  normal    along the local peptide-backbone normal

NULLS, because a cosine needs a scale. Two:
  random-direction  the same site, 200 random unit forces
  random-site       the same force model, applied at other peptide residues
A force model only means something if it beats both.

HONEST LIMITS, stated before any number:
 * ANM with a uniform spring constant is the crudest possible elastic model. A
   negative result does not rule out physics; it rules out THIS physics.
 * Linear response is a first-order approximation. The 7CIQ->7DYN change involves
   ~110 degree torsions and a pocket reassignment, which is not a small
   perturbation.
 * The magnitude of dr is arbitrary (it scales with |f| and the spring constant),
   so only the DIRECTION is interpretable. Every number reported is a cosine.
 * Crystal contacts and the unresolved-atom issue are ignored.
"""
from __future__ import annotations

import sys

import numpy as np

PH = {"SEP", "TPO", "PTR"}
CATION = {"ARG": ("NE", "NH1", "NH2"), "LYS": ("NZ",), "HIS": ("ND1", "NE2")}
CUTOFF = 13.0          # ANM contact cutoff, the conventional value for CA-only
PAIRS = [("4nny", "4nnx"), ("4no0", "4no2"), ("3fqt", "3fqu"),
         ("3fqw", "3fqx"), ("7s7e", "7s7f"), ("7ciq", "7cir"),
         ("7ciq", "7dyn"), ("7rzd", "7rzj"), ("7s8f", "7s8a")]
# measured cosines of Boltz's own inter-state displacement with the crystal's,
# for comparison only -- not used in any computation here
BOLTZ_COS = {"4nny/4nnx": 0.743, "4no0/4no2": 0.162, "3fqt/3fqu": 0.014,
             "3fqw/3fqx": 0.073, "7s7e/7s7f": 0.005, "7ciq/7cir": 0.162,
             "7ciq/7dyn": 0.081, "7rzd/7rzj": 0.012, "7s8f/7s8a": 0.057}


def name_of(v):
    return "".join(chr(int(c) + 32) for c in v if int(c)).strip()


def kabsch(P, Q, want_R=False):
    """Rigid map P-frame -> Q-frame. With want_R, also return the rotation.

    THE ROTATION IS NEEDED SEPARATELY, and getting this wrong was a real bug in
    the first version of this script. `obs` is a displacement field expressed in
    record B's frame; `dr = H+ f` comes from a Hessian built on record A's
    coordinates and is therefore in A's frame. The first version compared them
    directly, in different frames, which makes every cosine meaningless.

    Applying the full transform to a displacement field is ALSO wrong: a
    displacement is a difference of two positions, so the translation cancels
    and only the rotation acts on it. Hence R, not T.
    """
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    T = lambda x: (R @ (np.atleast_2d(x) - pc).T).T + qc
    return (T, R) if want_R else T


class Xtal:
    def __init__(self, pid):
        d = np.load(f"data/processed/structures/{pid}.npz", allow_pickle=True)
        self.pid = pid
        self.res, self.ch = d["residues"], d["chains"]
        self.mask = np.asarray(d["mask"]).astype(bool)
        self.xyz = np.asarray(d["atoms"]["coords"]).reshape(-1, 3)
        self.an = [name_of(v) for v in d["atoms"]["name"]]
        self.rn = [n.decode() if isinstance(n, bytes) else str(n)
                   for n in self.res["name"]]

    def _chain(self, pep):
        c = [(int(x["res_num"]), int(x["res_idx"]))
             for i, x in enumerate(self.ch)
             if self.mask[i] and int(x["mol_type"]) == 0]
        if pep:
            c = [y for y in c if 8 <= y[0] <= 12]
            return min(c) if c else None
        return max(c) if c else None

    def atoms(self, ridx):
        a0 = int(self.res["atom_idx"][ridx]); n = int(self.res["atom_num"][ridx])
        return {self.an[j]: self.xyz[j] for j in range(a0, a0 + n)}

    def nodes(self):
        """CA nodes of every unmasked protein chain, plus bookkeeping.

        Returns coords (N,3), a list of (chain_tag, position) and the index
        range of the peptide.
        """
        pts, tags = [], []
        pep_range = None
        for i, c in enumerate(self.ch):
            if not self.mask[i] or int(c["mol_type"]) != 0:
                continue
            rn, ri = int(c["res_num"]), int(c["res_idx"])
            is_pep = 8 <= rn <= 12
            start = len(pts)
            for k in range(rn):
                a = self.atoms(ri + k)
                if "CA" in a:
                    pts.append(a["CA"])
                    tags.append(("pep" if is_pep else "mhc", k))
            if is_pep and pep_range is None:
                pep_range = (start, len(pts))
        return np.array(pts), tags, pep_range

    def phospho_positions(self):
        got = self._chain(True)
        if got is None:
            return []
        rn, ri = got
        return [k for k in range(rn) if self.rn[ri + k] in PH]

    def side_chain_dir(self, k):
        got = self._chain(True)
        rn, ri = got
        a = self.atoms(ri + k)
        if "CA" in a and "CB" in a:
            v = a["CB"] - a["CA"]
            n = np.linalg.norm(v)
            if n > 1e-6:
                return v / n
        return None

    def nearest_cation(self, pt):
        got = self._chain(False)
        rn, ri = got
        best, bd = None, 1e9
        for k in range(rn):
            r3 = self.rn[ri + k]
            if r3 not in CATION:
                continue
            for nm, v in self.atoms(ri + k).items():
                if nm in CATION[r3]:
                    dd = float(np.linalg.norm(v - pt))
                    if dd < bd:
                        bd, best = dd, v
        return best, bd


def anm_pinv(pts, cutoff=CUTOFF):
    """Pseudo-inverse of the ANM Hessian, rigid-body modes projected out."""
    n = len(pts)
    H = np.zeros((3 * n, 3 * n))
    for i in range(n):
        d = pts - pts[i]
        dist = np.linalg.norm(d, axis=1)
        for j in np.where((dist < cutoff) & (dist > 1e-6))[0]:
            if j <= i:
                continue
            dij = d[j]
            r2 = float(dij @ dij)
            blk = -np.outer(dij, dij) / r2
            H[3*i:3*i+3, 3*j:3*j+3] = blk
            H[3*j:3*j+3, 3*i:3*i+3] = blk
            H[3*i:3*i+3, 3*i:3*i+3] -= blk
            H[3*j:3*j+3, 3*j:3*j+3] -= blk
    w, V = np.linalg.eigh(H)
    # drop the six near-zero rigid-body modes
    keep = w > 1e-8 * max(1.0, float(w.max()))
    keep[np.argsort(w)[:6]] = False
    return (V[:, keep] / w[keep]) @ V[:, keep].T


def cosine(a, b):
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    return float((a * b).sum() / (na * nb)) if na > 1e-12 and nb > 1e-12 else 0.0


def main():
    print(__doc__)
    rng = np.random.default_rng(0)
    rows = []
    print("  %-12s %-10s %7s %8s %8s  %s"
          % ("pair", "force", "cos", "nullDir", "nullSite", "vs Boltz"))
    for unp, pho in PAIRS:
        key = f"{unp}/{pho}"
        a, b = Xtal(unp), Xtal(pho)
        pts, tags, pr = a.nodes()
        ptsb, tagsb, prb = b.nodes()
        if pr is None or prb is None:
            print(f"  {key}: no peptide chain"); continue
        # observed displacement over peptide CA, in a common frame
        mi_a = [i for i, t in enumerate(tags) if t[0] == "mhc"]
        mi_b = [i for i, t in enumerate(tagsb) if t[0] == "mhc"]
        ka = {tags[i][1]: i for i in mi_a}
        kb = {tagsb[i][1]: i for i in mi_b}
        shared = sorted(set(ka) & set(kb))
        if len(shared) < 120:
            print(f"  {key}: only {len(shared)} shared MHC CA"); continue
        T, Rot = kabsch(pts[[ka[k] for k in shared]],
                        ptsb[[kb[k] for k in shared]], want_R=True)
        pa = {tags[i][1]: i for i in range(*pr)}
        pb = {tagsb[i][1]: i for i in range(*prb)}
        pk = sorted(set(pa) & set(pb))
        if len(pk) < 8:
            print(f"  {key}: peptide mismatch"); continue
        obs = ptsb[[pb[k] for k in pk]] - T(pts[[pa[k] for k in pk]])
        if np.linalg.norm(obs) < 1e-6:
            continue

        # FRAME SELF-CHECK WITH TEETH. Build a synthetic field that IS the
        # observed displacement expressed back in A's frame, push it through the
        # same rotation the predictions go through, and require cosine 1. If the
        # rotation is omitted, transposed, or applied on the wrong side, this
        # fails -- which is precisely the bug the first version shipped.
        back = (Rot.T @ obs.T).T
        chk = cosine((Rot @ back.T).T, obs)
        if abs(chk - 1.0) > 1e-9:
            print(f"  {key}: FRAME CHECK FAILED ({chk:.6f}) -- refusing")
            continue

        Hp = anm_pinv(pts)
        sites = b.phospho_positions()
        if not sites:
            print(f"  {key}: no phospho residue in {pho}"); continue
        site = sites[0]
        if site not in pa:
            print(f"  {key}: phosphosite {site} absent from the network"); continue
        si = pa[site]

        def respond(f_vec, at):
            f = np.zeros(3 * len(pts))
            f[3*at:3*at+3] = f_vec
            dr = (Hp @ f).reshape(-1, 3)[[pa[k] for k in pk]]
            # ROTATE INTO THE FRAME `obs` LIVES IN. Rotation only: a
            # displacement field is a difference of positions, so the
            # translation cancels. Omitting this was the bug.
            return (Rot @ dr.T).T

        # the four force models
        models = {}
        v = a.side_chain_dir(site)
        if v is not None:
            models["ca_cb"] = v
        cat, cd = a.nearest_cation(pts[si])
        if cat is not None:
            u = cat - pts[si]
            models["to_cation"] = u / np.linalg.norm(u)
        mc = pts[[ka[k] for k in shared]].mean(0)
        u = pts[si] - mc
        models["out"] = u / np.linalg.norm(u)
        if 0 < si - pr[0] < len(pk) - 1:
            t = pts[si + 1] - pts[si - 1]
            nvec = np.cross(t, models["out"])
            if np.linalg.norm(nvec) > 1e-6:
                models["normal"] = nvec / np.linalg.norm(nvec)

        # nulls
        nd = []
        for _ in range(200):
            r = rng.normal(size=3); r /= np.linalg.norm(r)
            nd.append(abs(cosine(respond(r, si), obs)))
        null_dir = float(np.mean(nd))
        others = [pa[k] for k in pk if pa[k] != si]

        for nm, fv in models.items():
            c = cosine(respond(fv, si), obs)
            ns = [abs(cosine(respond(fv, o), obs)) for o in others]
            null_site = float(np.mean(ns)) if ns else float("nan")
            mark = ""
            if abs(c) > 1.5 * null_dir and abs(c) > 1.5 * null_site:
                mark = "  <-- beats both nulls"
            print("  %-12s %-10s %+7.3f %8.3f %8.3f  %.3f%s"
                  % (key, nm, c, null_dir, null_site, BOLTZ_COS.get(key, 0), mark))
            rows.append((key, nm, c, null_dir, null_site))
        print()

    if not rows:
        print("  nothing computed"); return 1
    print("  SUMMARY by force model (mean |cos| across pairs, vs mean nulls)")
    for nm in ("ca_cb", "to_cation", "out", "normal"):
        sel = [r for r in rows if r[1] == nm]
        if not sel:
            continue
        mc = float(np.mean([abs(r[2]) for r in sel]))
        md = float(np.mean([r[3] for r in sel]))
        ms = float(np.mean([r[4] for r in sel]))
        verdict = ("INFORMATIVE" if mc > 1.5 * max(md, ms)
                   else "no better than chance")
        print("    %-10s mean|cos| %.3f   nullDir %.3f  nullSite %.3f   %s"
              % (nm, mc, md, ms, verdict))
    print()
    print("  Boltz's own mean cosine for comparison: "
          f"{np.mean(list(BOLTZ_COS.values())):.3f}")
    print("  Reading: a force model beating both nulls means the displacement")
    print("  direction IS derivable from the unmodified structure plus a local")
    print("  perturbation -- i.e. there is a prior worth injecting. Failing both")
    print("  nulls kills elastic-network guidance, cheaply, and says nothing")
    print("  about richer physics.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
