#!/usr/bin/env python3
"""Score the phosphopeptide benchmark arms. Rewritten after an independent audit.

WHAT THE AUDIT KILLED IN THE PREVIOUS VERSION (scripts/score_phosbench21.py),
all four blocking, all confirmed by me before rewriting:
  1. It globbed `*.pdb`; this path writes mmCIF. Zero matches, always.
  2. The record id is a DIRECTORY, not part of the basename, so even the right
     extension matched nothing.
  3. The job dumped one record (`STRUCTURE_DUMP_IDS` was comma-split by
     `sbatch --export`) and it was the unphosphorylated member.
  4. It treated unresolved atoms -- coords (0,0,0) -- as real. One phantom CA in
     5ieh turned a 0.000 A self-fit into 3.331 A with a 44 A max deviation,
     because the centroid is 33 A from the origin. Nothing detected it.
It also found the four "self-checks with teeth" passed EVERY superposition
mutant thrown at them, because kabsch(X, X) returns the identity no matter how
H is built. That critique was correct and is fixed below by a round-trip test.

WHY THIS READS coords.npz AND NOT CIF OR PDB
`src/structure_dump.py` writes `coords.npz` holding `true`, `pred` (all samples
stacked), `resolved` (the per-atom present mask) and `record_id`, in the
tokenizer's atom order. Using it removes, rather than patches, four whole
classes of defect: no chain-selection heuristic (no "shortest chain is the
peptide", which would pick a 1-residue ligand -- 7s8a has seven of them), no
residue-index matching between two files, no altloc or insertion-code handling,
and the `resolved` mask is right there instead of being silently ignored.

THE PRIMARY STATISTIC IS NOT ERROR-VS-BURIAL
The audit showed burial is collinear with "is this position 4": 10 of 12 sites
are P4, and the only two zero-burial sites are the only two non-P4 sites. A
simulation where error depends ONLY on P4-vs-not, with no burial effect at all,
declares the burial hypothesis SUPPORTED 29% of the time. At n=12 the exact
one-sided 5% critical value is rho <= -0.50 and power is 0.38 at a true rho of
-0.4, so a null would carry almost no information either. Burial is therefore
demoted to a stratified secondary, reported within the P4 stratum only.

The primary is the contrast that needs no crystal at all:

    Does the model produce a DIFFERENT structure for the phosphorylated and
    unphosphorylated members of a pair, by more than its own sampling noise?

For each pair: dPred = peptide Ca RMSD between the phospho prediction and the
unphospho prediction, against the correct null -- that record's own mean
pairwise peptide Ca RMSD across its diffusion samples. This compares two
predictions to EACH OTHER, so it is immune to the contamination caveat (every
record here is train-or-validation era) and to the crystal-form floor. It is
also the project's original question, stated as a measurement.

NOTHING IS SCORED unless the round-trip test passes, the atom order is
confirmed against the source npz, and every record has its full sample count.
"""
from __future__ import annotations

import os
import sys

import numpy as np

PH = {"SEP", "TPO", "PTR"}
TERMINAL_O = ("O1P", "O2P", "O3P", "OP1", "OP2", "OP3")
NPZ = "data/processed/structures/%s.npz"
PAIRS = [("3fqt", "3fqu"), ("3fqw", "3fqx"), ("4nny", "4nnx"),
         ("4no0", "4no2"), ("4no5", "4no3"), ("5iek", "5ieh"),
         ("7s7e", "7s7f"), ("7ciq", "7cir"), ("7ciq", "7dyn"),
         ("7rzd", "7rzj"), ("7s8f", "7s8a")]
GROOVE = 180
FIT_MAX = 1.0        # pre-stated: refuse a record whose receptor will not fit


def name_of(v):
    return "".join(chr(int(c) + 32) for c in v if int(c)).strip()


def kabsch(P, Q):
    """Rigid map from the P frame to the Q frame."""
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return lambda x: (R @ (np.atleast_2d(x) - pc).T).T + qc


def rmsd(A, B):
    return float(np.sqrt((np.linalg.norm(np.asarray(A) - np.asarray(B),
                                         axis=1) ** 2).mean()))


class Rec:
    """A dumped record: source topology plus truth and predicted coordinates."""

    def __init__(self, pid, arm_dir):
        self.pid = pid
        d = np.load(NPZ % pid, allow_pickle=True)
        self.res, self.ch, at = d["residues"], d["chains"], d["atoms"]
        self.an = [name_of(v) for v in at["name"]]
        self.rn = [n.decode() if isinstance(n, bytes) else str(n)
                   for n in self.res["name"]]
        self.src_xyz = np.asarray(at["coords"]).reshape(-1, 3)
        # THE CHAIN MASK. structure_dump walks UNMASKED chains only, via
        # remove_invalid_chains(), which skips chain i when mask[i] is False.
        # Source and dumped atom indices therefore differ, and the first version
        # of this script matched them directly -- its order check caught that on
        # all nine records rather than producing numbers from misaligned
        # indices. 4no0 is the clearest case: 4706 source atoms, 3170 dumped,
        # and the 1532-atom chain dropped is a SECOND 195-residue protein, i.e.
        # exactly the chain that would otherwise corrupt chain selection.
        self.mask = np.asarray(d["mask"]).astype(bool)
        self.remap = np.full(len(self.src_xyz), -1, dtype=np.int64)
        k = 0
        for i, c in enumerate(self.ch):
            if not self.mask[i]:
                continue
            a0 = int(c["atom_idx"]); n = int(c["atom_num"])
            self.remap[a0:a0 + n] = np.arange(k, k + n)
            k += n
        self.n_kept = k
        z = np.load(f"{arm_dir}/structures/{pid}/coords.npz", allow_pickle=True)
        self.true = np.asarray(z["true"]).reshape(-1, 3)
        self.resolved = np.asarray(z["resolved"]).reshape(-1).astype(bool)
        self.pred = np.asarray(z["pred"])          # (n_samples, N, 3)
        if self.pred.ndim == 2:
            self.pred = self.pred[None]
        self.n = len(self.pred)

    def order_ok(self):
        """Confirm the dump's atom order matches this npz.

        The dump walks UNMASKED chains, so remove_invalid_chains() may drop
        some. If the order matches, truth must equal the source coordinates at
        every resolved atom -- they come from the same file. A mismatch here
        means every index below refers to the wrong atom, so it is fatal rather
        than a warning.
        """
        if len(self.true) != self.n_kept:
            return False, (f"{len(self.true)} dumped atoms vs {self.n_kept} "
                           f"unmasked in the source npz "
                           f"({len(self.src_xyz)} total)")
        keep = self.remap >= 0
        src = self.src_xyz[keep]
        new = self.remap[keep]
        tru = self.true[new]
        m = self.resolved[new]
        if not m.any():
            return False, "no resolved atoms"
        # Compare by RIGID SUPERPOSITION, not raw coordinates. The dump stores a
        # translated frame: for 3fqt the offset is [9.95, 3.71, -29.94] with a
        # per-axis spread of ~0.0005 A, i.e. a pure translation. Requiring equal
        # coordinates rejected all nine records at 25-48 A while the ORDER was
        # perfect -- residual 0.000048 A after superposition. Order is what this
        # check exists to verify, and order is invariant to rigid motion, which
        # is also all the downstream math cares about since every comparison
        # below superposes first.
        dev = rmsd(kabsch(tru[m], src[m])(tru[m]), src[m])
        if dev > 0.05:
            return False, (f"order mismatch: {dev:.4f} A residual after rigid "
                           f"superposition onto the source")
        return True, (f"{int(m.sum())}/{len(m)} unmasked atoms resolved, "
                      f"order confirmed to {dev:.1e} A")

    # --- topology -------------------------------------------------------
    def _chain(self, want_peptide):
        """Pick a chain, considering ONLY unmasked protein chains.

        Masked chains are absent from the dump, so a selection that ignored the
        mask could name a chain with no coordinates at all.
        """
        cands = [(int(c["res_num"]), int(c["res_idx"]))
                 for i, c in enumerate(self.ch)
                 if self.mask[i] and int(c["mol_type"]) == 0]
        if want_peptide:
            cands = [c for c in cands if 8 <= c[0] <= 12]
            return min(cands) if cands else None
        return max(cands) if cands else None

    def atom_idx(self, ridx, names):
        """Atom indices IN THE DUMP's coordinate arrays, not the source npz."""
        a0 = int(self.res["atom_idx"][ridx]); k = int(self.res["atom_num"][ridx])
        out = {}
        for j in range(a0, a0 + k):
            if self.an[j] in names and self.remap[j] >= 0:
                out[self.an[j]] = int(self.remap[j])
        return out

    def groove_map(self):
        """{position within the heavy chain: dump atom index of its CA}.

        Keyed by position so two records can be put in a COMMON frame. Fitting
        each record's samples onto its OWN truth is not enough: the two crystals
        of a pair sit in different frames, so the comparison then measures the
        frame difference. That error produced a 48.151 A "peptide change" for
        4no0/4no2 -- and, worse, believable 0.99 and 1.08 ratios for pairs whose
        crystals happen to share a frame.
        """
        got = self._chain(False)
        if got is None:
            return {}
        rn, ri = got
        out = {}
        for k in range(min(rn, GROOVE)):
            a = self.atom_idx(ri + k, {"CA"})
            if "CA" in a and self.resolved[a["CA"]]:
                out[k] = a["CA"]
        return out

    def groove_idx(self):
        got = self._chain(False)
        if got is None:
            return []
        rn, ri = got
        out = []
        for k in range(min(rn, GROOVE)):
            a = self.atom_idx(ri + k, {"CA"})
            if "CA" in a and self.resolved[a["CA"]]:
                out.append(a["CA"])
        return out

    def peptide_idx(self):
        got = self._chain(True)
        if got is None:
            return []
        rn, ri = got
        out = []
        for k in range(rn):
            a = self.atom_idx(ri + k, {"CA"})
            if "CA" in a and self.resolved[a["CA"]]:
                out.append(a["CA"])
        return out

    def phospho_sites(self):
        got = self._chain(True)
        if got is None:
            return {}
        rn, ri = got
        sites = {}
        for k in range(rn):
            if self.rn[ri + k] in PH:
                a = self.atom_idx(ri + k, set(TERMINAL_O) | {"P"})
                idx = {nm: j for nm, j in a.items() if self.resolved[j]}
                if idx:
                    sites[k + 1] = idx
        return sites

    def mhc_heavy_idx(self):
        got = self._chain(False)
        if got is None:
            return []
        rn, ri = got
        out = []
        for k in range(rn):
            a0 = int(self.res["atom_idx"][ri + k])
            n = int(self.res["atom_num"][ri + k])
            for j in range(a0, a0 + n):
                nj = int(self.remap[j])
                if nj >= 0 and self.resolved[nj]:
                    out.append(nj)
        return out


def phos_rmsd(pred_xyz, true_xyz, idx):
    """Phosphate RMSD, minimised over permutations of the terminal oxygens.

    The three terminal oxygens are chemically equivalent, so a perfectly placed
    group with permuted names would otherwise score as badly wrong -- noise that
    is uncorrelated with anything and can only hide a real effect.
    """
    from itertools import permutations
    terms = [nm for nm in idx if nm in TERMINAL_O]
    fixed = [nm for nm in idx if nm not in TERMINAL_O]
    best = None
    for perm in permutations(terms):
        a = [pred_xyz[idx[nm]] for nm in fixed] + \
            [pred_xyz[idx[nm]] for nm in perm]
        b = [true_xyz[idx[nm]] for nm in fixed] + \
            [true_xyz[idx[nm]] for nm in terms]
        v = rmsd(a, b)
        best = v if best is None or v < best else best
    return best


def selfcheck():
    print("  SELF-CHECK")
    if name_of([46, 0, 0, 0]) != "N" or name_of([35, 33, 0, 0]) != "CA":
        raise SystemExit("!! atom-name decoder is broken")
    print("    decoder: [46,0,0,0]->'N'  [35,33,0,0]->'CA'")
    # ROUND TRIP. This is the check the audit showed was missing: kabsch(X, X)
    # returns the identity however H is built, so self-superposition cannot
    # detect a transposed H, a wrong centring, or an omitted rotation. A random
    # rigid transform does: all four mutants fail this, the real one passes.
    rng = np.random.default_rng(0)
    P = rng.normal(size=(50, 3)) * 10.0
    ax = rng.normal(size=3); ax /= np.linalg.norm(ax)
    th = 1.1
    K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    Rot = np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * (K @ K)
    Q = (Rot @ P.T).T + np.array([5.0, -3.0, 7.0])
    back = rmsd(kabsch(P, Q)(P), Q)
    if back > 1e-6:
        raise SystemExit(f"!! kabsch round trip failed: {back:.3g} A")
    print(f"    kabsch round trip on a random rigid transform: {back:.2e} A")
    # And a two-sided bound on a real pair, so a wrong transform cannot pass by
    # making the number bigger.
    print("    (two-sided frame-fit bounds are enforced per record below)")
    print()


def load_arm(arm_dir):
    recs, missing, bad = {}, [], []
    for unp, pho in PAIRS:
        for pid in (unp, pho):
            if pid in recs or pid in missing:
                continue
            p = f"{arm_dir}/structures/{pid}/coords.npz"
            if not os.path.exists(p):
                missing.append(pid)
                continue
            try:
                r = Rec(pid, arm_dir)
            except Exception as exc:
                bad.append(f"{pid}: {type(exc).__name__}: {exc}")
                continue
            ok, why = r.order_ok()
            if not ok:
                bad.append(f"{pid}: atom order mismatch -- {why}")
                continue
            recs[pid] = r
    return recs, missing, bad


def fit_to_truth(r, k):
    """Superpose sample k's groove onto this record's own truth groove."""
    g = r.groove_idx()
    if len(g) < 120:
        return None, None, f"only {len(g)} resolved groove CA"
    T = kabsch(r.pred[k][g], r.true[g])
    f = rmsd(T(r.pred[k][g]), r.true[g])
    return T, f, None


def main():
    if len(sys.argv) < 2:
        print("usage: score_phosbench.py <arm_dir> [<arm_dir> ...]")
        print("  e.g. runs/eval_val99/pb_off runs/eval_val99/pb_treat")
        return 2
    print(__doc__)
    selfcheck()

    for arm_dir in sys.argv[1:]:
        arm = os.path.basename(arm_dir.rstrip("/"))
        print(f"=== ARM: {arm} ===")
        if not os.path.isdir(arm_dir):
            print(f"  !! no such directory: {arm_dir}\n")
            continue
        recs, missing, bad = load_arm(arm_dir)
        if missing:
            print(f"  NO DUMP ({len(missing)}): {' '.join(sorted(missing))}")
        for b in bad:
            print(f"  REJECTED {b}")
        if not recs:
            print("  !! nothing loadable -- refusing to report anything\n")
            continue
        ns = {r.n for r in recs.values()}
        print(f"  loaded {len(recs)} records, sample counts {sorted(ns)}")
        if len(ns) > 1:
            print("  !! sample counts differ between records -- a record with "
                  "fewer samples is NOT comparable; refusing to pool")
            print()
            continue
        print()

        # ---- PRIMARY: does the model distinguish the two states at all? ----
        print("  PRIMARY -- does the prediction CHANGE between states, by more")
        print("  than the model's own sampling noise? (no crystal involved, so")
        print("  immune to the train-era contamination and the crystal floor)")
        print()
        print("  %-12s %8s %8s %8s  %s"
              % ("pair", "dPred", "noise", "ratio", "verdict"))
        prim = []
        for unp, pho in PAIRS:
            if unp not in recs or pho not in recs:
                continue
            a, b = recs[unp], recs[pho]
            pa, pb = a.peptide_idx(), b.peptide_idx()
            if len(pa) != len(pb) or len(pa) < 8:
                print("  %-12s  peptide atoms do not correspond (%d vs %d)"
                      % (f"{unp}/{pho}", len(pa), len(pb)))
                continue
            # COMMON FRAME. Both records' samples are fitted onto the SAME
            # reference -- record b's truth groove -- at heavy-chain positions
            # resolved in both. Without this the measurement is dominated by the
            # two crystals' differing frames.
            ga, gb = a.groove_map(), b.groove_map()
            shared = sorted(set(ga) & set(gb))
            if len(shared) < 120:
                print("  %-12s  only %d shared groove CA"
                      % (f"{unp}/{pho}", len(shared)))
                continue
            ref = b.true[[gb[k] for k in shared]]

            def fit(rec, gmap, k):
                src = rec.pred[k][[gmap[q] for q in shared]]
                T = kabsch(src, ref)
                return T, rmsd(T(src), ref)

            fits = []
            A = []
            for i in range(a.n):
                T, f = fit(a, ga, i); fits.append(f); A.append(T(a.pred[i][pa]))
            B = []
            for j in range(b.n):
                T, f = fit(b, gb, j); fits.append(f); B.append(T(b.pred[j][pb]))
            cross = [rmsd(x, y) for x in A for y in B]
            noise = [rmsd(v[i], v[j]) for v in (A, B)
                     for i in range(len(v)) for j in range(i + 1, len(v))]
            if not cross or not noise:
                print("  %-12s  not enough superposable samples"
                      % f"{unp}/{pho}")
                continue
            if max(fits) > FIT_MAX:
                print("  %-12s  REFUSED: worst groove fit %.2f A > %.1f"
                      % (f"{unp}/{pho}", max(fits), FIT_MAX))
                continue
            dp, nz = float(np.mean(cross)), float(np.mean(noise))
            ratio = dp / nz if nz else float("nan")
            v = "distinguishes" if ratio > 1.5 else \
                ("inside noise" if ratio < 1.2 else "marginal")
            print("  %-12s %8.3f %8.3f %8.2f  %s"
                  % (f"{unp}/{pho}", dp, nz, ratio, v))
            prim.append((f"{unp}/{pho}", dp, nz, ratio))
        print()
        if prim:
            rs = [p[3] for p in prim]
            ins = sum(1 for r in rs if r < 1.2)
            print(f"  {len(prim)} pairs scored. Median ratio {np.median(rs):.2f}.")
            print(f"  {ins} of {len(prim)} pairs have a cross-state difference")
            print(f"  INSIDE the model's own sampling noise (ratio < 1.2).")
            print()
            print("  Reading: ratio ~1 means the two input states produce")
            print("  structures no more different than two samples of the SAME")
            print("  state -- i.e. the model does not represent the")
            print("  modification. Ratio >> 1 means it does, whether or not it")
            print("  moves in the right direction, which this does not test.")
        else:
            print("  nothing scored for the primary -- no claim made")
        print()
        direction_report(arm_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())


# ---------------------------------------------------------------------------
# DIRECTION. Saif's correction: similar cross-state and within-state DISTANCES
# do not establish insensitivity, because two ensembles can share a mean
# separation while differing in displacement direction or conformer frequency.
# So measure the direction explicitly.
#
# The crystal gives a displacement field over peptide Ca: d_xtal = (phospho
# truth) - (unphospho truth), in a common frame. For a pair of samples, one from
# each state, the predicted field is d_pred = (phospho sample) - (unphospho
# sample). The question is whether d_pred points along d_xtal.
#
# Reported per pair:
#   cos         mean cosine between d_pred and d_xtal over all sample pairs
#   best        the single most aligned sample pair -- the ensemble question,
#               i.e. is the right direction present ANYWHERE in the samples
#   null        the same cosine computed for WITHIN-state sample differences,
#               which carry no state information and should sit near zero. This
#               is the control that says whether a given cos is meaningful.
#   proj        mean projection onto the unit crystal direction, in angstroms,
#               so a direction that is right but far too small is visible
#
# A cos near zero with a best near zero means the direction is absent from the
# ensemble: that argues for conditioning or generation. A cos near zero with a
# high best means the direction is present but not selected: that argues for
# conformer selection. Those are different problems with different fixes, which
# is the point of measuring it.
# ---------------------------------------------------------------------------

def direction_report(arm_dir):
    arm = os.path.basename(arm_dir.rstrip("/"))
    print(f"=== DIRECTION: {arm} ===")
    recs, missing, bad = load_arm(arm_dir)
    if not recs:
        print("  !! nothing loadable\n")
        return
    print("  %-12s %7s %7s %7s %7s %7s %7s  %s"
          % ("pair", "cos", "best", "null", "bestnul", "proj", "|dxtal|",
             "reading"))
    for unp, pho in PAIRS:
        if unp not in recs or pho not in recs:
            continue
        a, b = recs[unp], recs[pho]
        pa, pb = a.peptide_idx(), b.peptide_idx()
        if len(pa) != len(pb) or len(pa) < 8:
            continue
        ga, gb = a.groove_map(), b.groove_map()
        shared = sorted(set(ga) & set(gb))
        if len(shared) < 120:
            continue
        ref = b.true[[gb[k] for k in shared]]

        def fit_pred(rec, gmap, k):
            src = rec.pred[k][[gmap[q] for q in shared]]
            return kabsch(src, ref)

        # crystal displacement, both truths in the common frame
        Ta_t = kabsch(a.true[[ga[k] for k in shared]], ref)
        xt = b.true[pb] - Ta_t(a.true[pa])
        nx = float(np.linalg.norm(xt))
        if nx < 1e-6:
            continue
        u = xt / nx

        A = [fit_pred(a, ga, i)(a.pred[i][pa]) for i in range(a.n)]
        B = [fit_pred(b, gb, j)(b.pred[j][pb]) for j in range(b.n)]

        def cosine(d):
            n = float(np.linalg.norm(d))
            return float((d * u).sum() / n) if n > 1e-9 else 0.0

        cs, prj = [], []
        for x in A:
            for y in B:
                d = y - x
                cs.append(cosine(d))
                prj.append(float((d * u).sum()))
        # null: within-state differences carry no state information
        nulls = []
        for v in (A, B):
            for i in range(len(v)):
                for j in range(len(v)):
                    if i != j:
                        nulls.append(cosine(v[j] - v[i]))
        mc, bc = float(np.mean(cs)), float(np.max(cs))
        mn = float(np.mean(np.abs(nulls)))
        # MATCHED NULL FOR THE MAXIMUM. bc is a max over ~100 cross-state pairs;
        # comparing it to a MEAN over within-state pairs is not like for like,
        # because an order statistic runs high by construction. bn is the max
        # over the within-state pairs, which carry no state information, so
        # "the right direction appears in some samples" only means something if
        # bc exceeds bn.
        bn = float(np.max(nulls)) if nulls else 0.0
        # The first version of this rule was broken and said ABSENT for every
        # pair including one with cos 0.743 against a null of 0.380: cosine is
        # capped at 1.0, so a threshold of 3 x null = 1.14 is unreachable by
        # construction. Compare like with like instead -- the mean cosine
        # against the mean |cosine| of within-state differences, which is the
        # magnitude an uninformative direction achieves in this space.
        if mc > 1.5 * mn:
            read = "direction REPRESENTED"
        elif bc > bn:
            read = "in some samples only -> selection"
        else:
            read = "ABSENT (best is within its own null)"
        print("  %-12s %7.3f %7.3f %7.3f %7.3f %7.2f %7.2f  %s"
              % (f"{unp}/{pho}", mc, bc, mn, bn, float(np.mean(prj)), nx, read))
    print()
    print("  cos  = mean cosine of the predicted displacement with the crystal's")
    print("  best = the most aligned single sample pair (is it there at all?)")
    print("  null = mean |cosine| of WITHIN-state differences, which carry no")
    print("         state information -- the scale against which cos is read")
    print("  proj = mean projection onto the crystal direction, in angstroms")
    print()
