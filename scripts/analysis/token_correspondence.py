"""Token-level correspondence between the two chemical states of a pair.

WHY A SECOND CORRESPONDENCE. build_pair_correspondence.py matches ATOMS, which is what
the differential loss needs. Activation patching needs TOKENS, because the trunk's single
representation s is indexed by token, and the two states do not have the same number of
tokens: 4nny has 382 and 4nnx has 391.

WHAT THE 9-TOKEN GAP ACTUALLY IS. Verified on 4nny/4nnx, not assumed:

    4nny   382 real tokens, 3131 real atoms   chains: 274 + 99 + 9
    4nnx   391 real tokens, 3135 real atoms   chains: 274 + 99 + 18

The peptide goes from 9 tokens to 18 over the same 9 residues, and the atom count rises by
exactly 4 (P, O1P, O2P, O3P).

So Boltz does not represent phosphorylation as a flag on a residue token. It ATOM-TOKENISES
the modified residue: the SER token at chain 7 residue 3 becomes ten atom tokens, one per
SEP atom (N CA CB OG C O P O1P O2P O3P). 391 - 382 = 9 = 10 - 1, exactly.

THE CONSEQUENCE FOR PATCHING. 381 of 382 residues correspond one-to-one and a difference
s_B - s_A is well defined there. The phosphosite itself corresponds ONE-TO-TEN, so at that
one position the difference is NOT defined, and any patch that claims to act "at the
phosphosite" has to declare a pooling rule and control for it. This module refuses to
invent one: it returns the 1:1 block and the unmatched block separately.

THE CONSEQUENCE FOR THE PROJECT. The conditioning arms added a per-token mask bit to flag
the modified residue. The model already distinguishes that residue far more strongly than a
bit -- it changes its tokenisation granularity. That does not make the mask useless, but it
does mean the mask was never the model's only route to knowing which residue was modified,
and a mask that "does nothing" is consistent with the information already being present.
"""
import os, sys, argparse, torch


def load_feats(rid, feats_dir):
    p = os.path.join(feats_dir, f"{rid}.pt")
    if not os.path.exists(p):
        sys.exit(f"!! no features for {rid} at {p}")
    f = torch.load(p, map_location="cpu", weights_only=False)
    return f[0] if isinstance(f, (list, tuple)) else f


def token_keys(f):
    """(chain ORDINAL, residue_index) per token, in model order.

    NOT asym_id. On 4nny/4nnx the same beta-2-microglobulin chain carries asym_id 3 in one
    state and 4 in the other, with identical token range 274-372 and identical residue range
    0..98. Keying on asym_id therefore left all 99 of its tokens "unmatched" in BOTH states
    and silently dropped a quarter of the complex from the correspondence. asym_id is a
    per-record label, not a cross-record identity.

    The ordinal -- which chain this is, counting in model order among the chains actually
    kept -- is stable, and is exactly the key BOLTZ_KEYED_NOISE already uses for atoms. The
    same bug, in the same project, one index space over.
    """
    asym = f["asym_id"][0].tolist()
    ri = f["residue_index"][0].tolist()
    ordinal, seen = {}, 0
    keys = []
    for a, r in zip(asym, ri):
        if a not in ordinal:
            ordinal[a] = seen
            seen += 1
        keys.append((ordinal[a], r))
    return keys


def correspond(fa, fb):
    """Return (pairs, extra_a, extra_b, atomised).

    pairs     : [(i_a, i_b)] for keys appearing EXACTLY ONCE in both states
    extra_a/b : token indices whose key is duplicated or absent in the other state
    atomised  : {key: (count_a, count_b)} for keys whose multiplicity differs
    """
    ka, kb = token_keys(fa), token_keys(fb)
    from collections import Counter, defaultdict
    ca, cb = Counter(ka), Counter(kb)
    pos_a, pos_b = defaultdict(list), defaultdict(list)
    for i, k in enumerate(ka):
        pos_a[k].append(i)
    for i, k in enumerate(kb):
        pos_b[k].append(i)

    pairs, extra_a, extra_b, atomised = [], [], [], {}
    for k in set(ka) | set(kb):
        na, nb = ca.get(k, 0), cb.get(k, 0)
        if na == 1 and nb == 1:
            pairs.append((pos_a[k][0], pos_b[k][0]))
        else:
            atomised[k] = (na, nb)
            extra_a.extend(pos_a.get(k, []))
            extra_b.extend(pos_b.get(k, []))
    pairs.sort()
    return pairs, sorted(extra_a), sorted(extra_b), atomised


def check(fa, fb, rid_a, rid_b, verbose=True):
    na, nb = len(token_keys(fa)), len(token_keys(fb))
    pairs, ea, eb, atom = correspond(fa, fb)
    if verbose:
        print(f"[tokens] {rid_a}: {na}   {rid_b}: {nb}   gap {nb - na:+d}")
        print(f"[1:1   ] {len(pairs)} tokens correspond one-to-one")
        for k, (ca_, cb_) in sorted(atom.items()):
            print(f"[atomised] (chain#{k[0]}, residue_index={k[1]}): "
                  f"{ca_} token(s) in {rid_a} <-> {cb_} in {rid_b}")
        print(f"[unmatched] {rid_a}: {ea}   {rid_b}: {eb}")

    # The accounting must close, or the correspondence is lying about coverage.
    if len(pairs) + len(ea) != na or len(pairs) + len(eb) != nb:
        sys.exit(f"!! correspondence does not account for every token: "
                 f"{len(pairs)}+{len(ea)} != {na} or {len(pairs)}+{len(eb)} != {nb}")

    # A 1:1 pair must agree on the things that identify a residue, or the key is too weak.
    for i, j in pairs:
        # asym_id is deliberately NOT checked here: it is a per-record label and differs
        # for beta-2-microglobulin between these very two records.
        for fld in ("residue_index", "entity_id", "mol_type"):
            va, vb = int(fa[fld][0, i]), int(fb[fld][0, j])
            if va != vb:
                sys.exit(f"!! paired tokens {i}<->{j} disagree on {fld}: {va} vs {vb}")
    if verbose:
        print(f"[verify] all {len(pairs)} pairs agree on residue_index, entity_id "
              f"and mol_type")
    return pairs, ea, eb, atom


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pair", default="4nny:4nnx")
    ap.add_argument("--feats", default=os.environ.get("WORK", "") + "/ct_feats")
    a = ap.parse_args()
    x, y = a.pair.split(":")
    fa, fb = load_feats(x, a.feats), load_feats(y, a.feats)
    pairs, ea, eb, atom = check(fa, fb, x, y)

    # res_type at the 1:1 positions: the unmodified state should agree with the modified
    # one everywhere EXCEPT where the chemistry actually changed.
    diff = [(i, j) for i, j in pairs
            if not torch.equal(fa["res_type"][0, i], fb["res_type"][0, j])]
    print(f"[res_type] {len(diff)} of {len(pairs)} paired tokens differ in res_type"
          + (f"  -> {diff[:10]}" if diff else "  (identical sequence outside the modification)"))


if __name__ == "__main__":
    main()
