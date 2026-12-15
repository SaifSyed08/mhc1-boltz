"""Splice a Boltz-1 checkpoint: trunk from one donor, diffusion module from another.

WHY. The trunk computes the single representation s and the pair representation z; the
diffusion module generates coordinates conditioned on them. If fine-tuning recovered the
phospho-dependent differential, the change lives in one of those two places, or in their
interaction. Four combinations separate them:

    PP  pretrained trunk + pretrained diffusion   == zeroshot   (compatibility control)
    FF  ft trunk        + ft diffusion            == ft         (compatibility control)
    PF  pretrained trunk + ft diffusion           -- diffusion-only transfer
    FP  ft trunk        + pretrained diffusion    -- trunk-only transfer

PP and FF must reproduce their sources BIT FOR BIT. They are not interesting as results;
they are the test that the partition is complete and the splice is faithful. If PP differs
from zeroshot by even one tensor, every number from PF and FP is uninterpretable.

THE PARTITION IS ASSERTED, NOT ASSUMED. Boltz-1 v1.0.0 has exactly 14 top-level prefixes
over 3709 tensors. Every one is assigned to a bucket below and the script dies on an
unrecognised prefix rather than silently dropping it into a default. A later Boltz version
that renames a submodule must fail loudly here instead of producing a splice that is
quietly 2544 tensors short.

WHY IT ALSO CHECKS THAT THE DONORS DIFFER. On 2026-12-15 an entire arm set was found to
have produced a null because the pathway under test was inert -- a conditioning module that
never left zero and was then deleted at load time. A splice between two checkpoints whose
trunks are identical would produce exactly the same shape of null: PF == PP, FP == FF, and
a tidy table saying the trunk does not matter. So this script reports, per bucket, how many
tensors differ and the relative L2 of the difference, and warns when a bucket is
numerically inert. A null from this experiment means nothing unless both buckets moved.
"""
import argparse, sys, torch

# Boltz-1 v1.0.0. structure_module IS the diffusion module (AtomDiffusion); everything that
# feeds s or z is trunk. distogram_module reads z and writes a distance histogram: it has no
# path to the coordinates, so it cannot change a predicted structure either way. It is kept
# in its own bucket and taken from the trunk donor, so that it is a stated choice.
TRUNK = ("input_embedder", "s_init", "z_init_1", "z_init_2", "rel_pos", "token_bonds",
         "msa_module", "pairformer_module", "s_norm", "z_norm", "s_recycle", "z_recycle")
DIFFUSION = ("structure_module",)
HEADS = ("distogram_module",)


def bucket_of(key):
    p = key.split(".")[0]
    if p in TRUNK:
        return "trunk"
    if p in DIFFUSION:
        return "diffusion"
    if p in HEADS:
        return "heads"
    return None


def load_sd(path):
    ck = torch.load(path, map_location="cpu", weights_only=False)
    if "state_dict" not in ck:
        sys.exit(f"!! {path}: no 'state_dict' -- not a Lightning checkpoint")
    return ck, ck["state_dict"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trunk", required=True, help="checkpoint donating the trunk")
    ap.add_argument("--diffusion", required=True, help="checkpoint donating the diffusion module")
    ap.add_argument("--out", required=True)
    ap.add_argument("--allow-inert", action="store_true",
                    help="write the splice even if a bucket is numerically inert")
    a = ap.parse_args()

    ck_t, sd_t = load_sd(a.trunk)
    ck_d, sd_d = load_sd(a.diffusion)

    # ---- 1. the two donors must describe the same architecture ----------------------
    kt, kd = set(sd_t), set(sd_d)
    if kt != kd:
        only_t, only_d = sorted(kt - kd)[:8], sorted(kd - kt)[:8]
        sys.exit(f"!! donors disagree on {len(kt ^ kd)} keys. Only in trunk donor: {only_t}; "
                 f"only in diffusion donor: {only_d}. A splice across different "
                 f"architectures is not defined.")
    for k in sorted(kt):
        if sd_t[k].shape != sd_d[k].shape:
            sys.exit(f"!! {k}: shape {tuple(sd_t[k].shape)} vs {tuple(sd_d[k].shape)}")

    # ---- 2. the partition must cover every key --------------------------------------
    unknown = sorted({k.split(".")[0] for k in kt if bucket_of(k) is None})
    if unknown:
        sys.exit(f"!! unrecognised top-level prefixes: {unknown}. Assign each to TRUNK, "
                 f"DIFFUSION or HEADS and say why, or the splice drops them.")
    counts = {"trunk": 0, "diffusion": 0, "heads": 0}
    for k in kt:
        counts[bucket_of(k)] += 1
    assert sum(counts.values()) == len(kt), "partition lost keys"
    print(f"[partition] {counts['trunk']} trunk + {counts['diffusion']} diffusion + "
          f"{counts['heads']} heads = {len(kt)} tensors")

    # ---- 3. did the donors actually move? -------------------------------------------
    # Per bucket: how many tensors differ at all, and the relative size of the difference.
    print(f"\n[donor delta]  trunk donor = {a.trunk}\n               diff  donor = {a.diffusion}")
    inert = []
    for b in ("trunk", "diffusion", "heads"):
        ks = [k for k in kt if bucket_of(k) == b]
        ndiff = 0
        num = den = 0.0
        for k in ks:
            x, y = sd_t[k].float(), sd_d[k].float()
            if not torch.equal(x, y):
                ndiff += 1
            num += float(((x - y) ** 2).sum())
            den += float((x ** 2).sum())
        rel = (num ** 0.5) / (den ** 0.5) if den > 0 else float("nan")
        verdict = ""
        if rel < 1e-6:
            if b == "heads":
                # EXPECTED, and not a problem. distogram_module gets no gradient from the
                # structure loss these arms train on, so it is bit-identical between any
                # pretrained and fine-tuned pair. It also has no path to the coordinates,
                # so an inert heads bucket cannot hide an effect the way an inert trunk or
                # diffusion bucket would. Reported, not fatal.
                verdict = "  <-- inert, as expected: no gradient reaches it, and it cannot move coordinates"
            else:
                verdict = "  <-- INERT: the donors agree here, so this bucket cannot explain anything"
                inert.append(b)
        print(f"  {b:10s} {ndiff:5d}/{len(ks):5d} tensors differ   relative L2 = {rel:.3e}{verdict}")
    if inert and not a.allow_inert:
        sys.exit(f"\n!! load-bearing bucket(s) {inert} are numerically identical between the "
                 f"donors. A "
                 f"four-way splice over an inert bucket produces a null that says nothing "
                 f"about that bucket -- exactly the failure mode of the conditioning arms. "
                 f"Pass --allow-inert only if that is understood and intended.")

    # ---- 4. build it -----------------------------------------------------------------
    # Start from the TRUNK donor's full checkpoint so hyper_parameters, epoch and any other
    # bookkeeping come from one place, then overwrite only the diffusion tensors.
    out = dict(ck_t)
    new_sd = {}
    for k in sorted(kt):
        src = sd_d if bucket_of(k) == "diffusion" else sd_t
        new_sd[k] = src[k].clone()
    out["state_dict"] = new_sd

    # ---- 5. verify the splice is exactly what was asked for ---------------------------
    bad = []
    for k in sorted(kt):
        want = sd_d[k] if bucket_of(k) == "diffusion" else sd_t[k]
        if not torch.equal(new_sd[k], want):
            bad.append(k)
    if bad:
        sys.exit(f"!! {len(bad)} tensors do not match their donor, first: {bad[:5]}")
    print(f"\n[verify] all {len(kt)} tensors match their intended donor exactly")

    torch.save(out, a.out)
    print(f"[write] {a.out}")


if __name__ == "__main__":
    main()
