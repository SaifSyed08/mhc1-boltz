#!/bin/bash
# ======================================================================
# SMOKE TEST for the P4-P5/P4-P7 state-defining distance restraint
# (src/state_restraint.py, patches/state_restraint_patch.py), on a REAL
# boltz-predict call -- not the synthetic diffusion.py stand-in the patch
# was verified against locally (reports/LEDGER_every_direction.md,
# 2026-12-27 audit entry). That stand-in proved the patch's text-substitution
# mechanics and the restraint math's direction; it cannot prove the ONE
# thing only the real model can: that BOLTZ_RESTRAINT_PEP_ASYM=2 is actually
# correct for chem_intervention_build.py's chain order (A=MHC, B=b2m,
# C=peptide -> asym_id 0,1,2 if Boltz assigns sequentially, which this run
# does not assume -- it is checked below, not trusted).
#
# WHAT THIS IS NOT. Not PLAN_state_defining_distance_restraint.md's actual
# n=20/arm pilot (that needs its own driver, built on whatever harness the
# groove-frame classifier `pool_classify.py` expects -- a separate, larger
# piece of work). This is 3 samples/arm, cheap (chem_intervention's own cost
# note: "a few minutes each" per prediction), existing only to answer: does
# the patch fire on the real model, does it move the right atoms the right
# way, and does the molecule stay chemically sane while it does. If this
# fails, the full pilot does not get built on top of an unverified guess.
#
# INPUT CHEMISTRY reuses chem_intervention_build.py's existing "none" (SER
# at P4, 7CIQ's own unmodified scaffold) and "sep4" (SEP at P4) arms --
# built, audited, on-record infrastructure; not rebuilt here.
#
# ARMS (PLAN_state_defining_distance_restraint.md's 2x2, restated):
#   A  input=none(SER)  restraint target=SER-native   (matches)
#   B  input=none(SER)  restraint target=SEP-native   (mismatched -- the real test)
#   C  input=sep4(SEP)  restraint target=SEP-native    (matches -- the actual fix, if it works)
#   D  input=sep4(SEP)  restraint target=SER-native   (mismatched -- symmetric control to B)
# w=0.25 for ALL arms: a deliberately small, UNTUNED smoke-test value (PLAN
# doc: "no claim about restraint weight tuning"), not a result.
#
# BOND_PROJECT=cn IS ON, and this matters for sep4. The first two runs of
# this script (jobs 3718881, 3718947 -- the second after fixing the nudge-
# nesting bug) both had it OFF, and a restraint-off sep4 control (job
# 3719222) confirmed check_chem_validity.py's C4-N5 stretch (1.53-1.56 A)
# is PRE-EXISTING to sep4 input on the raw, unprojected model -- unrelated
# to the restraint, which is why that control existed. But it is exactly
# what `reports/RESULT_bond_projection_fixes_the_gate_not_the_backbone.md`
# already measured and named a fix for: "projection alone (p0cn, w=0) is
# harmless... intact 96%". Turning it on was the missing piece, not a new
# bug. sigma_max=30 and mode=cn match every other script that turns this
# on (grep BOLTZ_BOND_SIGMA_MAX scripts/*.slurm); this patch's own nudge
# runs BEFORE bond_projection's cleanup on the same step (by construction,
# not by patch-application order -- see patches/state_restraint_patch.py),
# so cleanup sees the nudged coordinates. Still only a 10-line fix at the
# C-N bond; that older report's own ERRATA found N-CA/CA-C/CA-CB bonds
# near the modified residue can still be broken even when C-N passes, so
# "intact" here means C-N and phosphoester O-P only, the same two bonds
# check_chem_validity.py has always checked -- not a claim of total
# chemical soundness.
# ======================================================================
#SBATCH -J mhc1-srsmoke
#SBATCH -o logs/srsmoke.%j.out
#SBATCH -e logs/srsmoke.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:45:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
source "$REPO/scripts/ls6_env.sh"
source "$REPO/.venv-ls6/bin/activate"
ls6_env_report

echo "state-restraint smoke test $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"

# ---- pre-flight gates (same discipline as ls6_bondproj_pilot.slurm) ------
python3 -I tests/test_state_restraint.py | tail -1 | grep -q "every mutant was caught" \
    || { echo "!! state_restraint tests fail"; exit 1; }
python3 -I tests/test_clash_guidance.py | tail -1 | grep -q "every mutant was caught" \
    || { echo "!! clash_guidance tests fail (state_restraint_patch refuses to coexist with it,"; \
         echo "!! but a broken sibling module in the same checkout is still worth catching)"; exit 1; }
grep -q "_bond_module" boltz-src/src/boltz/model/modules/diffusion.py \
    || { echo "!! bond projection patch not applied"; exit 1; }
grep -q "_staterestraint_module" boltz-src/src/boltz/model/modules/diffusion.py \
    || { echo "!! state restraint patch not applied -- run: python3 patches/state_restraint_patch.py boltz-src"; exit 1; }
if ! python3 -c "from boltz.main import cli" 2>/dev/null; then
    echo "!! the boltz predict CLI cannot import:"
    python3 -c "from boltz.main import cli" 2>&1 | tail -3
    exit 1
fi
echo "== pre-flight gates: OK"

SEED="${SRSMOKE_SEED:-20261227}"
SAMPLES="${SRSMOKE_SAMPLES:-3}"
IN="${SRSMOKE_IN:-data/chem_intervention}"
OUT="${SRSMOKE_OUT:-runs/staterestraint_smoke}"
CKPT="$REPO/data/assets/boltz1_conf.ckpt"
W="${SRSMOKE_W:-0.25}"
PEP_ASYM="${SRSMOKE_PEP_ASYM:-2}"

python3 scripts/chem_intervention_build.py --out "$IN" || exit 1
for need in none sep4; do
    [ -f "$IN/$need.yaml" ] || { echo "!! missing $IN/$need.yaml"; exit 1; }
done

# target:P4P5_target:P4P7_target
SER_NATIVE="5.308:9.334"
SEP_NATIVE="3.321:7.729"
ARMS="A:none:$SER_NATIVE B:none:$SEP_NATIVE C:sep4:$SEP_NATIVE D:sep4:$SER_NATIVE"

rc=0
for spec in $ARMS; do
    IFS=: read -r name input p45 p47 <<< "$spec"
    yaml="$IN/$input.yaml"
    dest="$OUT/$name"
    mkdir -p "$dest"
    echo
    echo "######## arm=$name  input=$input  P4P5_target=$p45  P4P7_target=$p47  w=$W  $(date +%H:%M:%S)"
    BOLTZ_KEYED_NOISE=1 \
    BOLTZ_BOND_PROJECT=cn BOLTZ_BOND_SIGMA_MAX=30 \
    BOLTZ_RESTRAINT_P4P5_TARGET="$p45" BOLTZ_RESTRAINT_P4P5_W="$W" \
    BOLTZ_RESTRAINT_P4P7_TARGET="$p47" BOLTZ_RESTRAINT_P4P7_W="$W" \
    BOLTZ_RESTRAINT_PEP_ASYM="$PEP_ASYM" \
        boltz predict "$yaml" \
            --out_dir "$dest" \
            --checkpoint "$CKPT" \
            --cache "$REPO/data/assets/boltz_cache" \
            --devices 1 \
            --accelerator gpu \
            --recycling_steps 3 \
            --sampling_steps 200 \
            --diffusion_samples "$SAMPLES" \
            --output_format pdb \
            --no_potentials \
            --seed "$SEED" \
            --num_workers 2 \
            --override \
            --sampler_preset predict \
        2>&1 | tee "$dest/run.log" | tail -40
    n=$(compgen -G "$dest/boltz_results_*/predictions/*/*.pdb" 2>/dev/null | wc -l | tr -d " ")
    [ "${n:-0}" -eq "$SAMPLES" ] || { echo "!! arm=$name: $n/$SAMPLES pdb files, expected $SAMPLES"; rc=1; }
    nb=$(grep -c "^\[staterestraint\] P4-P" "$dest/run.log" 2>/dev/null || true)
    [ "${nb:-0}" -ge 2 ] || { echo "!! arm=$name: only $nb [staterestraint] setup banners, expected 2 (P4-P5 and P4-P7)"; rc=1; }
    echo "---- what the restraint matched in arm=$name (setup banners):"
    grep "^\[staterestraint\] P4-P" "$dest/run.log" | head -2
    echo "---- what the restraint did (final per-step report):"
    grep "^\[staterestraint\] .*nudged" "$dest/run.log" | tail -2
done

echo
echo "######## DIAGNOSTIC: achieved P4-P5 / P4-P7 distances per arm, from the actual output PDBs"
echo "######## (full-atom distances; structio.py's read_ca is CA-only and cannot see OG/O3P/NE)"
python3 - "$OUT" "$SER_NATIVE" "$SEP_NATIVE" <<'PYEOF'
import sys, glob, os

out_root, ser_native, sep_native = sys.argv[1], sys.argv[2], sys.argv[3]


def read_atoms(pdb_path):
    """residue_index (1-indexed, chain C only) -> {atom_name: (x,y,z)}. Fixed-
    column PDB ATOM records, same convention this project already uses
    elsewhere for predict-CLI output (see ls6_chem_intervention.slurm's own
    comment: "Fixed-column PDB is parsed in 20 lines")."""
    out = {}
    with open(pdb_path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            chain = line[21]
            if chain != "C":
                continue
            name = line[12:16].strip()
            resi = int(line[22:26])
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            out.setdefault(resi, {})[name] = xyz


    return out


def dist(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


for arm in ("A", "B", "C", "D"):
    pdbs = sorted(glob.glob(f"{out_root}/{arm}/boltz_results_*/predictions/*/*.pdb"))
    if not pdbs:
        print(f"{arm}: no PDBs found")
        continue
    p45s, p47s = [], []
    for p in pdbs:
        atoms = read_atoms(p)
        if 4 not in atoms or 5 not in atoms or 7 not in atoms:
            print(f"{arm}: {os.path.basename(p)} missing residue 4/5/7 on chain C")
            continue
        p4, p5, p7 = atoms[4], atoms[5], atoms[7]
        p4_atom = p4.get("O3P") or p4.get("OP3") or p4.get("OG")
        p5_atom = p5.get("NE")
        if p4_atom is None or p5_atom is None or "CA" not in p4 or "CA" not in p7:
            print(f"{arm}: {os.path.basename(p)} missing expected atom "
                  f"(P4 has {sorted(p4)}, P5 has {sorted(p5)})")
            continue
        p45s.append(dist(p4_atom, p5_atom))
        p47s.append(dist(p4["CA"], p7["CA"]))
    if p45s:
        print(f"{arm}: n={len(p45s)}  P4-P5 mean={sum(p45s)/len(p45s):.3f} A "
              f"(samples: {[round(x,3) for x in p45s]})  "
              f"P4-P7 mean={sum(p47s)/len(p47s):.3f} A (samples: {[round(x,3) for x in p47s]})")

print(f"\nreference targets -- SER-native: {ser_native}   SEP-native: {sep_native}")
print("arms A and C restrain toward a target matching their own input chemistry;")
print("arms B and D restrain toward the OTHER chemistry's target (the mismatched test).")
PYEOF

echo
echo "######## done rc=$rc  $(date)"
exit "$rc"
