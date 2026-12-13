#!/bin/bash
#----------------------------------------------------------------------------
# THE CAUSAL TEST of chemical conditioning. See
# scripts/chem_intervention_build.py for the design and why it uses the
# prediction path rather than npz surgery.
#
# Seven arms x two checkpoints, same MHC, same b2m, same peptide backbone
# sequence, differing only in the modification at peptide position 4 (and 6).
# Compared PREDICTION AGAINST PREDICTION, so no ground truth enters and there is
# nothing to leak.
#
# COST. 14 predictions, 5 diffusion samples each, 200 sampling steps, ~500
# tokens. Single GPU, a few minutes each. This is the cheapest decisive
# experiment in the project and it has been on the list for days.
#
# THE SETTINGS, and why each one:
#   --seed 20261208      the sampler is otherwise unseeded, and this experiment
#                        reads off DIFFERENCES between arms. Unseeded, the
#                        arm-to-arm difference is confounded with run-to-run
#                        noise, which on this dataset is a per-record median of
#                        ~0.08 A same-recipe seed spread -- the same size as the
#                        effect being looked for. (Formerly cited 0.171 A: an
#                        unpaired estimand and an acknowledged upper bound.)
#                        Every arm gets the SAME seed, so the noise is common.
#   --diffusion_samples 5
#                        enough to measure the within-arm spread, which is the
#                        only yardstick that makes a between-arm difference
#                        meaningful. Within-record 3-sample spread on this
#                        dataset is 0.26-0.63 A.
#   --no_potentials      steering is an inference-time trick that is OFF in
#                        every training and validation run here
#                        (steering_args.fk_steering: false). Leaving it on would
#                        make these predictions incomparable with everything
#                        else, and could itself move the peptide.
#   --output_format pdb  so the analysis script needs no CIF parser. Fixed-column
#                        PDB is parsed in 20 lines with no dependency that might
#                        differ between the login node and the compute node.
#   --recycling_steps 3  matches validation_args.recycling_steps.
#   --sampling_steps 200 matches validation_args.sampling_steps.
#
# NOTE ON THE FINE-TUNED CHECKPOINT. runs/ls6_msa_abrupt/last.ckpt holds ZERO
# confidence_module keys -- every fine-tune here trained with
# confidence_prediction false. Checked 2026-11-30 by reading the checkpoint
# pickles.
#
# CORRECTED 2026-12-09. The note here used to predict that Boltz would load
# with strict=False, attach a randomly initialised confidence head, and emit
# confidence numbers that looked like data. That is NOT what happens. The
# module is not constructed at all, so the forward pass never produces the
# keys and predict_step raises
#     KeyError: 'complex_plddt'
# at model.py:1198, AFTER the diffusion has already run. That is why the
# abrupt1 arm of job 3661154 produced zero structures while the pre arm
# produced all 35, and why eval 3660868 dumped epr_pre and not epr_abrupt1.
# The failure is loud rather than silent, which is the better outcome: there
# was never any garbage confidence to mistake for data.
#
# Fixed by --no_confidence_summary, our patch to boltz main.py (item 10 of
# reports/UPSTREAM_PATCHES.md), passed ONLY for fine-tuned checkpoints so the
# pretrained arm keeps its confidence and its sample ranking. The fine-tune
# arms therefore have NO ranking -- use best-of-N, never "top-1", for those.
#
# THAT FLAG ALONE WAS NOT ENOUGH, found by audit before this job ran.
# data/write/writer.py:76 read prediction["confidence_score"] unconditionally,
# OUTSIDE any guard, so the flag merely moved the crash from
# KeyError: 'complex_plddt' to KeyError: 'confidence_score' -- still after the
# full diffusion, still zero files written. Both are now patched (items 10 and
# 11 of reports/UPSTREAM_PATCHES.md). With confidence off, _model_N means
# "Nth sample generated", NOT "Nth best".
#
# USAGE
#   sbatch scripts/ls6_chem_intervention.slurm
#----------------------------------------------------------------------------

#SBATCH -J mhc1-chem
#SBATCH -o logs/chem.%j.out
#SBATCH -e logs/chem.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
source "$REPO/scripts/ls6_env.sh"
source "$REPO/.venv-ls6/bin/activate"
ls6_env_report

# FAIL FAST on the predict path's import-time dependencies. boltz-src is
# installed with --no-deps (scripts/ls6_setup.sh), so click, requests and
# biopython are not pulled in, and hydra-based TRAINING never imports them --
# their absence is invisible until exactly this script runs. Job 3655597 burned
# a queue slot discovering that five times in a row, one ModuleNotFoundError per
# arm, because the failure is per-`boltz predict`-call rather than up front.
#
# Checking here costs two seconds and turns 14 silent failures into one clear
# message. `Bio` comes from `biopython`; do NOT `pip install Bio`, which is a
# different and much heavier package.
if ! python3 -c "from boltz.main import cli" 2>/dev/null; then
    echo "!! the boltz predict CLI cannot import. Missing module:"
    python3 -c "from boltz.main import cli" 2>&1 | tail -3
    echo "!! fix on a LOGIN node (compute nodes have no outbound network):"
    echo "!!   source scripts/ls6_env.sh && source .venv-ls6/bin/activate"
    echo "!!   pip install click requests biopython"
    exit 1
fi
echo "predict CLI imports: OK"

SEED="${CHEM_SEED:-20261208}"
SAMPLES="${CHEM_SAMPLES:-5}"
IN="${CHEM_IN:-data/chem_intervention}"
OUT="${CHEM_OUT:-runs/chem_intervention}"

# WHICH DIFFUSION SAMPLER. `boltz predict` and the hydra training/eval path build
# the model from different sources and disagree on FIVE parameters, not one:
#   predict : rho=8  gamma_0=0.605  gamma_min=1.107  noise_scale=0.901  step_scale=1.638
#   hydra   : rho=7  gamma_0=0.8    gamma_min=1.0    noise_scale=1.0    step_scale=1.0
# Only step_scale was ever exposed on the CLI, so the obvious "--step_scale 1.0"
# fix matches ONE of five and leaves the run just as incomparable while looking
# fixed. --sampler_preset (our patch, item 12 of UPSTREAM_PATCHES.md) switches all
# five together for that reason.
#
# Default stays `predict` deliberately. Every chem number already on record was
# produced under `predict`, and all of its comparisons are arm-vs-arm WITHIN that
# one path, which is valid. Flipping the default would silently invalidate those
# instead of extending them. Set SAMPLER_PRESET=hydra only for a run whose numbers
# must line up against a hydra eval, and do not pool the two -- the provenance
# stamp written below exists to make such pooling fail loudly rather than quietly.
SAMPLER_PRESET="${SAMPLER_PRESET:-predict}"

# Checkpoints. Named, so the analysis can key on the name.
CKPTS=(
  "pre:$REPO/data/assets/boltz1_conf.ckpt"
  "abrupt1:$REPO/runs/ls6_msa_abrupt/last.ckpt"
)
[ -n "${CHEM_CKPTS:-}" ] && read -r -a CKPTS <<< "$CHEM_CKPTS"

# Build the inputs here rather than committing generated YAML, so the sequences
# always come from the current chain_selection.json.
python3 scripts/chem_intervention_build.py --out "$IN" || exit 1

echo "=============================================================="
echo " chemical conditioning intervention"
echo "   inputs  : $IN"
echo "   out     : $OUT"
echo "   seed    : $SEED   samples: $SAMPLES"
echo "   sampler : $SAMPLER_PRESET"
echo "   typing  : ${BOLTZ_PARENT_TYPING:-off}"
echo "   started : $(date)"
echo "=============================================================="

rc_all=0
for spec in "${CKPTS[@]}"; do
    cname=${spec%%:*}; ckpt=${spec#*:}
    if [ ! -f "$ckpt" ]; then
        echo "!! $cname: no checkpoint at $ckpt"; rc_all=1; continue
    fi
    for yaml in "$IN"/*.yaml; do
        arm=$(basename "$yaml" .yaml)
        # CHEM_ARMS restricts the run to named arms. Without it, raising
        # CHEM_SAMPLES to re-run ONE contrast at higher n forces every other arm
        # to report "only k/N present, REDOING" and overwrite results that
        # current reports depend on. That is an irreversible cost for an
        # unrelated experiment, so the filter exists to make a targeted rerun
        # cheap instead. Empty or unset means every arm, as before.
        if [ -n "${CHEM_ARMS:-}" ]; then
            case " $CHEM_ARMS " in
                *" $arm "*) ;;
                *) continue ;;
            esac
        fi
        dest="$OUT/${cname}/${arm}"
        # Count, do not just test for existence. The old guard tested for ANY
        # .pdb, so an arm killed at the wall mid-write -- the writer emits the
        # samples one at a time -- would be skipped as "already done" on the
        # resume pass, silently mixing a k<SAMPLES arm into an analysis that
        # pools arms. Found by audit before the n=20 rerun.
        have=$(compgen -G "$dest/boltz_results_*/predictions/*/*.pdb" 2>/dev/null | wc -l | tr -d " ")
        if [ "${have:-0}" -ge "$SAMPLES" ]; then
            echo "== $cname/$arm: $have/$SAMPLES already there, skipping"; continue
        elif [ "${have:-0}" -gt 0 ]; then
            echo "== $cname/$arm: only $have/$SAMPLES present, REDOING"
        fi
        mkdir -p "$dest"
        # Provenance stamp. An RMSD is meaningless without the sampler that
        # produced it, and a directory of .pdb files carries no such record.
        # scripts/chem_effect_vectors.py refuses to pool arms whose stamps
        # disagree, which is what turns this from a comment into a safeguard.
        python3 - "$dest/PROVENANCE.json" "$SAMPLER_PRESET" "$cname" "$arm" \
                 "$SEED" "$SAMPLES" "${BOLTZ_PARENT_TYPING:-off}" <<'PROV'
import json, os, sys
dest, preset, cname, arm, seed, samples, typing = sys.argv[1:8]
fives = {
    "predict": dict(rho=8, gamma_0=0.605, gamma_min=1.107,
                    noise_scale=0.901, step_scale=1.638),
    "hydra":   dict(rho=7, gamma_0=0.8, gamma_min=1.0,
                    noise_scale=1.0, step_scale=1.0),
}[preset]
# parent_typing belongs in the stamp for exactly the reason the sampler does:
# off/treatment/sham arms are byte-identical on disk apart from the coordinates,
# so pooling two of them would look like extra samples of one arm rather than a
# comparison, and nothing downstream could tell. chem_effect_vectors.py refuses
# to pool arms whose stamps disagree.
json.dump({"code_path": "boltz predict CLI", "sampler_preset": preset,
           "diffusion_params": fives, "checkpoint_name": cname, "arm": arm,
           "seed": int(seed), "diffusion_samples": int(samples),
           "parent_typing": typing,
           "potentials": os.environ.get("CHEM_POTENTIALS", "off"),
           "recycling_steps": 3, "sampling_steps": 200},
          open(dest, "w"), indent=2, sort_keys=True)
PROV
        echo
        echo "---- $cname / $arm ($(date +%H:%M:%S))"
        # Fine-tunes have no trained confidence module; see the note at the top.
        conf_flag=""
        if [ "$cname" != "pre" ]; then conf_flag="--no_confidence_summary"; fi
        # STEERING POTENTIALS. Default stays off so every number already on
        # record stays reproducible -- but off is NOT upstream's default:
        # BoltzSteeringParams() has fk_steering=True and guidance_update=True,
        # and main.py:801-803 disables them ONLY when --no_potentials is given.
        #
        # This matters more than a flag should. rdkit_bounds_constraints -- which
        # carry the OG-P ester bound for a phosphoserine -- are consumed in
        # exactly ONE place, model/potentials/potentials.py. With --no_potentials
        # they are parsed, carefully remapped by the parent-typing patch, and then
        # never applied. So the 20/20 phosphate detachment in the typed arms
        # (RESULT_typing_detaches_phosphate.md) was measured with the one
        # mechanism that could hold the phosphate on switched off.
        # CHEM_POTENTIALS=on tests whether that result is an artefact of this flag.
        #
        # NOTE (keyed-noise state, 2026-12-13): fk_steering also RESAMPLES and
        # permutes trajectory rows mid-run, so CHEM_POTENTIALS=on is mutually
        # exclusive with BOLTZ_KEYED_NOISE=1. patches/keyed_noise_patch.py
        # refuses that combination rather than silently decoupling a paired run.
        pot_flag="--no_potentials"
        if [ "${CHEM_POTENTIALS:-off}" = "on" ]; then pot_flag=""; fi
        boltz predict "$yaml" $conf_flag \
            --out_dir "$dest" \
            --checkpoint "$ckpt" \
            --cache "$REPO/data/assets/boltz_cache" \
            --devices 1 \
            --accelerator gpu \
            --recycling_steps 3 \
            --sampling_steps 200 \
            --diffusion_samples "$SAMPLES" \
            --output_format pdb \
            $pot_flag \
            --seed "$SEED" \
            --num_workers 2 \
            --override \
            --sampler_preset "$SAMPLER_PRESET" \
            || { echo "!! $cname/$arm failed"; rc_all=1; }
    done
done

echo
echo "=============================================================="
echo " finished: $(date)   rc=$rc_all"
echo " analyse with: python3 -I scripts/chem_effect_vectors.py --root $OUT/pre"
echo "=============================================================="
exit $rc_all
