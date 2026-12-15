#!/usr/bin/env bash
# AlphaFold 3 setup. LOGIN NODE ONLY -- compute nodes have no outbound network.
#
# AF3 is the fourth arm of the cross-model benchmark. Its inputs are built by
# scripts/af3_build_inputs.py from the SAME Protenix JSONs that Mol-1 reuses, so
# all four models see byte-identical sequences, chain order and declared
# chemistry. See that script's header for the four schema differences.
#
# ############################################################################
# THE WEIGHTS ARE A HARD BLOCKER AND THIS SCRIPT CANNOT REMOVE IT.
#
# AlphaFold 3 model parameters are NOT downloadable. Per
# github.com/google-deepmind/alphafold3 WEIGHTS_TERMS_OF_USE.md they may only be
# used if received DIRECTLY from Google DeepMind, are limited to non-commercial
# use by or on behalf of a non-commercial organisation, and MAY NOT be
# redistributed outside the receiving organisation. Verified 2026-12-15; no
# change found for 2026.
#
# So this cannot be automated. A named person at the institution must request
# access (subject line per DeepMind's instructions, e.g. "AlphaFold 3 | Request
# to access model parameters"), and the grant is at their discretion.
#
# Two consequences worth stating before anyone plans around AF3:
#   * Redistribution is prohibited, so the weights cannot be copied into
#     $WORK by a third party or shared between groups. The grant has to cover
#     whoever runs it here.
#   * Outputs may not be used to train structure-prediction models. That does
#     NOT affect scoring AF3 against our crystals, but it does forbid using AF3
#     predictions as fine-tuning targets for Boltz.
#
# PROTENIX IS THE STAND-IN THAT ALREADY RAN. Protenix is an open AF3
# reproduction, and reports/RESULT_crossmodel_miniesm.md already shows an
# AF3-style model folding the groove better than Boltz while still barely
# reading the phosphate. So the cross-model question is not blocked on AF3; AF3
# would confirm it on the original weights rather than a reproduction.
# ############################################################################
set -euo pipefail
cd "$WORK/mhc1-boltz"

AF3_WEIGHTS="${AF3_WEIGHTS:-$WORK/assets/af3}"
if [ ! -d "$AF3_WEIGHTS" ] || [ -z "$(ls -A "$AF3_WEIGHTS" 2>/dev/null)" ]; then
  echo "!! No AF3 parameters at $AF3_WEIGHTS."
  echo "!! They must be requested from Google DeepMind by a named person at the"
  echo "!! institution and cannot be fetched by this script. Set AF3_WEIGHTS to"
  echo "!! the directory once granted. Nothing was installed."
  exit 3
fi
echo "AF3 parameters found at $AF3_WEIGHTS"

ENV="$WORK/envs/af3"
if [ ! -d "$ENV" ]; then
  python3 -m venv "$ENV"
  "$ENV/bin/pip" install -q --upgrade pip
  "$ENV/bin/pip" install -q "jax[cuda12]" dm-haiku  # AF3 pins its own; see upstream docs
  echo "created $ENV"
else
  echo "$ENV already exists; not touching it"
fi

python3 -I scripts/af3_build_inputs.py --out runs/af3/inputs
echo "inputs built under runs/af3/inputs; run scripts/ls6_af3.slurm next"
