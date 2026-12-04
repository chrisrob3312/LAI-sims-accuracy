#!/bin/bash
#SBATCH --job-name=rescore_chip
#SBATCH --partition=atkinson
#SBATCH --nodelist=mhgcp-a01
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
# ============================================================================
# rescore_chip_long.sbatch
#
# Regenerate the two chip arms' per-haplotype tables for one cohort.
#
# Why they are missing. finalize_pilot.sbatch used to point the chip arms'
# OUTDIR at /tmp/accuracy_chip_gsa_final_$$ and /tmp/accuracy_flare_chip_final_$$.
# Only the small review TSVs are copied into the repo, so accuracy_long.tsv,
# the tract tables and the bootstrap draws were discarded when the job ended.
# The four WGS arms kept theirs under 04_accuracy*; the four chip arms have
# none, which blocks the per-haplotype comparison with Honorato-Mauer et al.
# Fixed in finalize_pilot.sbatch; this backfills what the old runs threw away.
#
# This re-runs the SCORER ONLY. It reads the .Lat3 files the callers already
# wrote and does not touch them, so it is cheap next to a caller run.
#
# The review TSVs it writes are byte-identical to the committed ones unless
# something upstream changed -- worth checking with `git diff` afterwards,
# since a difference would mean the inputs moved.
#
# Submit one cohort per job:
#   ADMIX_POP=Brasa   GEN=12 sbatch rescore_chip_long.sbatch
#   ADMIX_POP=MexLike GEN=16 sbatch rescore_chip_long.sbatch
# ============================================================================
set -euo pipefail

REPO_DIR="${REPO_DIR:-/storage/atkinson/home/magyar/LAI-sims-accuracy}"
PROJECT_ROOT="${PROJECT_ROOT:-/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank}"
ADMIX_POP="${ADMIX_POP:-Brasa}"
GEN="${GEN:-12}"
CHIP_NAME="${CHIP_NAME:-gsa_jessica}"
RESULT_SUFFIX="${RESULT_SUFFIX:-}"
[ "$ADMIX_POP" = MexLike ] && RESULT_SUFFIX="${RESULT_SUFFIX:-_MexLike}"

echo "[rescore_chip] $ADMIX_POP gen$GEN  started $(date -u +%FT%TZ)"

# Environment: errexit and nounset off around the profile, as in
# finalize_pilot.sbatch -- a .bashrc that reads an unset $PS1 aborts the whole
# script under `set -u`, and `|| true` does not catch it.
set +eu
module load anaconda3/2024.06 || true
# shellcheck disable=SC1091
source "$(conda info --base)/etc/profile.d/conda.sh" || true
conda activate shapeit5 || true
set -eu
unset PYTHONHOME PYTHONPATH || true
echo "conda:   ${CONDA_DEFAULT_ENV:-none}"
command -v Rscript > /dev/null || { echo "ERROR: no Rscript in this env" >&2; exit 1; }

CHIP_WD="${PROJECT_ROOT}/03_rfmix/chip_${CHIP_NAME}/${ADMIX_POP}/gen${GEN}"
FLARE_CHIP_WD="${PROJECT_ROOT}/03_flare_${CHIP_NAME}/${ADMIX_POP}/gen${GEN}/lat3"

score () {
    local wd="$1" out="$2" review="$3"
    [ -d "$wd" ] || { echo "SKIP: $wd does not exist"; return 0; }
    local n; n=$(ls "$wd"/*.Lat3 2> /dev/null | wc -l)
    echo
    echo "--- $review  ($n .Lat3 in $wd) ---"
    [ "$n" -gt 0 ] || { echo "SKIP: no .Lat3 to score"; return 0; }
    mkdir -p "$out" "$review/plots"
    PROJECT_ROOT="$PROJECT_ROOT" ADMIX_POP="$ADMIX_POP" GEN="$GEN" \
        WORKDIR="$wd" OUTDIR="$out" REVIEW_DIR="$review" \
        bash "${REPO_DIR}/run_accuracy_pilot.sh"
    echo "  accuracy_long.tsv: $(wc -l < "${out}/accuracy_long.tsv") lines"
}

score "$CHIP_WD" \
      "${PROJECT_ROOT}/04_accuracy_chip_${CHIP_NAME}${RESULT_SUFFIX}" \
      "${REPO_DIR}/results/accuracy_pilot_chip_gsa${RESULT_SUFFIX}"

score "$FLARE_CHIP_WD" \
      "${PROJECT_ROOT}/04_accuracy_flare_chip_${CHIP_NAME}${RESULT_SUFFIX}" \
      "${REPO_DIR}/results/accuracy_pilot_flare_chip_gsa${RESULT_SUFFIX}"

echo
echo "[rescore_chip] DONE at $(date -u +%FT%TZ)"
echo "Check nothing moved upstream:  cd ${REPO_DIR} && git diff --stat results/"
echo "An empty diff is the expected result."
