#!/bin/bash
#SBATCH --job-name=score_common
#SBATCH --partition=atkinson
#SBATCH --nodelist=mhgcp-a01
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
# ============================================================================
# score_common_sites.sbatch
#
# Re-score the finished grid with RFMix and FLARE restricted to the SAME
# markers, so the caller comparison becomes like-for-like.
#
# The problem it fixes: FLARE's min-mac=50 drops reference markers below a
# minor-allele count of 50, so FLARE is scored on 15-23% of RFMix's
# whole-genome calls, and on steadily MORE sites as the reference panel grows
# (212.1M calls at HGDP n=31 through 326.6M at PEL+EAS n=587). RFMix is scored
# on an identical site set for every panel. Until both are cut to their common
# markers, neither RFMix-against-FLARE nor FLARE-across-panels means what it
# looks like.
#
# What it does, per cohort:
#   1. scripts/common-sites.sh  -> the per-combo intersections
#   2. accuracy_v2.R four times (RFMix/FLARE x WGS/chip) with SITES_DIR set
#
# Results go to results/accuracy_pilot*_common<suffix>/ so NOTHING overwrites
# the full-site tables -- both sets are reported side by side.
#
# Submit one cohort per job:
#   ADMIX_POP=Brasa   GEN=12 TRACK=NAT    sbatch score_common_sites.sbatch
#   ADMIX_POP=MexLike GEN=16 TRACK=NATMXB sbatch score_common_sites.sbatch
# ============================================================================
set -euo pipefail

REPO_DIR="${REPO_DIR:-/storage/atkinson/home/magyar/LAI-sims-accuracy}"
PROJECT_ROOT="${PROJECT_ROOT:-/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank}"
ADMIX_POP="${ADMIX_POP:-Brasa}"
GEN="${GEN:-12}"
TRACK="${TRACK:-NAT}"
CHIP_NAME="${CHIP_NAME:-gsa_jessica}"
# Brasa writes results/accuracy_pilot*, MexLike results/accuracy_pilot*_MexLike
RESULT_SUFFIX="${RESULT_SUFFIX:-}"
[ "$ADMIX_POP" = MexLike ] && RESULT_SUFFIX="${RESULT_SUFFIX:-_MexLike}"
SITES_ROOT="${SITES_ROOT:-${PROJECT_ROOT}/04_common_sites/${ADMIX_POP}/gen${GEN}}"

echo "==================================================================="
echo "[score_common] $ADMIX_POP gen$GEN track $TRACK  started $(date -u +%FT%TZ)"
echo "==================================================================="

# --- environment ---------------------------------------------------------
# Same recipe as finalize_pilot.sbatch: errexit and nounset OFF around the
# profile, because a .bashrc that reads an unset $PS1 aborts the whole script
# under `set -u` and `|| true` does not catch it (job 3799916 died in one
# second with empty logs that way).
set +eu
module load anaconda3/2024.06 || true
# shellcheck disable=SC1091
source "$(conda info --base)/etc/profile.d/conda.sh" || true
conda activate shapeit5 || true
set -eu
unset PYTHONHOME PYTHONPATH || true
echo "conda:   ${CONDA_DEFAULT_ENV:-none}"
echo "Rscript: $(command -v Rscript || echo MISSING)"
command -v Rscript > /dev/null || { echo "ERROR: no Rscript in this env" >&2; exit 1; }

# --- 1. the common-site lists -------------------------------------------
echo
echo "--- step 1/2: building common-site lists ---"
PROJECT_ROOT="$PROJECT_ROOT" ADMIX_POP="$ADMIX_POP" GEN="$GEN" TRACK="$TRACK" \
    CHIP_NAME="$CHIP_NAME" OUT_ROOT="$SITES_ROOT" \
    bash "${REPO_DIR}/scripts/common-sites.sh"

for d in "${SITES_ROOT}/wgs" "${SITES_ROOT}/chip"; do
    n=$(ls "$d"/*.pos 2> /dev/null | wc -l)
    echo "  $d: $n site lists"
    [ "$n" -gt 0 ] || { echo "ERROR: no site lists in $d -- nothing to score" >&2; exit 2; }
done

# --- 2. re-score all four arms on those sites ----------------------------
echo
echo "--- step 2/2: scoring on common sites ---"
RFMIX_WGS="${PROJECT_ROOT}/03_rfmix/${ADMIX_POP}/gen${GEN}"
RFMIX_CHIP="${PROJECT_ROOT}/03_rfmix/chip_${CHIP_NAME}/${ADMIX_POP}/gen${GEN}"
FLARE_WGS="${PROJECT_ROOT}/03_flare/${ADMIX_POP}/gen${GEN}/lat3"
FLARE_CHIP="${PROJECT_ROOT}/03_flare_${CHIP_NAME}/${ADMIX_POP}/gen${GEN}/lat3"

score () {
    local tag="$1" wd="$2" sites="$3"
    local out="${PROJECT_ROOT}/04_accuracy_${tag}_common${RESULT_SUFFIX}"
    local review="${REPO_DIR}/results/accuracy_pilot_${tag}_common${RESULT_SUFFIX}"
    echo
    echo "  [$tag] WORKDIR=$wd"
    echo "  [$tag] SITES_DIR=$sites"
    echo "  [$tag] -> $review"
    mkdir -p "$out" "$review"
    PROJECT_ROOT="$PROJECT_ROOT" ADMIX_POP="$ADMIX_POP" GEN="$GEN" \
        WORKDIR="$wd" OUTDIR="$out" SITES_DIR="$sites" \
        REVIEW_DIR="$review" \
        bash "${REPO_DIR}/run_accuracy_pilot.sh"
}

score rfmix_wgs  "$RFMIX_WGS"  "${SITES_ROOT}/wgs"
score rfmix_chip "$RFMIX_CHIP" "${SITES_ROOT}/chip"
score flare_wgs  "$FLARE_WGS"  "${SITES_ROOT}/wgs"
score flare_chip "$FLARE_CHIP" "${SITES_ROOT}/chip"

echo
echo "==================================================================="
echo "[score_common] DONE at $(date -u +%FT%TZ)"
echo "Results (NOT committed by this job -- review, then commit):"
ls -d "${REPO_DIR}/results/accuracy_pilot_"*"_common${RESULT_SUFFIX}" 2>/dev/null || true
echo "==================================================================="
