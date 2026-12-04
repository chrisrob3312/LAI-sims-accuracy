#!/bin/bash
#SBATCH --job-name=confusion
#SBATCH --partition=atkinson
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
# ============================================================================
# confusion_matrix.sbatch
#
# Per-ancestry confusion matrices for every arm of one cohort.
#
# Not on the login node: the first attempt was OOM-killed there on the
# PEL + EAS arm. RFMix writes a column for every haplotype including the
# reference ones, so that arm's .Lat3 is 1,526 columns wide. The reader now
# keeps only the 60 admixed columns, which brings a chromosome down to about
# 110 MB, but the files are still several GB of text to stream.
#
# Answers what the pooled summary cannot: which true ancestry each wrong call
# came from. Decomposing the pooled counts gave different answers in the two
# cohorts, and Honorato-Mauer et al. 2025 report EUR predominating, so this
# settles it by counting truth-by-call pairs.
#
#   ADMIX_POP=Brasa   GEN=12 TRACK=NAT    sbatch confusion_matrix.sbatch
#   ADMIX_POP=MexLike GEN=16 TRACK=NATMXB sbatch confusion_matrix.sbatch
#
# Once the 2 x 2 fill-in run lands, the other two cells are the same command
# with the other TRACK.
# ============================================================================
set -euo pipefail

REPO_DIR="${REPO_DIR:-/storage/atkinson/home/magyar/LAI-sims-accuracy}"
PROJECT_ROOT="${PROJECT_ROOT:-/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank}"
ADMIX_POP="${ADMIX_POP:-Brasa}"
GEN="${GEN:-12}"
TRACK="${TRACK:-NAT}"
CHIP_NAME="${CHIP_NAME:-gsa_jessica}"
PANELS="${PANELS:-NAT_HGDP NAT_HGDPMXB NAT_HGDPMXB_FULL NAT_HOMOG NAT_PEL NAT_PEL_EAS}"
OUT_DIR="${OUT_DIR:-${REPO_DIR}/results/tables/confusion}"

echo "[confusion] $ADMIX_POP gen$GEN track $TRACK  started $(date -u +%FT%TZ)"

# errexit and nounset off around the profile, as elsewhere: a .bashrc that
# reads an unset $PS1 aborts the script under `set -u`.
set +eu
module load anaconda3/2024.06 || true
# shellcheck disable=SC1091
source "$(conda info --base)/etc/profile.d/conda.sh" || true
conda activate shapeit5 || true
set -eu
unset PYTHONHOME PYTHONPATH || true
python3 -c "import numpy" || { echo "ERROR: numpy missing in this env" >&2; exit 1; }

SIM_DIR="${PROJECT_ROOT}/02_simulations/${ADMIX_POP}/gen${GEN}"
mkdir -p "$OUT_DIR"

run () {
    local tag="$1" wd="$2"
    [ -d "$wd" ] || { echo "SKIP $tag: $wd missing"; return 0; }
    echo
    echo "--- $tag ($wd) ---"
    ADMIX_POP="$ADMIX_POP" python3 -I "${REPO_DIR}/scripts/confusion-matrix.py" \
        --sim-dir "$SIM_DIR" --workdir "$wd" \
        --track "$TRACK" --gen "$GEN" --panels $PANELS \
        --label "${ADMIX_POP} ${TRACK} ${tag}" \
        --out "${OUT_DIR}/confusion_${ADMIX_POP}_${TRACK}_${tag}.tsv"
}

run rfmix_wgs  "${PROJECT_ROOT}/03_rfmix/${ADMIX_POP}/gen${GEN}"
run rfmix_chip "${PROJECT_ROOT}/03_rfmix/chip_${CHIP_NAME}/${ADMIX_POP}/gen${GEN}"
run flare_wgs  "${PROJECT_ROOT}/03_flare/${ADMIX_POP}/gen${GEN}/lat3"
run flare_chip "${PROJECT_ROOT}/03_flare_${CHIP_NAME}/${ADMIX_POP}/gen${GEN}/lat3"

echo
echo "[confusion] DONE at $(date -u +%FT%TZ)"
ls -la "$OUT_DIR"
