#!/usr/bin/env bash
# =============================================================================
# resubmit_flare.sh -- the FLARE arms of the 3-way rerun, queued again with
# the fixed script, and the finalize jobs split so the RFMix results do not
# wait on FLARE.
#
# Written 30 Nov 2026. The FLARE arrays submit_publication_rerun.sh queued on
# 30 Nov (Brazilian-like 3790257-3790260, Mexican-like 3790267-3790270) run the
# script as it was at submit time (sbatch keeps a copy), and that script could
# not finish a task: the .haps -> VCF step failed on 2b's .haps, the genetic
# map was not in FLARE's PLINK layout, and the chip crop asked for "chr"
# contigs in a bare-contig panel. Each cohort's finalize waited on all eight
# of its arrays (afterok), so the failing FLARE tasks held back the RFMix
# results as well.
#
# Cancel those first (the old FLARE arrays and both finalize jobs); this
# script refuses while any 3b_flare or finalize_pilot job is queued. Then it
# submits, per cohort:
#   the four FLARE arrays (WGS and GSA chip, main panels and NAT_HOMOG) on the
#     RFMix arrays' task grid; no dependency, since 2b has finished (its
#     .haps/.sample for chr1-22 are checked first)
# and four finalize jobs, one after another (afterany: each commits and
# pushes from this one checkout):
#   F1 Brazilian-like, RFMix only  after its RFMix arrays (afterok)
#   F2 Mexican-like,   RFMix only  after its RFMix arrays and F1
#   F3 Brazilian-like, with FLARE  after its FLARE arrays and F2
#   F4 Mexican-like,   with FLARE  after its FLARE arrays and F3
# F1 and F2 depend on nothing FLARE does, so a FLARE failure can no longer
# hold back the RFMix tables.
#
# Usage (the RFMix array ids of each cohort, colon-separated):
#   RFMIX_Brasa=3790253:3790254:3790255:3790256 \
#   RFMIX_MexLike=3790263:3790264:3790265:3790266 \
#   DRY_RUN=1 ./resubmit_flare.sh      # checks + the sbatch lines, nothing queued
#   (the same without DRY_RUN=1 queues them)
# =============================================================================
set -uo pipefail

REPO_DIR="${REPO_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
PROJECT_ROOT="${PROJECT_ROOT:-/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank}"
THROTTLE="${THROTTLE:-15}"
DRY_RUN="${DRY_RUN:-}"
COHORTS="${COHORTS:-Brasa:12:NAT MexLike:16:NATMXB}"
CHIP_NAME="${CHIP_NAME:-gsa_jessica}"
CHIP_SNPS_TPL="${CHIP_SNPS_TPL:-${REPO_DIR}/reference_ids/chip_gsa_jessica/chr%d.snps}"
cd "$REPO_DIR" || exit 2

die () { echo "[resubmit-flare] FATAL: $*" >&2; exit 2; }

# The same submit as submit_publication_rerun.sh: the id is parsed from
# stdout, stderr (this cluster's informational job_submit line) is shown, a
# refused sbatch is retried and then stops the run, a successful one is never
# retried.
submit () {
    local label="$1" args="$2" script="$3"
    local line=(sbatch --parsable $args "$script")
    echo >&2
    echo ">>> [${label}]  ${line[*]}" >&2
    if [[ -n "$DRY_RUN" ]]; then
        echo "        (dry run -- not submitted)" >&2
        echo "DRY_${label}"
        return 0
    fi
    local jid="" attempt out rc errf
    for attempt in 1 2 3 4 5; do
        errf=$(mktemp)
        out=$("${line[@]}" 2> "$errf"); rc=$?
        [[ -s "$errf" ]] && sed 's/^/        /' "$errf" >&2
        rm -f "$errf"
        jid=$(printf '%s\n' "$out" | awk -F';' '$1 ~ /^[0-9]+$/ {id = $1} END {print id}')
        [[ $rc -eq 0 && -n "$jid" ]] && break
        if [[ $rc -eq 0 ]]; then
            die "sbatch exited 0 for [${label}] but printed no job id ('${out}'). A job MAY be queued: check squeue."
        fi
        jid=""
        echo "        sbatch failed (exit ${rc}, attempt ${attempt}/5); retrying in $((attempt * 20))s" >&2
        sleep $((attempt * 20))
    done
    [[ -n "$jid" ]] || die "could not submit [${label}]. Jobs queued above stay queued; note their ids before re-running."
    echo "        submitted as job ${jid}" >&2
    echo "$jid"
}

echo "=========================================================="
echo "resubmit-flare: REPO_DIR=${REPO_DIR}"
echo "                PROJECT_ROOT=${PROJECT_ROOT}"
echo "                DRY_RUN=${DRY_RUN:-off}"
echo "=========================================================="

# --- 1. the fixed scripts are the ones on disk -------------------------------
# The fix writes the target VCF with awk; the old script called
# bcftools convert --hapsample2vcf. sbatch copies the script at submit time,
# so what is on disk now is what the new arrays will run.
if grep -q -E '^[[:space:]]*bcftools convert --hapsample2vcf' 3b_flare_wgs-jointcall_clm.sh; then
    die "3b_flare_wgs-jointcall_clm.sh is the pre-30-Nov script (still converts with --hapsample2vcf). git pull first."
fi
grep -q '^GT_REPORT=' 3b_flare_wgs-jointcall_clm.sh || die "3b_flare_wgs-jointcall_clm.sh lacks the 30 Nov target-VCF step. git pull first."
grep -q '^PLINK_MAP=' 3b_flare_wgs-jointcall_clm.sh || die "3b_flare_wgs-jointcall_clm.sh lacks the PLINK map step. git pull first."
grep -q 'not on a numbered autosome' scripts/flare-to-lat3.py || die "scripts/flare-to-lat3.py is the pre-30-Nov converter. git pull first."
echo "[check] 3b_flare_wgs-jointcall_clm.sh and scripts/flare-to-lat3.py are the fixed versions"

# --- 2. nothing of the old submission is still queued ------------------------
if command -v squeue > /dev/null; then
    _q=$(squeue -a -h -u "${USER:-$(id -un)}" -o '%A %j %T' | awk '$2 == "3b_flare" || $2 == "finalize_pilot"' | sort -u)
    if [[ -n "$_q" ]]; then
        echo "[check] still queued from the earlier submission:" >&2
        sed 's/^/            /' <<< "$_q" >&2
        if [[ -n "$DRY_RUN" ]]; then
            echo "[check] DRY RUN: a real run REFUSES until these are cancelled" >&2
        else
            die "cancel them first (scancel <id> ...), then re-run"
        fi
    else
        echo "[check] no 3b_flare or finalize_pilot job queued"
    fi
fi

# --- 3. the panels, as the 3b scripts build their default list ---------------
MAIN_PANELS="NAT_HGDP"
[[ -s reference_ids/pel_rfmix.txt     ]] && MAIN_PANELS="${MAIN_PANELS} NAT_PEL"
[[ -s reference_ids/pel_eas_rfmix.txt ]] && MAIN_PANELS="${MAIN_PANELS} NAT_PEL_EAS"
MAIN_PANELS="${MAIN_PANELS} NAT_HGDPMXB NAT_HGDPMXB_FULL"
[[ -s "$(printf "$CHIP_SNPS_TPL" 22)" ]] || die "no chip site list $(printf "$CHIP_SNPS_TPL" 22)"

declare -A FL RF
_prev=""
POPS=()
for _c in $COHORTS; do
    IFS=':' read -r pop gen tr <<< "$_c"
    [[ -n "$pop" && "$gen" =~ ^[0-9]+$ && ( "$tr" == NAT || "$tr" == NATMXB ) ]] \
        || die "COHORTS entry '${_c}' is not <ADMIX_POP>:<GEN>:<NAT|NATMXB>"
    var="RFMIX_${pop}"
    rf="${!var:-}"
    [[ "$rf" =~ ^[0-9]+(:[0-9]+){3}$ ]] || die "${var} must be that cohort's four RFMix array ids, a:b:c:d (got '${rf}')"
    RF[$pop]="$rf"
    nmain=0
    for p in $MAIN_PANELS; do
        [[ "$tr" == NATMXB && "$p" == NAT_HGDPMXB_FULL ]] && continue
        nmain=$((nmain + 1))
    done
    # 2b's outputs, all 22 chromosomes
    sim="${PROJECT_ROOT}/02_simulations/${pop}/gen${gen}"
    miss=0
    for chr in $(seq 1 22); do
        for f in "${sim}/${tr}.${pop}.chr${chr}.haps" "${sim}/${tr}.${pop}.chr${chr}.sample"; do
            [[ -s "$f" ]] || { echo "  MISSING: $f" >&2; miss=$((miss + 1)); }
        done
    done
    [[ "$miss" -eq 0 ]] || die "${miss} 2b output(s) missing for ${pop} gen ${gen} (above)"
    echo "[check] ${pop}: gen ${gen}, track ${tr}; 2b .haps/.sample present for chr1-22; RFMix arrays ${rf//:/ }; FLARE main array 1-$((22 * nmain)) (${nmain} panels x 22)"
    POPS+=("$pop")

    ex="ADMIX_POP=${pop},GEN=${gen},TRACKS_TO_RUN=${tr}"
    chip="CHIP_NAME=${CHIP_NAME},CHIP_SNPS_TPL=${CHIP_SNPS_TPL}"
    m="--array=1-$((22 * nmain))%${THROTTLE} --mem=32G"
    h="--array=1-22%${THROTTLE} --mem=32G"
    j1=$(submit "flare_wgs_${pop}"        "${m} --export=ALL,${ex}"                              ./3b_flare_wgs-jointcall_clm.sh) || exit 2
    j2=$(submit "flare_wgs_homog_${pop}"  "${h} --export=ALL,${ex},PANELS_TO_RUN=NAT_HOMOG"         ./3b_flare_wgs-jointcall_clm.sh) || exit 2
    j3=$(submit "flare_chip_${pop}"       "${m} --export=ALL,${ex},${chip}"                       ./3b_flare_wgs-jointcall_clm.sh) || exit 2
    j4=$(submit "flare_chip_homog_${pop}" "${h} --export=ALL,${ex},${chip},PANELS_TO_RUN=NAT_HOMOG" ./3b_flare_wgs-jointcall_clm.sh) || exit 2
    FL[$pop]="${j1}:${j2}:${j3}:${j4}"
done

# --- 4. the finalize chain: RFMix first for every cohort, then FLARE ---------
declare -A FIN_RF FIN_FL
for pop in "${POPS[@]}"; do
    ex=$(for _c in $COHORTS; do IFS=':' read -r p g t <<< "$_c"; [[ "$p" == "$pop" ]] && echo "ADMIX_POP=${p},GEN=${g},TRACKS_TO_RUN=${t}"; done)
    dep="--dependency=afterok:${RF[$pop]}"
    [[ -n "$_prev" ]] && dep="${dep},afterany:${_prev}"
    FIN_RF[$pop]=$(submit "finalize_rfmix_${pop}" "${dep} --export=ALL,SCORE_FLARE=0,CHIP_NAME=${CHIP_NAME},${ex}" ./finalize_pilot.sbatch) || exit 2
    _prev="${FIN_RF[$pop]}"
done
for pop in "${POPS[@]}"; do
    ex=$(for _c in $COHORTS; do IFS=':' read -r p g t <<< "$_c"; [[ "$p" == "$pop" ]] && echo "ADMIX_POP=${p},GEN=${g},TRACKS_TO_RUN=${t}"; done)
    dep="--dependency=afterok:${FL[$pop]},afterany:${_prev}"
    FIN_FL[$pop]=$(submit "finalize_flare_${pop}" "${dep} --export=ALL,SCORE_FLARE=1,CHIP_NAME=${CHIP_NAME},${ex}" ./finalize_pilot.sbatch) || exit 2
    _prev="${FIN_FL[$pop]}"
done

echo
echo "=========================================================="
for pop in "${POPS[@]}"; do
    printf '  %-8s FLARE arrays %-28s finalize RFMix-only %-10s finalize +FLARE %s\n' \
        "$pop" "${FL[$pop]//:/ }" "${FIN_RF[$pop]}" "${FIN_FL[$pop]}"
done
echo "=========================================================="
