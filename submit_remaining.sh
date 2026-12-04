#!/usr/bin/env bash
# =============================================================================
# submit_remaining.sh -- finish the 3-way rerun in ONE submission: whatever
# RFMix combos are still missing, on one node, with the finalize chain queued
# behind them. Nothing to come back and check.
#
# Written 2 Dec 2026. By then 462 of the 484 RFMix combos and all 484 FLARE
# combos were done, and the remaining 22 had been resubmitted by hand three
# times with the task indices worked out each time from a progress listing.
# This reads the missing combos off disk instead, so:
#
#   - it is safe to run again. A second run submits only what is STILL
#     missing, and refuses while any of this project's jobs are queued, so it
#     cannot queue a second copy of work already in flight.
#   - the task indices cannot drift. They are derived from each arm's own
#     panel order, built here exactly as the 3b scripts build DEFAULT_PANELS.
#   - finalize is queued now, waiting on the arrays (afterok), so the tables
#     are written without anyone remembering to submit them.
#
# A combo counts as done when its .done marker exists; that is the same test
# the arms and finalize_pilot.sbatch use.
#
# Usage -- look first, submit nothing:
#   DRY_RUN=1 ./submit_remaining.sh
# then, to fire (defaults: the atkinson partition, 4 tasks at a time):
#   NODELIST=mhgcp-a02 ./submit_remaining.sh
#
#   NODELIST    one node to confine every task to, leaving the lab's other
#               node free for a colleague. Empty = anywhere in PARTITION.
#   PARTITION   default atkinson (the lab's own nodes). Passing mhgcp instead
#               keeps off mhgcp-a01/a02 entirely. Never pass --exclude on a
#               command line: that would replace the scripts' own
#               --exclude=mhgcp-t01..t12, and those nodes kill these binaries
#               instantly with SIGILL.
#   THROTTLE    concurrent tasks per array (default 4). Each task asks for 4
#               CPUs, and the atkinson ACCOUNT shares one cap (GrpTRES
#               cpu=336 on 2 Dec) across all its users, so this is the knob
#               that leaves room for other people -- not the partition.
#   SKIP_FINALIZE=1   submit the arrays only.
# =============================================================================
set -uo pipefail

REPO_DIR="${REPO_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
PROJECT_ROOT="${PROJECT_ROOT:-/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank}"
COHORTS="${COHORTS:-Brasa:12:NAT MexLike:16:NATMXB}"
CHIP_NAME="${CHIP_NAME:-gsa_jessica}"
CHIP_SNPS_TPL="${CHIP_SNPS_TPL:-${REPO_DIR}/reference_ids/chip_${CHIP_NAME}/chr%d.snps}"
PARTITION="${PARTITION:-atkinson}"
NODELIST="${NODELIST:-}"
THROTTLE="${THROTTLE:-4}"
DRY_RUN="${DRY_RUN:-}"
SKIP_FINALIZE="${SKIP_FINALIZE:-}"
cd "$REPO_DIR" || exit 2

die () { echo "[submit-remaining] FATAL: $*" >&2; exit 2; }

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
    [[ -n "$jid" ]] || die "could not submit [${label}]. Anything queued above stays queued; note the ids before re-running."
    echo "        submitted as job ${jid}" >&2
    echo "$jid"
}

echo "=========================================================="
echo "submit-remaining: REPO_DIR=${REPO_DIR}"
echo "                  partition=${PARTITION}${NODELIST:+  node=${NODELIST}}  throttle=${THROTTLE}"
echo "                  DRY_RUN=${DRY_RUN:-off}"
echo "=========================================================="

# --- 1. the fixed scripts are the ones on disk -------------------------------
# sbatch copies the script at submit time, so what is here now is what runs.
grep -q 'PREP_LOCK_WAIT' 3b_wgs-rfmix-jointcall_clm.sh \
    || die "3b_wgs-rfmix-jointcall_clm.sh still has the unbounded prep lock (pre-70a9722).
       On 2 Dec that stranded all 19 running tasks for over a day. git pull first."
grep -q 'chip-filter-haps.sh' 3b_chip_wgs-rfmix-jointcall_clm.sh \
    || die "3b_chip_wgs-rfmix-jointcall_clm.sh writes the chip-cut haps in place (pre-9f3ee1f). git pull first."
[[ -x scripts/chip-filter-haps.sh ]] || die "scripts/chip-filter-haps.sh missing or not executable"
[[ -f submit_finalize.sh ]] || die "submit_finalize.sh missing"
[[ -s "$(printf "$CHIP_SNPS_TPL" 22)" ]] || die "no chip site list $(printf "$CHIP_SNPS_TPL" 22)"
echo "[check] the 1-2 Dec fixes are on disk"

# --- 2. nothing of this project is queued ------------------------------------
# Re-running must never put a second copy of a task on the same files. A task
# that is RUNNING with no combo log is stuck in the prep (the 2 Dec case), so
# those are named with the scancel line for them.
if command -v squeue > /dev/null; then
    _q=$(squeue -a -h -u "${USER:-$(id -un)}" -o '%i %j %T' \
         | awk '$2 ~ /^3b_(rfmix|homog|chip|chip_homog)$/ || $2 == "finalize_pilot"')
    if [[ -n "$_q" ]]; then
        echo "[check] this project already has jobs queued:" >&2
        sed 's/^/            /' <<<"$_q" >&2
        if [[ -n "$DRY_RUN" ]]; then
            echo "[check] DRY RUN: a real run REFUSES until these are gone (finished, or cancelled)" >&2
        else
            die "wait for them, or cancel them, then re-run. A task RUNNING for hours with
       no _combo_*.log beside its outputs is stuck in the prep and will
       produce nothing -- cancel those. A finalize in DependencyNeverSatisfied
       will never start and must go too."
        fi
    else
        echo "[check] no 3b or finalize job queued"
    fi
fi

# --- 3. the panels of each arm, exactly as the 3b scripts build them ---------
main_panels () {
    local track="$1" out="NAT_HGDP"
    [[ -s reference_ids/pel_rfmix.txt     ]] && out="${out} NAT_PEL"
    [[ -s reference_ids/pel_eas_rfmix.txt ]] && out="${out} NAT_PEL_EAS"
    out="${out} NAT_HGDPMXB"
    # the NATMXB cohort's MXB donors would be in NAT_HGDPMXB_FULL's reference
    [[ "$track" == NATMXB ]] || out="${out} NAT_HGDPMXB_FULL"
    echo "$out"
}

# missing_tasks <workdir> <track> <gen> <panels...> -> comma-separated indices
# Task index is (chr - 1) * N_PANELS + panel position, which is how the arms
# map SLURM_ARRAY_TASK_ID back to (chr, panel).
missing_tasks () {
    local wd="$1" track="$2" gen="$3"; shift 3
    local panels=("$@") n=$# i p k idx out=""
    for k in $(seq 1 22); do
        for i in $(seq 1 "$n"); do
            p="${panels[$((i - 1))]}"
            [[ -e "${wd}/${track}.${p}.gen${gen}_chr${k}.done" ]] && continue
            idx=$(( (k - 1) * n + i ))
            out="${out:+${out},}${idx}"
        done
    done
    echo "$out"
}

PLACE="--partition=${PARTITION}"
[[ -n "$NODELIST" ]] && PLACE="${PLACE} --nodelist=${NODELIST}"

POPS=(); declare -A RF FL
n_sub=0
for _c in $COHORTS; do
    IFS=':' read -r pop gen tr <<< "$_c"
    [[ -n "$pop" && "$gen" =~ ^[0-9]+$ && ( "$tr" == NAT || "$tr" == NATMXB ) ]] \
        || die "COHORTS entry '${_c}' is not <ADMIX_POP>:<GEN>:<NAT|NATMXB>"
    POPS+=("$pop")
    read -r -a mp <<< "$(main_panels "$tr")"
    wgs="${PROJECT_ROOT}/03_rfmix/${pop}/gen${gen}"
    chip="${PROJECT_ROOT}/03_rfmix/chip_${CHIP_NAME}/${pop}/gen${gen}"
    ex="ADMIX_POP=${pop},GEN=${gen},TRACKS_TO_RUN=${tr}"
    chipex="${ex},CHIP_NAME=${CHIP_NAME},CHIP_SNPS_TPL=${CHIP_SNPS_TPL}"

    m_wgs=$(missing_tasks "$wgs"  "$tr" "$gen" "${mp[@]}")
    m_wgh=$(missing_tasks "$wgs"  "$tr" "$gen" NAT_HOMOG)
    m_chp=$(missing_tasks "$chip" "$tr" "$gen" "${mp[@]}")
    m_chh=$(missing_tasks "$chip" "$tr" "$gen" NAT_HOMOG)
    echo
    echo "[${pop}] gen ${gen}, track ${tr}; main panels: ${mp[*]}"
    printf '  %-22s %s\n' "WGS main missing:"  "${m_wgs:-none}" \
                          "WGS HOMOG missing:" "${m_wgh:-none}" \
                          "chip main missing:" "${m_chp:-none}" \
                          "chip HOMOG missing:" "${m_chh:-none}"

    ids=""
    if [[ -n "$m_wgs" ]]; then
        j=$(submit "wgs_main_${pop}" "${PLACE} --array=${m_wgs}%${THROTTLE} --mem=64G --export=ALL,${ex}" \
            ./3b_wgs-rfmix-jointcall_clm.sh) || exit 2
        ids="${ids:+${ids}:}${j}"; n_sub=$((n_sub + 1))
    fi
    if [[ -n "$m_wgh" ]]; then
        j=$(submit "wgs_homog_${pop}" "${PLACE} --array=${m_wgh}%${THROTTLE} --mem=64G --export=ALL,${ex}" \
            ./3b_homog_wgs-rfmix-jointcall_clm.sh) || exit 2
        ids="${ids:+${ids}:}${j}"; n_sub=$((n_sub + 1))
    fi
    if [[ -n "$m_chp" ]]; then
        j=$(submit "chip_main_${pop}" "${PLACE} --array=${m_chp}%${THROTTLE} --mem=64G --export=ALL,${chipex}" \
            ./3b_chip_wgs-rfmix-jointcall_clm.sh) || exit 2
        ids="${ids:+${ids}:}${j}"; n_sub=$((n_sub + 1))
    fi
    if [[ -n "$m_chh" ]]; then
        j=$(submit "chip_homog_${pop}" "${PLACE} --array=${m_chh}%${THROTTLE} --mem=64G --export=ALL,${chipex}" \
            ./3b_chip_homog_wgs-rfmix-jointcall_clm.sh) || exit 2
        ids="${ids:+${ids}:}${j}"; n_sub=$((n_sub + 1))
    fi
    RF[$pop]="${ids:-none}"

    # FLARE: count its outputs against the grid. Complete -> its finalize
    # needs no afterok, only its turn in the chain.
    want=$(( (${#mp[@]} * 22 + 22) * 2 ))
    have=$(ls "${PROJECT_ROOT}/03_flare/${pop}/gen${gen}"/*.anc.vcf.gz \
              "${PROJECT_ROOT}/03_flare_${CHIP_NAME}/${pop}/gen${gen}"/*.anc.vcf.gz 2>/dev/null | wc -l)
    var="FLARE_${pop}"; given="${!var:-}"
    if [[ -n "$given" ]]; then FL[$pop]="$given"
    elif [[ "$have" -ge "$want" ]]; then FL[$pop]="done"
    else FL[$pop]="none"; fi
    printf '  %-22s %s of %s present -> FLARE finalize: %s\n' "FLARE output:" "$have" "$want" \
        "$([[ "${FL[$pop]}" == none ]] && echo "not scored (incomplete)" || echo "${FL[$pop]}")"
done

echo
if [[ "$n_sub" -eq 0 ]]; then
    echo "Nothing missing: every RFMix combo has its .done marker."
else
    echo "${n_sub} array(s) submitted${NODELIST:+, all on ${NODELIST}}, ${THROTTLE} tasks at a time each."
fi

if [[ -n "$SKIP_FINALIZE" ]]; then
    echo "SKIP_FINALIZE set -- the finalize chain was NOT queued. To queue it later:"
    for pop in "${POPS[@]}"; do echo "  RFMIX_${pop}=${RF[$pop]} FLARE_${pop}=${FL[$pop]} \\"; done
    echo "  ./submit_finalize.sh"
    exit 0
fi

echo "Queueing the finalize chain behind them."
_env=()
for pop in "${POPS[@]}"; do _env+=("RFMIX_${pop}=${RF[$pop]}" "FLARE_${pop}=${FL[$pop]}"); done
env "${_env[@]}" DRY_RUN="${DRY_RUN:-}" PARTITION="$PARTITION" NODELIST="$NODELIST" \
    COHORTS="$COHORTS" CHIP_NAME="$CHIP_NAME" ./submit_finalize.sh
