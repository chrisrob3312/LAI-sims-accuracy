#!/usr/bin/env bash
# =============================================================================
# submit_finalize.sh -- the four finalize jobs of the 3-way rerun, in order,
# after checking that every job they will wait on CAN still satisfy afterok.
#
# Written 1 Dec 2026, because resubmit_flare.sh could not submit any of them:
#
#   sbatch: error: Batch job submission failed: Job dependency problem
#
# five times over, for --dependency=afterok:3790253:3790254:3790255:3790256.
# Slurm refuses an afterok dependency at SUBMIT TIME when one of the named
# jobs has ALREADY ended other than COMPLETED, since the dependency can never
# be satisfied. 3790255 (Brasa chip) had 7 failed tasks by then, so every
# finalize naming it was refused -- and the original finalize 3790261, queued
# on 30 Nov before those tasks failed, was sitting in DependencyNeverSatisfied
# for the same reason.
#
# So this script checks each dependency with sacct FIRST and names the failed
# tasks instead of submitting, rather than handing sbatch a dependency it will
# reject (or, worse, queueing a job that waits forever).
#
# Submits, one after another (each finalize commits and pushes from the one
# checkout, so they must not overlap):
#   F1 <first cohort>  RFMix only   afterok on its RFMIX_<pop> ids
#   F2 <next cohort>   RFMix only   afterok on its ids, afterany on F1
#   F3 <first cohort>  with FLARE   afterok on its FLARE_<pop> ids, afterany F2
#   F4 <next cohort>   with FLARE   afterok on its ids, afterany on F3
# The RFMix-only pair comes first on purpose: a FLARE problem cannot hold back
# the RFMix tables.
#
# finalize_pilot.sbatch has its own gates (every (track, panel, chr) combo's
# .done + .Lat3 + .classes present, no 2-class .classes, per-chr coverage), so
# a job that starts with work missing refuses to score rather than scoring part
# of the grid.
#
# Pass the arrays each cohort's finalize must wait on, colon-separated. Name
# only arrays that still have work to finish or that this run resubmitted;
# an array whose 22/22 are already on disk needs no dependency (the gates
# check the files), and naming a long-finished job risks sbatch not finding it.
#
#   RFMIX_Brasa=3790253:3792xxx RFMIX_MexLike=3790263:3790264:3792yyy:3792zzz \
#   FLARE_Brasa=3792297:3792298:3792299:3792300 \
#   FLARE_MexLike=3792301:3792302:3792303:3792304 \
#   DRY_RUN=1 ./submit_finalize.sh
#
# FLARE_<pop> may be empty or "none" to submit that cohort's RFMix finalize
# only.
# =============================================================================
set -uo pipefail

REPO_DIR="${REPO_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
DRY_RUN="${DRY_RUN:-}"
COHORTS="${COHORTS:-Brasa:12:NAT MexLike:16:NATMXB}"
CHIP_NAME="${CHIP_NAME:-gsa_jessica}"
# Where the finalize jobs themselves run. They are single, short, and commit
# and push, so they follow whatever restriction the arrays were given.
PARTITION="${PARTITION:-}"
NODELIST="${NODELIST:-}"
# A finalize job already queued or running that this chain must follow. It is
# excluded from the "already queued" refusal below, and the first job
# submitted here waits on it (afterany), so two finalizes never commit and
# push from this one checkout at the same time.
AFTER="${AFTER:-}"
# "none" means the same as unset: nothing to follow. Without this, AFTER=none
# became --dependency=afterany:none and sbatch refused it with the same "Job
# dependency problem" the script exists to prevent (3 Dec).
[[ "$AFTER" == none ]] && AFTER=""
SBATCH_PLACE=""
[[ -n "$PARTITION" ]] && SBATCH_PLACE="--partition=${PARTITION}"
[[ -n "$NODELIST" ]] && SBATCH_PLACE="${SBATCH_PLACE} --nodelist=${NODELIST}"
cd "$REPO_DIR" || exit 2

die () { echo "[submit-finalize] FATAL: $*" >&2; exit 2; }

# Same submit as submit_publication_rerun.sh / resubmit_flare.sh: the id comes
# from stdout, stderr (this cluster's informational job_submit line) is shown,
# a refused sbatch is retried and then stops the run, a successful one is
# never retried.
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

# Can afterok on these job ids still be satisfied? sacct per array: a task
# that has already ended other than COMPLETED kills the dependency, and an id
# sacct does not know at all would be refused too.
check_dep () {
    local what="$1" ids="$2" id bad="" states n_bad
    for id in ${ids//:/ }; do
        # A dry run upstream (submit_remaining.sh) hands over placeholders for
        # the arrays it did not really submit; show the plan rather than stop.
        if [[ -n "$DRY_RUN" && "$id" == DRY_* ]]; then
            echo "[check] ${what}: ${id} -- dry run, would be a real array id"
            continue
        fi
        [[ "$id" =~ ^[0-9]+$ ]] || die "${what}: '${id}' is not a job id"
        states=$(sacct -X -n -P -j "$id" --format=JobID,State 2>/dev/null)
        if [[ -z "$states" ]]; then
            # slurmdbd can lag a few seconds behind a just-submitted array, so
            # ask the controller before calling the dependency impossible.
            if [[ -n "$(squeue -a -h -j "$id" -o '%A' 2>/dev/null)" ]]; then
                echo "[check] ${what}: ${id} -- queued (not in sacct yet); afterok can still be satisfied"
                continue
            fi
            bad="${bad}
    ${id}: neither sacct nor squeue knows this job -- afterok on it would be refused"
            continue
        fi
        n_bad=$(awk -F'|' '$2 != "COMPLETED" && $2 != "RUNNING" && $2 != "PENDING" && $2 != "REQUEUED" && $2 != "RESIZING" && $2 != "SUSPENDED"' <<<"$states" | wc -l)
        if [[ "$n_bad" -gt 0 ]]; then
            bad="${bad}
    ${id}: ${n_bad} task(s) already ended other than COMPLETED:
$(awk -F'|' '$2 != "COMPLETED" && $2 != "RUNNING" && $2 != "PENDING" && $2 != "REQUEUED" && $2 != "RESIZING" && $2 != "SUSPENDED" {print "      " $1 "  " $2}' <<<"$states" | head -20)"
        else
            echo "[check] ${what}: ${id} -- $(grep -c 'COMPLETED' <<<"$states") completed, $(grep -c 'RUNNING' <<<"$states") running, $(grep -c 'PENDING' <<<"$states") pending; afterok can still be satisfied"
        fi
    done
    if [[ -n "$bad" ]]; then
        die "${what}: afterok on these can never be satisfied, so sbatch would refuse the finalize job (this is the 'Job dependency problem' of 1 Dec):${bad}

       Resubmit the failed tasks first, then name the NEW array id here
       instead of (or beside) the old one. A long-finished array whose
       outputs are all on disk does not need to be named at all --
       finalize_pilot.sbatch checks the files itself."
    fi
}

echo "=========================================================="
echo "submit-finalize: REPO_DIR=${REPO_DIR}"
echo "                 COHORTS=${COHORTS}"
echo "                 DRY_RUN=${DRY_RUN:-off}"
echo "=========================================================="

[[ -f finalize_pilot.sbatch ]] || die "finalize_pilot.sbatch missing (wrong directory?)"

# Nothing of an earlier finalize submission still queued: two finalize jobs on
# one checkout would commit and push over each other.
if command -v squeue > /dev/null; then
    _q=$(squeue -a -h -u "${USER:-$(id -un)}" -o '%A %j %T %R' \
         | awk -v after="$AFTER" '$2 == "finalize_pilot" && $1 != after' | sort -u)
    [[ -n "$AFTER" ]] && echo "[check] chaining behind finalize job ${AFTER} (afterany)"
    if [[ -n "$_q" ]]; then
        echo "[check] finalize_pilot already queued:" >&2
        sed 's/^/            /' <<<"$_q" >&2
        if [[ -n "$DRY_RUN" ]]; then
            echo "[check] DRY RUN: a real run REFUSES until these are cancelled" >&2
        else
            die "cancel them first (scancel <id> ...), then re-run.
       A job in DependencyNeverSatisfied will never start and must go too."
        fi
    else
        echo "[check] no finalize_pilot job queued"
    fi
fi

POPS=(); declare -A GEN TRACK RF FL
for _c in $COHORTS; do
    IFS=':' read -r pop gen tr <<< "$_c"
    [[ -n "$pop" && "$gen" =~ ^[0-9]+$ && ( "$tr" == NAT || "$tr" == NATMXB ) ]] \
        || die "COHORTS entry '${_c}' is not <ADMIX_POP>:<GEN>:<NAT|NATMXB>"
    var="RFMIX_${pop}"; rf="${!var:-}"
    [[ -n "$rf" ]] || die "${var} must hold the array ids this cohort's RFMix finalize waits on (colon-separated), 'none' when every combo is already on disk, or 'skip' when its RFMix finalize is already queued or done"
    var="FLARE_${pop}"; fl="${!var:-}"
    [[ "$fl" == none ]] && fl=""
    # "done": the FLARE output is already on disk (every .anc.vcf.gz written),
    # so the FLARE finalize waits only for its turn in the chain.
    [[ "$fl" == done ]] && fl="done"
    POPS+=("$pop"); GEN[$pop]="$gen"; TRACK[$pop]="$tr"; RF[$pop]="$rf"; FL[$pop]="$fl"
done

for pop in "${POPS[@]}"; do
    [[ "${RF[$pop]}" != none && "${RF[$pop]}" != skip ]] && check_dep "${pop} RFMix" "${RF[$pop]}"
    [[ -n "${FL[$pop]}" && "${FL[$pop]}" != done ]] && check_dep "${pop} FLARE" "${FL[$pop]}"
    [[ "${FL[$pop]}" == done ]] && echo "[check] ${pop} FLARE: output already complete -- its finalize waits only for its turn"
done

ex_of () { echo "ADMIX_POP=${1},GEN=${GEN[$1]},TRACKS_TO_RUN=${TRACK[$1]}"; }

_prev="$AFTER"
declare -A FIN_RF FIN_FL
for pop in "${POPS[@]}"; do
    if [[ "${RF[$pop]}" == skip ]]; then
        echo "  (${pop}: RFMix finalize skipped -- already queued or done)"
        continue
    fi
    if [[ "${RF[$pop]}" == none ]]; then
        dep=""; [[ -n "$_prev" ]] && dep="--dependency=afterany:${_prev}"
    else
        dep="--dependency=afterok:${RF[$pop]}"
        [[ -n "$_prev" ]] && dep="${dep},afterany:${_prev}"
    fi
    FIN_RF[$pop]=$(submit "finalize_rfmix_${pop}" \
        "${SBATCH_PLACE} ${dep} --export=ALL,SCORE_FLARE=0,CHIP_NAME=${CHIP_NAME},$(ex_of "$pop")" ./finalize_pilot.sbatch) || exit 2
    _prev="${FIN_RF[$pop]}"
done
for pop in "${POPS[@]}"; do
    if [[ -z "${FL[$pop]}" ]]; then
        echo "  (${pop}: no FLARE arrays given -- no FLARE finalize)"
        continue
    fi
    if [[ "${FL[$pop]}" == done ]]; then
        dep=""; [[ -n "$_prev" ]] && dep="--dependency=afterany:${_prev}"
    else
        dep="--dependency=afterok:${FL[$pop]}"
        [[ -n "$_prev" ]] && dep="${dep},afterany:${_prev}"
    fi
    FIN_FL[$pop]=$(submit "finalize_flare_${pop}" \
        "${SBATCH_PLACE} ${dep} --export=ALL,SCORE_FLARE=1,CHIP_NAME=${CHIP_NAME},$(ex_of "$pop")" ./finalize_pilot.sbatch) || exit 2
    _prev="${FIN_FL[$pop]}"
done

echo
echo "=========================================================="
for pop in "${POPS[@]}"; do
    printf '  %-8s finalize RFMix-only %-10s finalize +FLARE %s\n' \
        "$pop" "${FIN_RF[$pop]:-(skipped)}" "${FIN_FL[$pop]:-(none)}"
done
echo "  They run one after another, in the order printed above."
echo "=========================================================="
