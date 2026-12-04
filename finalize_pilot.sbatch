#!/usr/bin/env bash
#SBATCH --job-name=finalize_pilot
#SBATCH --partition=atkinson,mhgcp
#SBATCH --time=12:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --output=/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank/logs/finalize_pilot_%j.out
#SBATCH --error=/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank/logs/finalize_pilot_%j.err
#
# Fires after all fix arrays exit ok (--dependency=afterok:...). Verifies no
# broken .classes remain, scores RFMix WGS + chip via accuracy_v2.R and, when
# SCORE_FLARE=1 (the driver sets it when the FLARE arms were submitted), FLARE
# WGS + chip the same way (scripts/flare-to-lat3.py puts FLARE's calls in the
# .Lat3/.classes/.done layout accuracy_v2.R reads), then commits + pushes the
# fresh TSVs so the interactive session can walk away.
#
# Deliberately skips Python figure/table/pptx regen — the cluster's
# shapeit5 env is missing matplotlib. The main-loop side does that once
# the push lands.
#
# ONE COHORT PER JOB (17 Nov): ADMIX_POP / GEN / TRACKS_TO_RUN come from the
# driver --
#   Brazilian-like  ADMIX_POP=Brasa   GEN=12 TRACKS_TO_RUN=NAT     -> results/accuracy_pilot*/
#   Mexican-like    ADMIX_POP=MexLike GEN=16 TRACKS_TO_RUN=NATMXB  -> results/accuracy_pilot*_MexLike/
# Brasa keeps the result folder names it always had; any other cohort gets
# RESULT_SUFFIX=_<ADMIX_POP>. The driver chains the cohorts' finalize jobs one
# after the other, because both commit and push from this one checkout.
set -euo pipefail

REPO_DIR="/storage/atkinson/home/magyar/LAI-sims-accuracy"
PROJECT_ROOT="/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank"
ADMIX_POP="${ADMIX_POP:-Brasa}"
GEN="${GEN:-12}"
TRACKS="${TRACKS_TO_RUN:-NAT NATMXB}"
TRACKS="${TRACKS//+/ }"                   # the driver joins tracks with +
export TRACKS_TO_RUN="$TRACKS"            # accuracy_v2.R scores only these tracks
T1="${TRACKS%% *}"                        # the coverage checks below read this track
RESULT_SUFFIX="${RESULT_SUFFIX-$([[ "$ADMIX_POP" == Brasa ]] || echo "_${ADMIX_POP}")}"
CHRS="1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22"

SCORE_FLARE="${SCORE_FLARE:-0}"
CHIP_NAME="${CHIP_NAME:-gsa_jessica}"
WGS_WD="${PROJECT_ROOT}/03_rfmix/${ADMIX_POP}/gen${GEN}"
CHIP_WD="${PROJECT_ROOT}/03_rfmix/chip_${CHIP_NAME}/${ADMIX_POP}/gen${GEN}"
FLARE_WD="${PROJECT_ROOT}/03_flare/${ADMIX_POP}/gen${GEN}"
FLARE_CHIP_WD="${PROJECT_ROOT}/03_flare_${CHIP_NAME}/${ADMIX_POP}/gen${GEN}"

# --- conda / R environment ---
# unset any stale python env so shapeit5's R gets the right libraries
unset PYTHONHOME PYTHONPATH

# THE ENVIRONMENT SETUP RUNS WITH errexit AND nounset OFF, AND SAYS WHAT IT GOT.
#
# Job 3799916 (2 Dec) died in ONE SECOND with exit 1 and a .out and .err of
# zero bytes -- nothing to diagnose from. The cause is this block: a .bashrc
# that reads an unset variable, as the usual first line
#     [ -z "$PS1" ] && return
# does, aborts the whole script under `set -u`; `2>/dev/null` throws the
# "PS1: unbound variable" away, and `|| true` does NOT catch it, because
# nounset exits the shell rather than failing a command (checked both ways).
# So the job vanished without a word, and the Brazilian-like tables were
# never written even though all 264 of its combos were on disk.
#
# .bashrc is sourced only to pick up conda, so it is sourced defensively and
# its output discarded. Then what actually matters -- conda, Rscript -- is
# reported, so a failure here can never again be silent. The 3b arms use
# `module load anaconda3/2024.06` and do not read .bashrc at all.
set +eu
source "$HOME/.bashrc" > /dev/null 2>&1
if command -v conda > /dev/null 2>&1; then
    source "$(conda info --base 2>/dev/null)/etc/profile.d/conda.sh" > /dev/null 2>&1
    conda activate shapeit5 > /dev/null 2>&1 || echo "[warn] conda activate shapeit5 failed"
else
    echo "[warn] no conda on PATH after sourcing .bashrc"
fi
set -eu
echo "[finalize_pilot] env: conda=${CONDA_PREFIX:-<none>}  Rscript=$(command -v Rscript || echo '<none>')  python3=$(command -v python3 || echo '<none>')"

echo "==================================================================="
echo "[finalize_pilot] host=$(hostname)  time=$(date -u +%FT%TZ)"
echo "[finalize_pilot] repo=$REPO_DIR"
echo "[finalize_pilot] chrs=$CHRS"
echo "[finalize_pilot] cohort ${ADMIX_POP} gen${GEN}, tracks: ${TRACKS}; results/accuracy_pilot*${RESULT_SUFFIX}/"
echo "==================================================================="

# ---------- 0. Hard precheck — every required path/tool/input must exist ----------
die() { echo "[finalize_pilot] FATAL: $*" >&2; exit 2; }

echo
echo ">>> [0/4] Precheck"

# 0a. Repo layout
[ -d "$REPO_DIR" ]                              || die "REPO_DIR missing: $REPO_DIR"
[ -f "$REPO_DIR/run_accuracy_pilot.sh" ]        || die "run_accuracy_pilot.sh missing"
[ -f "$REPO_DIR/accuracy_v2.R" ]                || die "accuracy_v2.R missing"
[ -d "$REPO_DIR/results" ]                      || die "results/ missing"
cd "$REPO_DIR"
echo "  repo: ok"

# 0b. Cluster paths
[ -d "$PROJECT_ROOT" ]                          || die "PROJECT_ROOT missing: $PROJECT_ROOT"
[ -d "$WGS_WD" ]                                || die "WGS WORKDIR missing: $WGS_WD"
[ -d "$CHIP_WD" ]                               || die "CHIP WORKDIR missing: $CHIP_WD"
[ -d "${PROJECT_ROOT}/02_simulations/${ADMIX_POP}/gen${GEN}" ] \
    || die "SIM_DIR missing: ${PROJECT_ROOT}/02_simulations/${ADMIX_POP}/gen${GEN}"
echo "  cluster paths: ok"

# 0c. Tools
# R_LIBS_USER exactly as run_accuracy_pilot.sh sets it, BEFORE the dplyr check:
# /opt/biobuilds-2016.04 otherwise shadows the env's tidyverse with a 2016
# magrittr R 4 refuses to load, and this precheck would fail on a library the
# scoring step itself never uses. Exported, so the scoring step sees the same.
if [[ -z "${R_LIBS_USER:-}" ]]; then
    if [[ -n "${CONDA_PREFIX:-}" && -d "${CONDA_PREFIX}/lib/R/library" ]]; then
        export R_LIBS_USER="${CONDA_PREFIX}/lib/R/library"
    elif [[ -d "$HOME/.conda/envs/shapeit5/lib/R/library" ]]; then
        export R_LIBS_USER="$HOME/.conda/envs/shapeit5/lib/R/library"
    fi
fi
echo "  R_LIBS_USER=${R_LIBS_USER:-<unset>}"
command -v Rscript >/dev/null                   || die "Rscript not on PATH (conda activate shapeit5?)"
command -v git     >/dev/null                   || die "git not on PATH"
Rscript -e 'suppressMessages(library(dplyr))' 2>/dev/null \
    || die "R env broken: can't load dplyr (magrittr version issue?)"
echo "  tools: ok (Rscript, git, dplyr all loadable)"

# A GIT IDENTITY, CHECKED NOW RATHER THAN AFTER THE SCORING.
#
# Job 3801033 (2 Dec) scored all 132 Brazilian-like combos at both densities
# -- two hours of work, every table written -- and then died at step 4/4:
#
#   fatal: empty ident name (for <magyar@mhgcp-a02.mhg.bcm.edu>) not allowed
#
# git takes the e-mail from user@host when user.email is unset, but it will
# not invent a NAME, so the commit was refused and the results were left
# uncommitted in the working tree. The next three finalize jobs would each
# have reached the same wall after their own hours of scoring.
#
# So the identity is verified in the precheck, where it costs nothing and
# fails in seconds. It is never set here: whose name and address go on these
# commits is the author's to decide, not this script's.
_gid_err=""
git config user.name  > /dev/null 2>&1 || _gid_err="user.name"
git config user.email > /dev/null 2>&1 || _gid_err="${_gid_err:+${_gid_err} and }user.email"
if [ -n "$_gid_err" ]; then
    die "git has no ${_gid_err} on this node, so the commit at step 4/4 would be
       refused AFTER all the scoring is done (this is what happened to job
       3801033). Set it once -- it lives in the repo, which is on shared
       storage, so every compute node sees it:

         cd ${REPO_DIR}
         git config user.name  'Your Name'
         git config user.email 'you@example.com'

       Then resubmit. Any tables already written are still on disk and can be
       committed by hand; nothing has to be re-scored."
fi
echo "  git identity: ok ($(git config user.name) <$(git config user.email)>)"

# 0d. Every (track, panel, chr) combo we expect to score must have all 3 files
#     (.done marker + .Lat3 + .classes). Fail if any are missing.
PANELS_MAIN="NAT_HGDP NAT_PEL NAT_PEL_EAS NAT_HGDPMXB NAT_HGDPMXB_FULL NAT_HOMOG"
IFS=',' read -ra CHR_ARR <<< "$CHRS"
missing_wgs=0; missing_chip=0
for chr in ${CHR_ARR[@]+"${CHR_ARR[@]}"}; do
    for track in $TRACKS; do
        for panel in $PANELS_MAIN; do
            # skip the deliberately-excluded combo (NATMXB + HGDPMXB_FULL double-dips donors)
            [ "$track" = "NATMXB" ] && [ "$panel" = "NAT_HGDPMXB_FULL" ] && continue
            for ext in done Lat3 classes; do
                f_wgs="$WGS_WD/${track}.${panel}.gen${GEN}_chr${chr}.${ext}"
                f_chp="$CHIP_WD/${track}.${panel}.gen${GEN}_chr${chr}.${ext}"
                [ -f "$f_wgs" ] || { echo "  WGS missing: $f_wgs"  ; missing_wgs=$((missing_wgs+1)); }
                [ -f "$f_chp" ] || { echo "  CHIP missing: $f_chp"; missing_chip=$((missing_chip+1)); }
            done
        done
    done
done
if [ "$missing_wgs" -gt 0 ] || [ "$missing_chip" -gt 0 ]; then
    die "$missing_wgs WGS + $missing_chip CHIP required files missing — do not score partial output"
fi
echo "  input files: ok (every chr × combo × 3 files present in both WGS and CHIP)"

# 0e. FLARE: the same grid, one .anc.vcf.gz per combo, at both densities.
if [ "$SCORE_FLARE" = "1" ]; then
    missing_flare=0
    for chr in ${CHR_ARR[@]+"${CHR_ARR[@]}"}; do
        for track in $TRACKS; do
            for panel in $PANELS_MAIN; do
                [ "$track" = "NATMXB" ] && [ "$panel" = "NAT_HGDPMXB_FULL" ] && continue
                for wd in "$FLARE_WD" "$FLARE_CHIP_WD"; do
                    f="$wd/${track}.${panel}.gen${GEN}_chr${chr}.anc.vcf.gz"
                    [ -s "$f" ] || { echo "  FLARE missing: $f"; missing_flare=$((missing_flare+1)); }
                done
            done
        done
    done
    [ "$missing_flare" -eq 0 ] || die "$missing_flare FLARE combos missing — do not score partial output"
    [ -f "$REPO_DIR/scripts/flare-to-lat3.py" ] || die "scripts/flare-to-lat3.py missing"
    echo "  FLARE input files: ok (WGS + chip)"
else
    echo "  FLARE: not scored (SCORE_FLARE=${SCORE_FLARE})"
fi

# ---------- 1. Verify .classes are all healthy (fail if any broken) ----------
echo
echo ">>> [1/4] Verifying .classes healthy"
broken=$(
  for root in "$WGS_WD" "$CHIP_WD"; do
    [ -d "$root" ] || continue
    for f in "$root"/*.classes; do
      [ -f "$f" ] || continue
      n=$(tr ' ' '\n' < "$f" | awk '$1 ~ /^[0-9]+$/ && $1+0>0' | sort -u | wc -l)
      if [ "$n" -lt 3 ]; then
        printf "  BROKEN\t%s\t%dcls\n" "$f" "$n"
      fi
    done
  done
)
if [ -n "$broken" ]; then
    echo "[finalize_pilot] ABORT: broken .classes still present:"
    echo "$broken"
    exit 2
fi
echo "  ok, no broken .classes files"

# ---------- 2. WGS accuracy pilot ----------
echo
echo ">>> [2/4] WGS pilot ($WGS_WD)"
CHRS="$CHRS" \
PROJECT_ROOT="$PROJECT_ROOT" ADMIX_POP="$ADMIX_POP" GEN="$GEN" \
WORKDIR="$WGS_WD" OUTDIR="${PROJECT_ROOT}/04_accuracy${RESULT_SUFFIX}" \
REVIEW_DIR="${REPO_DIR}/results/accuracy_pilot${RESULT_SUFFIX}" \
bash "$REPO_DIR/run_accuracy_pilot.sh"

# ---------- 3. Chip accuracy pilot ----------
echo
echo ">>> [3/4] Chip-GSA pilot ($CHIP_WD)"
# Not /tmp: OUTDIR is where accuracy_v2.R writes the per-haplotype long table,
# the tract tables and the bootstrap draws, and only the small review TSVs are
# copied into the repo. Writing it to a per-PID /tmp path threw all of that
# away on every run -- the chip arms had no accuracy_long.tsv left when the
# Honorato-Mauer per-haplotype comparison needed one, while the WGS arms did.
CHIP_OUT="${PROJECT_ROOT}/04_accuracy_chip_${CHIP_NAME}${RESULT_SUFFIX}"
CHIP_REVIEW="${REPO_DIR}/results/accuracy_pilot_chip_gsa${RESULT_SUFFIX}"
rm -rf "$CHIP_REVIEW"
mkdir -p "$CHIP_REVIEW/plots"

CHRS="$CHRS" \
PROJECT_ROOT="$PROJECT_ROOT" ADMIX_POP="$ADMIX_POP" GEN="$GEN" \
WORKDIR="$CHIP_WD" OUTDIR="$CHIP_OUT" \
REVIEW_DIR="$CHIP_REVIEW" \
bash "$REPO_DIR/run_accuracy_pilot.sh"

# ---------- 3b. FLARE accuracy (WGS + chip), the same scorer ----------
TAGS="accuracy_pilot${RESULT_SUFFIX} accuracy_pilot_chip_gsa${RESULT_SUFFIX}"
if [ "$SCORE_FLARE" = "1" ]; then
    for density in wgs chip; do
        if [ "$density" = wgs ]; then FWD="$FLARE_WD"; FTAG=accuracy_pilot_flare${RESULT_SUFFIX}; FOUT="${PROJECT_ROOT}/04_accuracy_flare${RESULT_SUFFIX}"
        else FWD="$FLARE_CHIP_WD"; FTAG=accuracy_pilot_flare_chip_gsa${RESULT_SUFFIX}; FOUT="${PROJECT_ROOT}/04_accuracy_flare_chip_${CHIP_NAME}${RESULT_SUFFIX}"; fi
        echo
        echo ">>> [3b] FLARE ${density} ($FWD)"
        python3 -I "$REPO_DIR/scripts/flare-to-lat3.py" --flare-dir "$FWD" --out-dir "$FWD/lat3" \
            --gen "$GEN" --jobs "${SLURM_CPUS_PER_TASK:-4}" || die "FLARE ${density}: conversion failed (above)"
        rm -rf "${REPO_DIR}/results/${FTAG}"; mkdir -p "${REPO_DIR}/results/${FTAG}/plots"
        CHRS="$CHRS" \
        PROJECT_ROOT="$PROJECT_ROOT" ADMIX_POP="$ADMIX_POP" GEN="$GEN" \
        WORKDIR="$FWD/lat3" OUTDIR="$FOUT" \
        REVIEW_DIR="${REPO_DIR}/results/${FTAG}" \
        bash "$REPO_DIR/run_accuracy_pilot.sh"
        TAGS="$TAGS $FTAG"
    done
fi

# ---------- 3.5 Post-run assertion: every chr present, no silent skips ----------
echo
echo ">>> [3.5] Post-run assertion — per-chr coverage complete"
for tag in $TAGS; do
    f="${REPO_DIR}/results/${tag}/accuracy_per_chr.tsv"
    [ -s "$f" ] || die "post-run: expected TSV missing/empty: $f"
    # Extract chr column for NAT_HGDP / this cohort's first track / NAT (proxy for full coverage)
    chrs_present=$(awk -F'\t' -v t="$T1" 'NR>1 && $2=="NAT_HGDP" && $1==t && $3=="NAT" {print $4}' \
        "$f" | sort -nu | paste -sd,)
    n_chrs=$(echo "$chrs_present" | tr ',' '\n' | wc -l)
    if [ "$n_chrs" -lt 22 ]; then
        die "post-run: $tag has only $n_chrs / 22 chrs — got: $chrs_present"
    fi
    echo "  $tag: 22/22 chrs present ($chrs_present)"
done
# Also assert every panel in the summary has full-coverage n_sites
TAGS="$TAGS" T1="$T1" Rscript -e '
    for (path in file.path("results", strsplit(Sys.getenv("TAGS"), " +")[[1]], "accuracy_summary.tsv")) {
        d <- read.delim(path, sep="\t", stringsAsFactors=FALSE)
        d <- d[d$ancestry=="NAT" & d$track==Sys.getenv("T1"),]
        max_n <- max(d$total_sites)
        low   <- d[d$total_sites < 0.5 * max_n, c("panel","total_sites")]
        if (nrow(low)) {
            cat(sprintf("[post-run] %s: partial-coverage panels detected:\n", path))
            print(low); quit(status=3)
        }
    }
    cat("[post-run] all panels have >= 50% of max per-panel site coverage\n")
'

# ---------- 4. Commit + push ----------
echo
echo ">>> [4/4] git commit + push"
cd "$REPO_DIR"
BRANCH=claude/setup-shapeit5-conda-xlcdl
# COMMIT FIRST, THEN PULL (19 Nov). The old order pulled with --rebase while
# this job's fresh TSVs sat uncommitted in TRACKED files (results/
# accuracy_pilot/ and _chip_gsa/ are tracked since August), and git refuses a
# rebase on a dirty tree; under set -e the conflict branch then failed too
# (no rebase in progress), so a rerun's results were computed but never
# committed. Now: commit the results, rebase that commit onto origin with
# -X theirs (in a rebase, "theirs" is the commit being replayed: the fresh
# TSVs win a conflict), and --autostash any OTHER uncommitted file (e.g. a
# reference list 4a rewrote) out of the way and back.
git add -A results/
if git diff --cached --quiet; then
    echo "  no result changes to commit -- nothing to push"
else
    git commit -q -m "accuracy pilot ${ADMIX_POP} gen${GEN} (${TRACKS}): full 22-chr RFMix WGS + chip$([ "$SCORE_FLARE" = 1 ] && echo ' and FLARE WGS + chip') (finalize_pilot job $SLURM_JOB_ID)

Auto-committed by finalize_pilot.sbatch after the 3b arrays completed:
every (track, panel, chr) combo present, no 1- or 2-class .classes file,
22/22 chromosomes in every accuracy table ($TAGS)."
    echo "  committed locally: $(git log --oneline -1)"
    # FETCH + MERGE, NOT `pull --rebase --autostash` (3 Dec).
    #
    # This cluster's git does not have --autostash -- it passes the flag to
    # fetch, which answers "unknown option `autostash'" -- so every attempt
    # failed before fetching anything and the push never ran. No finalize job
    # has ever pushed from here: the Brazilian-like tables reached the branch
    # only because they were pushed by hand afterwards. Worse, the status of
    # a pipeline is its LAST command's, so `git pull ... | tail -5` reported
    # success whatever git did, and the loop fell through to a push that
    # could not fast-forward.
    #
    # fetch + merge works on any git. In a MERGE, -X ours keeps this side on
    # a conflicting hunk, and this side is the commit just made -- the fresh
    # tables. (In a rebase "theirs" meant the same thing, which is why the
    # old flag read the other way round.) Output goes to a file so each
    # command's real exit status is tested.
    pushed=0
    for attempt in 1 2 3; do
        _gl=$(mktemp)
        if git fetch origin "$BRANCH" > "$_gl" 2>&1 \
           && git -c core.editor=true merge --no-edit -X ours FETCH_HEAD >> "$_gl" 2>&1 \
           && git push origin "$BRANCH" >> "$_gl" 2>&1; then
            sed 's/^/    /' "$_gl"; rm -f "$_gl"
            echo "  push ok on attempt $attempt"
            pushed=1
            break
        fi
        sed 's/^/    /' "$_gl"; rm -f "$_gl"
        # Never leave the repo mid-merge. --git-dir works on every git;
        # --git-path does not (it arrived in 2.5).
        if [ -f "$(git rev-parse --git-dir)/MERGE_HEAD" ]; then
            git merge --abort || true
        fi
        echo "  fetch/merge/push failed on attempt $attempt, sleeping..."
        sleep $((attempt * 10))
    done
    if [ "$pushed" != 1 ]; then
        echo "  WARNING: the results are committed on the cluster but NOT pushed:"
        echo "    $(git log --oneline -1)"
        echo "  Push by hand (no --autostash: this git does not have it):"
        echo "    git fetch origin $BRANCH && git merge --no-edit -X ours FETCH_HEAD && git push origin $BRANCH"
    fi
fi

echo
echo "==================================================================="
echo "[finalize_pilot] DONE at $(date -u +%FT%TZ)"
echo "==================================================================="
