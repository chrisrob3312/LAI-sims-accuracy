#!/usr/bin/env bash
# ----------------------------------------------------------------------------
# SLURM directives
# ----------------------------------------------------------------------------
#SBATCH --job-name=3b_chip
#SBATCH --partition=atkinson,mhgcp
# DO NOT REMOVE mhgcp-t* FROM THIS EXCLUSION TO GAIN CONCURRENCY.
#
# Those nodes' CPUs lack instructions the SHAPEIT5 / bcftools builds in this
# conda env are compiled with. A task dispatched to one dies instantly with
# SIGILL -- exit 132, ~3 seconds wall clock, ~2 MB RSS, and an EMPTY log,
# because the binary never reaches its first write.
#
# Measured 2026-11-07 on a 594-task chunk array run with the exclusion lifted:
#   270 / 270 tasks that landed on t02,t05,t06,t07,t08,t10,t11  FAILED
#     0 / 57  tasks that landed on a01, m00                     failed
#
# They look attractive because sinfo shows them idle with free CPUs. They are
# idle because nothing that needs these instruction sets can run there. An
# earlier 1d_almarri failure on t02 -- empty logs, 4 MB RSS, never explained
# -- was the same thing.
#
# mhgcp-c02 WAS on this list and has been removed deliberately. It has the
# same specs as c00 and c01 (56 CPUs, 232 GB), both of which run this software
# without trouble and were never excluded, and no evidence ties c02 to the
# instruction-set problem above -- no task ever landed on it. The exclusion
# looks like it dates from c02 simply being busy. Re-add it only if a task
# actually fails there, and write down what happened.
#SBATCH --exclude=mhgcp-t01,mhgcp-t02,mhgcp-t03,mhgcp-t04,mhgcp-t05,mhgcp-t06,mhgcp-t07,mhgcp-t08,mhgcp-t09,mhgcp-t10,mhgcp-t11,mhgcp-t12
#SBATCH --time-min=04:00:00
#SBATCH --time=72:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --array=1-198
#SBATCH --output=/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank/logs/3b_rfmix_task%a_%j.out
#SBATCH --error=/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank/logs/3b_rfmix_task%a_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=Christina.magyar@bcm.edu

# ============================================================================
# DESCRIPTION
# ============================================================================
# Modernized replacement for wgs-simulation-rfmix-jointcall.sh. Builds RFMix
# v1 inputs and runs RFMix across the 4 reference panels x 2 sim-tracks grid
# from the merged + jointly phased panel produced by 1c_phasing-jointcall_clm.sh.
#
# Reference panels (inner dim of comparison grid):
#   1. NAT_HGDP        HGDP-NAT-rfmix + IBS + YRI                    (legacy)
#   2. NAT_PEL         1KG PEL + IBS + YRI                            (requires pel_rfmix.txt)
#   3. NAT_PEL_EAS     1KG PEL+EAS + IBS + YRI                        (requires pel_eas_rfmix.txt)
#   4. NAT_HGDPMXB     HGDP-NAT-rfmix + MXB-rfmix + IBS + YRI         (NEW)
#
# Sim tracks (outer dim, produced by 2b_simulation_clm.sh):
#   NAT       HGDP-NAT donors only       (legacy)
#   NATMXB    HGDP-NAT + MXB donors      (NEW)
#
# SLURM array 1-22 (per-chrom). One (ADMIX_POP, GEN) per submission; loops
# over panels and sim tracks within each chr task. RFMix v1.5.4 is
# single-threaded per run, so the inner loop is sequential.
#
# Output structure (under $RFMIX_OUTDIR/$ADMIX_POP/gen$GEN/):
#   <track>.<panel>.gen${GEN}_chr${i}.alleles / .classes / .snp_locations / .map
#   <track>.<panel>.gen${GEN}_chr${i}.rfmix.2.Viterbi.txt    (RFMix output)
#   <track>.<panel>.gen${GEN}_chr${i}.Lat3                   (accuracy-prep ready)
# ============================================================================

# ----------------------------------------------------------------------------
# Variable configuration  --  paths and tunables (override via env vars at submit time)
# ----------------------------------------------------------------------------
CONDA_ENV="${CONDA_ENV:-shapeit5}"

# Project root -- all outputs anchored under this so nothing collides with
# other lab members' work.
PROJECT_ROOT="${PROJECT_ROOT:-/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank}"
# Repo root -- BASH_SOURCE under sbatch points at /var/spool, so we fall back
# through SLURM_SUBMIT_DIR before resolving from BASH_SOURCE.
REPO_DIR="${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"

# Phased panel from 1c_phasing-jointcall_clm.sh (chr-stripped, contigs 1..22)
PANEL_DIR="${PANEL_DIR:-${PROJECT_ROOT}/01_merged_phased_panel}"
PANEL_TPL="${PANEL_TPL:-${PANEL_DIR}/merged_chr%s.shapeit5_phased.softunion_maf005.rechr.bcf}"

# Sample-ID lists for the 4 panels (panel keep-files from build-panel-keep-files.sh)
KEEP_DIR="${KEEP_DIR:-panel_keep_files}"
REFS="${REFS:-reference_ids}"
NAT_HGDP_RFMIX="${NAT_HGDP_RFMIX:-${REFS}/amr_rfmix.txt}"
NAT_HGDPMXB_RFMIX="${NAT_HGDPMXB_RFMIX:-${REFS}/amr_hgdpmxb_rfmix.txt}"
NAT_HGDPMXB_FULL_RFMIX="${NAT_HGDPMXB_FULL_RFMIX:-${PROJECT_ROOT}/panel_keep_files/panel5_HGDPMXB_FULL_IBS_YRI.keep}"
# panel 5 keep-file is HGDP-NAT + ALL 50 MXB + IBS + YRI; the AMR portion alone
# is amr_rfmix + mxb_rfmix + mxb_simu (built lazily below if needed).
IBS_RFMIX="${IBS_RFMIX:-${REFS}/eur_rfmix.txt}"
YRI_RFMIX="${YRI_RFMIX:-${REFS}/afr_rfmix.txt}"
PEL_RFMIX="${PEL_RFMIX:-${REFS}/pel_rfmix.txt}"               # supply if running panel 2
PEL_EAS_RFMIX="${PEL_EAS_RFMIX:-${REFS}/pel_eas_rfmix.txt}"   # supply if running panel 3

# Tools
# RFMIX_DIR holds the compiled RFMix v1 binaries (PopPhased/, TrioPhased/).
# ANCESTRY_PIPELINE_PY3_DIR holds our Py3-ported copies of Jessica's Py2
# shapeit2rfmix.py and RunRFMix.py (system python is Py3, originals fail).
# RunRFMix.py must still be invoked from inside RFMIX_DIR because it calls
# ./PopPhased/RFMix_PopPhased via a relative path.
RFMIX_DIR="${RFMIX_DIR:-/storage/atkinson/shared_resources/past_members/jessica_mauer/lai/RFMix_v1.5.4}"
ANCESTRY_PIPELINE_PY3_DIR="${ANCESTRY_PIPELINE_PY3_DIR:-${REPO_DIR}/scripts/ancestry_pipeline_py3}"

# RFMix-format genetic map (3 cols: pos chr cM)
GMAP_DIR="${GMAP_DIR:-/storage/atkinson/shared_resources/reference/genetic_maps/genetic_maps_shapeit4/genetic_maps_b38}"
GMAP_TPL="${GMAP_TPL:-${GMAP_DIR}/chr%s.b38.rfmix.gmap.txt}"

# Simulation context (must match what 2b_simulation_clm.sh produced)
ADMIX_POP="${ADMIX_POP:-Brasa}"
GEN="${GEN:-12}"
SIM_DIR="${SIM_DIR:-${PROJECT_ROOT}/02_simulations/${ADMIX_POP}/gen${GEN}}"
NOTREF_FILE="${NOTREF_FILE:-${SIM_DIR}/${ADMIX_POP}.notref}"  # IDs of simulated admixed indivs

# Which panels to run (space-separated; comment out 2/3 if you don't have PEL lists yet)
# If pel_rfmix.txt / pel_eas_rfmix.txt exist (built by build-pel-panels.sh),
# auto-include panels 2 and 3 in addition to 1 and 4.
# Rebuild DEFAULT_PANELS unambiguously so PEL_EAS is not silently dropped when
# only pel_eas_rfmix.txt exists (the previous string-substitution was a no-op
# in that case).
DEFAULT_PANELS="NAT_HGDP"
[[ -s "${REFS}/pel_rfmix.txt"     ]] && DEFAULT_PANELS="${DEFAULT_PANELS} NAT_PEL"
[[ -s "${REFS}/pel_eas_rfmix.txt" ]] && DEFAULT_PANELS="${DEFAULT_PANELS} NAT_PEL_EAS"
DEFAULT_PANELS="${DEFAULT_PANELS} NAT_HGDPMXB NAT_HGDPMXB_FULL"
PANELS_TO_RUN="${PANELS_TO_RUN:-$DEFAULT_PANELS}"

# Sim tracks to run (space-separated)
TRACKS_TO_RUN="${TRACKS_TO_RUN:-NAT NATMXB}"
TRACKS_TO_RUN="${TRACKS_TO_RUN//+/ }"    # the driver joins tracks with + (sbatch --export splits on commas)

# RFMix params (legacy values)
RFMIX_E="${RFMIX_E:-2}"
RFMIX_W="${RFMIX_W:-0.2}"
RFMIX_N="${RFMIX_N:-5}"

# Outputs
RFMIX_OUTDIR="${RFMIX_OUTDIR:-${PROJECT_ROOT}/03_rfmix}"

# ---- CHIP-DENSITY EXTENSION -------------------------------------------------
# CHIP_NAME picks the chip label used in the output subdir. CHIP_SNPS_TPL is
# a printf-style template pointing to a per-chr SNP list of "chr:pos" entries,
# one per line. Passing CHIP_NAME "wgs" (or unsetting CHIP_SNPS_TPL) makes this
# script behave exactly like the parent 3b (full-WGS density).
#
# Only the admixed haps get filtered; reference haps stay full-WGS. When
# shapeit2rfmix intersects admixed + ref sites, the intersection reduces to
# ~the chip sites present in the phased panel — mirroring how a real chip-
# genotyped Latino cohort would look post-imputation when queried against a
# full-WGS reference (Illumina GSA v3 ~600K, Omni2.5 ~2.4M, MEGA ~1.7M).
CHIP_NAME="${CHIP_NAME:-wgs}"
CHIP_SNPS_TPL="${CHIP_SNPS_TPL:-}"
# Put outputs in a chip-scoped subdir so they never overwrite the parent
# 3b run's Lat3/done markers.
RFMIX_OUTDIR="${RFMIX_OUTDIR%/}/chip_${CHIP_NAME}"
LOGDIR="${LOGDIR:-${PROJECT_ROOT}/logs}"

set -euo pipefail

: "${SLURM_ARRAY_TASK_ID:?must run as SLURM array job (sbatch --array=1-198 ...)}"
THREADS=${SLURM_CPUS_PER_TASK:-4}

# ----------------------------------------------------------------------------
# Per-combo fan-out: one SLURM task = one (chr, track, panel). Enumerate the
# combo grid deterministically so TASK_ID -> (chr, track, panel) is stable
# across submissions. Chr is the OUTER dim, combo is the INNER dim:
#   task 1..N_COMBOS   -> chr 1, combos in listed order
#   task N_COMBOS+1..  -> chr 2, ...
# If PANELS/TRACKS shrink (e.g. no PEL), N_COMBOS < 9 and trailing task IDs
# with chr > 22 exit 0 (over-provisioned array is harmless).
# ----------------------------------------------------------------------------
combos=()
for track in $TRACKS_TO_RUN; do
    for panel in $PANELS_TO_RUN; do
        if [[ "$track" == "NATMXB" && "$panel" == "NAT_HGDPMXB_FULL" ]]; then continue; fi
        combos+=("${track}|${panel}")
    done
done
N_COMBOS=${#combos[@]}
[[ "$N_COMBOS" -gt 0 ]] || { echo "ERROR: empty combo grid"; exit 1; }

TID=$((SLURM_ARRAY_TASK_ID - 1))
CHR=$((TID / N_COMBOS + 1))
CIDX=$((TID % N_COMBOS))
if [[ "$CHR" -gt 22 ]]; then
    echo "[task ${SLURM_ARRAY_TASK_ID}] chr=${CHR} out of range (N_COMBOS=${N_COMBOS}) -- no-op"
    exit 0
fi
COMBO="${combos[$CIDX]}"
TASK_TRACK="${COMBO%|*}"
TASK_PANEL="${COMBO#*|}"
echo "[task ${SLURM_ARRAY_TASK_ID}] chr=${CHR} track=${TASK_TRACK} panel=${TASK_PANEL}"

# shellcheck disable=SC2059
PANEL=$(printf "$PANEL_TPL" "$CHR")
# shellcheck disable=SC2059
GMAP=$(printf "$GMAP_TPL" "$CHR")

[[ -s "$PANEL"        ]] || { echo "ERROR: missing $PANEL"; exit 1; }
[[ -s "$GMAP"         ]] || { echo "ERROR: missing $GMAP"; exit 1; }
[[ -d "$RFMIX_DIR"    ]] || { echo "ERROR: missing $RFMIX_DIR"; exit 1; }
[[ -s "$NOTREF_FILE"  ]] || { echo "ERROR: missing $NOTREF_FILE (IDs of simulated admixed indivs)"; exit 1; }

WORKDIR="${RFMIX_OUTDIR}/${ADMIX_POP}/gen${GEN}"
mkdir -p "$WORKDIR" "$LOGDIR"

module load anaconda3/2024.06
# shellcheck disable=SC1091
source "$(conda info --base)/etc/profile.d/conda.sh"
set +u
conda activate "$CONDA_ENV"
set -u

# Prevent system anaconda3 from leaking Python into subprocesses on some nodes
unset PYTHONHOME PYTHONPATH
export PATH="${CONDA_PREFIX}/bin:${PATH}"

# Pin OpenBLAS / OMP / MKL to single-thread. numpy pulls in OpenBLAS which,
# left to spawn one thread per available CPU on the node, deadlocks or stalls
# when 2-3 combos are running in parallel plus RFMix's own OpenMP threading.
# We saw the same OpenBLAS symptom on mab; single-thread everywhere fixes it.
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

# The .haps/.sample consistency check (the August chr13 cache, below).
# shellcheck source=scripts/haps-guard.sh
source "${REPO_DIR}/scripts/haps-guard.sh" || { echo "ERROR: cannot read ${REPO_DIR}/scripts/haps-guard.sh"; exit 1; }

# ----------------------------------------------------------------------------
# Helper: per-pop .haps/.sample for one panel-component (NAT, IBS, YRI, etc.)
# ----------------------------------------------------------------------------
extract_haps () {
    local label="$1" keep_file="$2"
    local out="${WORKDIR}/${label}_chr${CHR}"
    # Extract .haps only if cached FOR THIS LIST (expensive plink2 pass). The
    # cache is keyed by the keep list's contents, not just its label: when a
    # reference list changes (eur_rfmix.txt / afr_rfmix.txt went back to 1KG
    # IBS / YRI on 17 Nov) the old haplotypes must not be reused under the
    # same IBS_1KG / YRI_1KG name.
    local want; want=$(awk 'NF {print $1}' "$keep_file" | sort -u | md5sum | cut -c1-32)
    # ...and only while the cached pair is whole and newer than the panel: in
    # August chr13's NAT_PEL_chr13.sample was a header with no individuals
    # beside an intact .haps, and "the .haps exists" reused it (haps-guard.sh).
    local why="" msg
    if [[ ! -s "${out}.haps" || "$(cat "${out}.keep.md5" 2>/dev/null)" != "$want" ]]; then
        why="not cached for this list"
    elif [[ "$PANEL" -nt "${out}.haps" ]]; then
        why="the panel is newer than the cached .haps"
    elif ! msg=$(haps_pair_check "${out}.haps" "${out}.sample"); then
        why="the cached pair is inconsistent: ${msg}"
    fi
    if [[ -n "$why" ]]; then
        echo "[$(date +%T)] [chr${CHR}] ${label}: extracting (${why})"
        # Every task of this chromosome may run this. plink2 writes under a
        # private prefix and the pair is RENAMED into place, the cache marker
        # last, so a concurrent task either sees the old pair or the new one,
        # never a half-written .haps (1 Dec: the chip-cut file, written in
        # place, failed 11 tasks that read it mid-write). Two tasks that both
        # extract write identical content, so either rename order is fine --
        # which is what lets the prep lock below be advisory.
        local tmp="${out}.new.$$"
        rm -f "${out}.keep.md5"
        if ! plink2 --bcf "$PANEL" \
               --keep <(awk '{print 0, $1}' "$keep_file") \
               --export haps \
               --threads "$THREADS" \
               --out "$tmp" \
               > "${out}.plink.log" 2>&1; then
            echo "ERROR: [chr${CHR}] plink2 --export haps failed for ${label}; ${out}.plink.log:" >&2
            cat "${out}.plink.log" >&2
            rm -f "${tmp}".*
            return 1
        fi
        if [[ ! -s "${tmp}.haps" || ! -s "${tmp}.sample" ]]; then
            echo "ERROR: [chr${CHR}] ${label}: plink2 exited 0 but wrote no ${tmp}.haps/.sample" >&2
            rm -f "${tmp}".*
            return 1
        fi
        mv -f "${tmp}.haps" "${out}.haps"
        mv -f "${tmp}.sample" "${out}.sample"
        rm -f "${tmp}".*
        echo "$want" > "${out}.keep.md5.$$" && mv -f "${out}.keep.md5.$$" "${out}.keep.md5"
    fi

    # Rebuild .sample in SHAPEIT 7-column format UNCONDITIONALLY. Older cached
    # runs may have left a 3-col plink2-native header that shapeit2rfmix.py
    # rejects with 'Shapeit sample file appears to be incorrect'. Skip only if
    # the file already looks 7-col.
    local first
    first=$(head -1 "${out}.sample" 2>/dev/null)
    if [[ "$first" != "ID_1 ID_2 missing father mother sex plink_pheno" ]]; then
        {
            echo "ID_1 ID_2 missing father mother sex plink_pheno"
            echo "0 0 0 D D D B"
            sed '1,2d' "${out}.sample" | awk '{print $1, $2, $3, 0, 0, 0, -9}'
        } > "${out}.sample.rewrite.$$"
        mv -f "${out}.sample.rewrite.$$" "${out}.sample"
    fi
    if ! msg=$(haps_pair_check "${out}.haps" "${out}.sample"); then
        echo "ERROR: [chr${CHR}] ${label}: ${msg} -- not handing RFMix an inconsistent pair" >&2
        return 1
    fi
}

# ----------------------------------------------------------------------------
# Early exit: skip prep entirely if this combo is already complete. Honors both
# the .done marker AND a line-count backfill against .map (job 3562984 finished
# 33 combos before the .done guard existed).
# ----------------------------------------------------------------------------
_out_prefix_check="${WORKDIR}/${TASK_TRACK}.${TASK_PANEL}.gen${GEN}_chr${CHR}"
if [[ -f "${_out_prefix_check}.done" && -s "${_out_prefix_check}.Lat3" ]]; then
    echo "[$(date +%T)] [chr${CHR}] [$TASK_TRACK/$TASK_PANEL] .done marker present, skipping task"
    exit 0
fi
_map_check="${_out_prefix_check}_chr${CHR}.map"    # shapeit2rfmix doubles the chr suffix
if [[ -s "${_out_prefix_check}.Lat3" && -s "$_map_check" ]]; then
    _n_lat3=$(wc -l < "${_out_prefix_check}.Lat3")
    _n_map=$(wc -l < "$_map_check")
    if [[ "$_n_lat3" -eq "$_n_map" && "$_n_lat3" -gt 0 ]]; then
        touch "${_out_prefix_check}.done"
        echo "[$(date +%T)] [chr${CHR}] [$TASK_TRACK/$TASK_PANEL] backfilled .done for legacy Lat3 (${_n_lat3} sites) -- skipping task"
        exit 0
    fi
fi

# ----------------------------------------------------------------------------
# Chr-scoped prep phase: extract_haps + build_ref for THIS chr, guarded by a
# flock so concurrent tasks on the same chr don't race on plink2 outputs.
# extract_haps is already idempotent (skips if .haps exists), so followers
# just walk through and return fast.
# ----------------------------------------------------------------------------
_prep_lock="${WORKDIR}/.prep_chr${CHR}.lock"
mkdir -p "$WORKDIR"
: > "$_prep_lock" 2>/dev/null || true

(
    # flock can fail outright on this shared filesystem: chip task 3790266_11
    # of 30 Nov died at 3 seconds with "flock: 9: Resource deadlock avoided"
    # (EDEADLK) before the prep ran at all. Its status was never checked, and
    # under set -e the task simply ended. Retry, then give up loudly -- never
    # run the prep unlocked beside another task's plink2.
    # ADVISORY ONLY. It keeps tasks of one chromosome from each running the
    # same plink2 pass, which is wasted work, not a correctness problem:
    # extract_haps renames its output into place, so concurrent extractions
    # are safe. So a lock that is refused, or held by a task that is stuck,
    # must never strand this one -- on 1 Dec all 19 tasks still "running"
    # were blocked here on an unbounded `flock -x 9`, 4 CPUs each doing
    # nothing, with 1.6 days still to burn before the time limit, and chip
    # task 3790266_11 had already died outright on EDEADLK with its status
    # unchecked.
    if flock -x -w "${PREP_LOCK_WAIT:-900}" 9; then
        echo "[$(date +%T)] [chr${CHR}] prep lock held"
    else
        echo "[$(date +%T)] [chr${CHR}] NOTE: prep lock not acquired after ${PREP_LOCK_WAIT:-900}s -- continuing without it (extraction renames its output into place, so this is safe; it may duplicate another task's plink2 pass)" >&2
    fi
    echo "[$(date +%T)] [chr${CHR}] extracting per-pop reference haps (prep-lock held)"
    extract_haps NAT_HGDP        "$NAT_HGDP_RFMIX"
    extract_haps NAT_HGDPMXB     "$NAT_HGDPMXB_RFMIX"
    extract_haps IBS_1KG         "$IBS_RFMIX"
    extract_haps YRI_1KG         "$YRI_RFMIX"
    if [[ -s "$PEL_RFMIX" ]]; then extract_haps NAT_PEL "$PEL_RFMIX"; fi
    if [[ -s "$PEL_EAS_RFMIX" ]]; then extract_haps NAT_PEL_EAS "$PEL_EAS_RFMIX"; fi

    # Panel 5 (HGDP-NAT + ALL 50 MXB) -- AMR = amr_rfmix + mxb_rfmix + mxb_simulation
    {
        cat "${REFS}/amr_rfmix.txt" "${REFS}/mxb_rfmix.txt" "${REFS}/mxb_simulation.txt"
    } > "${WORKDIR}/_NAT_HGDPMXB_FULL_keep.chr${CHR}.txt"
    extract_haps NAT_HGDPMXB_FULL "${WORKDIR}/_NAT_HGDPMXB_FULL_keep.chr${CHR}.txt"

    # .ref keep-files for shapeit2rfmix (sample order: NAT then EUR then AFR)
    build_ref () {
        local panel="$1" nat_label="$2"
        local ref="${WORKDIR}/REF_${panel}.chr${CHR}.ref"
        sed '1,2d' "${WORKDIR}/${nat_label}_chr${CHR}.sample" | awk '{print $2}' > "$ref"
        sed '1,2d' "${WORKDIR}/IBS_1KG_chr${CHR}.sample"      | awk '{print $2}' >> "$ref"
        sed '1,2d' "${WORKDIR}/YRI_1KG_chr${CHR}.sample"      | awk '{print $2}' >> "$ref"
    }
    build_ref NAT_HGDP         NAT_HGDP
    build_ref NAT_HGDPMXB      NAT_HGDPMXB
    build_ref NAT_HGDPMXB_FULL NAT_HGDPMXB_FULL
    [[ -s "${WORKDIR}/NAT_PEL_chr${CHR}.haps"     ]] && build_ref NAT_PEL     NAT_PEL     || true
    [[ -s "${WORKDIR}/NAT_PEL_EAS_chr${CHR}.haps" ]] && build_ref NAT_PEL_EAS NAT_PEL_EAS || true
    echo "[$(date +%T)] [chr${CHR}] prep complete"
) 9<>"$_prep_lock"

# ----------------------------------------------------------------------------
# For each (track, panel): shapeit2rfmix.py -> RFMix v1 -> Viterbi recoding
# ----------------------------------------------------------------------------
run_panel_track () {
    local track="$1" panel="$2"

    # Panel 5 (NAT_HGDPMXB_FULL) puts ALL 50 MXB in the reference. Pairing it
    # with the NATMXB sim track would put the 25 MXB-simu donors in BOTH the
    # simulated haplotypes AND the reference, biasing TPR upward. Skip that
    # combination.
    if [[ "$panel" == "NAT_HGDPMXB_FULL" && "$track" == "NATMXB" ]]; then
        echo "[chr${CHR}] [$track/$panel] skipping: donor/reference overlap -- panel 5 only valid against NAT track"
        return 0
    fi

    local nat_label
    case "$panel" in
        NAT_HGDP)          nat_label="NAT_HGDP" ;;
        NAT_HGDPMXB)       nat_label="NAT_HGDPMXB" ;;
        NAT_HGDPMXB_FULL)  nat_label="NAT_HGDPMXB_FULL" ;;
        NAT_PEL)           nat_label="NAT_PEL" ;;
        NAT_PEL_EAS)       nat_label="NAT_PEL_EAS" ;;
        *) echo "ERROR: unknown panel $panel"; exit 1 ;;
    esac
    local nat_haps="${WORKDIR}/${nat_label}_chr${CHR}.haps"
    [[ -s "$nat_haps" ]] || { echo "[chr${CHR}] [$track/$panel] missing $nat_haps -- skipping"; return 0; }

    # Idempotency: skip only when a '.done' marker exists AND .Lat3 is non-empty.
    # If a run was SIGKILL'd mid-way, RFMix leaves a truncated Viterbi and
    # sed+paste produce a non-empty but WRONG .Lat3, so -s on .Lat3 alone
    # would falsely skip.
    #
    # Backfill path: legacy runs from before the .done marker existed left
    # valid .Lat3 files with no marker. Retroactively write .done when the
    # existing .Lat3 line count matches the .map (single source of truth for
    # site count). This lets us skip completed work from job 3562984 without
    # a separate one-time cleanup pass.
    local out_prefix="${WORKDIR}/${track}.${panel}.gen${GEN}_chr${CHR}"
    if [[ -f "${out_prefix}.done" && -s "${out_prefix}.Lat3" ]]; then
        echo "[$(date +%T)] [chr${CHR}] [$track/$panel] .done marker present + .Lat3 non-empty, skipping combo"
        return 0
    fi
    local _map="${out_prefix}_chr${CHR}.map"    # shapeit2rfmix doubles the chr suffix
    if [[ -s "${out_prefix}.Lat3" && -s "$_map" ]]; then
        local _n_lat3=$(wc -l < "${out_prefix}.Lat3")
        local _n_map=$(wc -l < "$_map")
        if [[ "$_n_lat3" -eq "$_n_map" && "$_n_lat3" -gt 0 ]]; then
            touch "${out_prefix}.done"
            echo "[$(date +%T)] [chr${CHR}] [$track/$panel] backfilled .done for legacy Lat3 (${_n_lat3} sites) -- skipping"
            return 0
        else
            echo "[$(date +%T)] [chr${CHR}] [$track/$panel] stale Lat3 (${_n_lat3} vs .map=${_n_map}) -- will rerun"
        fi
    fi
    # Clear any partial artifacts from a prior interrupted run so we start clean.
    rm -f "${out_prefix}.done" "${out_prefix}.Lat3" \
          "${out_prefix}.rfmix.${RFMIX_E}.Viterbi.txt" \
          "${out_prefix}.rfmix.${RFMIX_E}.ForwardBackward.txt" \
          "${out_prefix}.rfmix.${RFMIX_E}.SNPsPerWindow.txt" \
          "${out_prefix}.rfmix.log.txt" \
          "${out_prefix}.recoded" "${out_prefix}.mappin" 2>/dev/null || true

    local admixed_haps="${SIM_DIR}/${track}.${ADMIX_POP}.chr${CHR}.haps"
    local admixed_sample_raw="${SIM_DIR}/${track}.${ADMIX_POP}.chr${CHR}.sample"
    [[ -s "$admixed_haps" ]] || { echo "ERROR: missing $admixed_haps -- run 2b_simulation_clm.sh first"; exit 1; }

    # Chip-density hook: filter admixed haps to chip SNPs when CHIP_SNPS_TPL set.
    # SHAPEIT .haps col 3 = physical position, so a chr:pos SNP list matches
    # after prepending "${CHR}:". Reference haps stay full-WGS; shapeit2rfmix's
    # subsequent intersection reduces to chip ∩ WGS ≈ chip density in the panel.
    if [[ -n "$CHIP_SNPS_TPL" ]]; then
        # shellcheck disable=SC2059
        local chip_snps
        chip_snps=$(printf "$CHIP_SNPS_TPL" "$CHR")
        [[ -s "$chip_snps" ]] || { echo "ERROR: missing chip SNP list $chip_snps"; return 1; }
        local admixed_haps_chip="${WORKDIR}/${track}.${ADMIX_POP}.chr${CHR}.chip_${CHIP_NAME}.haps"
        # Shared by every task of this chromosome in both chip arms; written to a
        # temporary name and renamed, never read half-written (1 Dec: 12 chip tasks
        # failed on a file another task was still writing).
        bash "${REPO_DIR}/scripts/chip-filter-haps.sh" "$admixed_haps" "$chip_snps" "$CHR" "$admixed_haps_chip" || return 1
        admixed_haps="$admixed_haps_chip"
    fi

    # 2b emits a 3-col .sample header (ID_1 ID_2 missing) but shapeit2rfmix.py
    # requires the SHAPEIT 7-col header. Normalize into a work copy per (track,chr).
    local admixed_sample="${WORKDIR}/${track}.${ADMIX_POP}.chr${CHR}.7col.sample"
    if [[ ! -s "$admixed_sample" || "$admixed_sample_raw" -nt "$admixed_sample" ]]; then
        {
            echo "ID_1 ID_2 missing father mother sex plink_pheno"
            echo "0 0 0 D D D B"
            sed '1,2d' "$admixed_sample_raw" | awk '{print $1, $2, $3, 0, 0, 0, -9}'
        } > "${admixed_sample}.tmp.$$"
        mv -f "${admixed_sample}.tmp.$$" "$admixed_sample"   # renamed whole: tasks of this chromosome share it
    fi

    # The simulated individuals: the .haps must hold exactly the .sample's
    # individuals, and every ID in NOTREF_FILE must be among them --
    # shapeit2rfmix.py keeps the --admixed_keep IDs it finds and silently drops
    # the rest, so a mismatch would score RFMix on fewer individuals, or none.
    local msg nmiss
    if ! msg=$(haps_pair_check "$admixed_haps" "$admixed_sample"); then
        echo "ERROR: [chr${CHR}] [$track/$panel] simulated cohort: ${msg}"
        return 1
    fi
    nmiss=$(awk 'NR == FNR { if (FNR > 2) s[$2] = 1; next } NF && !($1 in s)' "$admixed_sample" "$NOTREF_FILE" | wc -l)
    if [[ "$nmiss" -gt 0 ]]; then
        echo "ERROR: [chr${CHR}] [$track/$panel] ${nmiss} ID(s) of ${NOTREF_FILE} are not in ${admixed_sample_raw}"
        return 1
    fi

    local ref_keep="${WORKDIR}/REF_${panel}.chr${CHR}.ref"

    echo "[$(date +%T)] [chr${CHR}] [$track/$panel] shapeit2rfmix"
    python -u "${ANCESTRY_PIPELINE_PY3_DIR}/shapeit2rfmix.py" \
        --shapeit_hap_ref     "${nat_haps},${WORKDIR}/IBS_1KG_chr${CHR}.haps,${WORKDIR}/YRI_1KG_chr${CHR}.haps" \
        --shapeit_hap_admixed "$admixed_haps" \
        --shapeit_sample_ref     "${WORKDIR}/${nat_label}_chr${CHR}.sample,${WORKDIR}/IBS_1KG_chr${CHR}.sample,${WORKDIR}/YRI_1KG_chr${CHR}.sample" \
        --shapeit_sample_admixed "$admixed_sample" \
        --chr "$CHR" \
        --genetic_map "$GMAP" \
        --ref_keep "$ref_keep" \
        --admixed_keep "$NOTREF_FILE" \
        --out "$out_prefix"

    echo "[$(date +%T)] [chr${CHR}] [$track/$panel] RFMix v1"
    # TrioPhased -- matches Honorato-Mauer 2025 AJHG protocol. Our admixed
    # haps come from SHAPEIT5 population phasing, which has <1% switch error
    # on modern WGS; TrioPhased's phase-correct assumption is close enough
    # in practice (Honorato-Mauer used the same combo and reported ~85-90%
    # accuracy). The earlier "PopPhased is required" call was made when the
    # observed near-random output was blamed on TrioPhased -- but the real
    # bug was the RFMix-v2 gmap column-order mismatch (5305ecf); TrioPhased
    # per se was fine. Reverting because PopPhased on WGS-scale panels needs
    # >32 GB per task and 6-40h per combo, while TrioPhased fits in 16-32 GB
    # and runs in 3-8h.
    ( cd "$RFMIX_DIR" && python -u "${ANCESTRY_PIPELINE_PY3_DIR}/RunRFMix.py" \
        -e "$RFMIX_E" -w "$RFMIX_W" -n "$RFMIX_N" -G "$GEN" \
        --num-threads "$THREADS" \
        --use-reference-panels-in-EM \
        --forward-backward \
        TrioPhased \
        "${out_prefix}_chr${CHR}.alleles" \
        "${out_prefix}.classes" \
        "${out_prefix}_chr${CHR}.snp_locations" \
        -o "${out_prefix}.rfmix" )

    # Viterbi recoding: 1->0 (NAT), 2->1 (EUR), 3->2 (AFR)  -- matches accuracy.R input
    echo "[$(date +%T)] [chr${CHR}] [$track/$panel] recode Viterbi -> Lat3"
    # Guard: refuse to recode from a truncated RFMix output. Line count of the
    # Viterbi text should equal the site count that shapeit2rfmix wrote to the
    # .map file (both are per-site). Mismatch => RFMix was killed mid-run.
    local vit="${out_prefix}.rfmix.${RFMIX_E}.Viterbi.txt"
    local map="${out_prefix}_chr${CHR}.map"
    [[ -s "$vit" ]] || { echo "[chr${CHR}] [$track/$panel] MISSING Viterbi output -- RFMix failed"; return 1; }
    [[ -s "$map" ]] || { echo "[chr${CHR}] [$track/$panel] MISSING .map -- shapeit2rfmix failed"; return 1; }
    local n_vit=$(wc -l < "$vit")
    local n_map=$(wc -l < "$map")
    if [[ "$n_vit" -ne "$n_map" ]]; then
        echo "[chr${CHR}] [$track/$panel] TRUNCATED: Viterbi has ${n_vit} lines, .map has ${n_map} -- likely killed mid-write"
        return 1
    fi
    sed -e 's/1/0/g' -e 's/2/1/g' -e 's/3/2/g' "$vit" > "${out_prefix}.recoded"
    awk '{print $1, $3}' "$map" | sed 's/:.*//g' > "${out_prefix}.mappin"
    paste "${out_prefix}.mappin" "${out_prefix}.recoded" | sed 's/\t/ /g' > "${out_prefix}.Lat3"
    rm -f "${out_prefix}.recoded" "${out_prefix}.mappin"
    # Final sanity: .Lat3 must have same line count as Viterbi/map. If so, we're done.
    local n_lat3=$(wc -l < "${out_prefix}.Lat3")
    if [[ "$n_lat3" -eq "$n_map" && "$n_lat3" -gt 0 ]]; then
        touch "${out_prefix}.done"
        echo "[$(date +%T)] [chr${CHR}] [$track/$panel] COMPLETE (${n_lat3} sites) -- .done marker written"
        # Reclaim ForwardBackward files. They average 8-12 GB each and 3b
        # doesn't consume them downstream (accuracy_v2.R reads only .Lat3 +
        # truth .hanc). A full 198-combo run leaks ~2 TB otherwise.
        local reclaimed=0
        for _fb in "${out_prefix}".rfmix.[012].ForwardBackward.txt; do
            [[ -s "$_fb" ]] || continue
            reclaimed=$((reclaimed + $(stat -c%s "$_fb")))
            rm -f "$_fb"
        done
        [[ "$reclaimed" -gt 0 ]] && \
            echo "[$(date +%T)] [chr${CHR}] [$track/$panel] reclaimed $((reclaimed / 1073741824)) GB of ForwardBackward files"
    else
        echo "[chr${CHR}] [$track/$panel] BAD .Lat3 (${n_lat3} vs .map=${n_map}) -- not marking done"
        return 1
    fi
}

# -----------------------------------------------------------------------------
# Run ONLY this task's assigned combo. The array is fanned out per (chr,
# track, panel), so one SLURM task = one combo. RFMix v1 gets all this task's
# CPUs via --num-threads.
# -----------------------------------------------------------------------------
combo_log="${WORKDIR}/_combo_${TASK_TRACK}_${TASK_PANEL}_chr${CHR}.log"
echo "[$(date +%T)] [chr${CHR}] [$TASK_TRACK/$TASK_PANEL] START (log: $(basename "$combo_log"))"
set +e
run_panel_track "$TASK_TRACK" "$TASK_PANEL" >> "$combo_log" 2>&1
rc=$?
set -e
echo "[$(date +%T)] [chr${CHR}] [$TASK_TRACK/$TASK_PANEL] END rc=${rc}"
exit "$rc"
