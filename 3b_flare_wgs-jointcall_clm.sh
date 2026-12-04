#!/usr/bin/env bash
#SBATCH --job-name=3b_flare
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
#SBATCH --time-min=02:00:00
#SBATCH --time=48:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --array=1-198
#SBATCH --output=/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank/logs/3b_flare_task%a_%j.out
#SBATCH --error=/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank/logs/3b_flare_task%a_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=Christina.magyar@bcm.edu
# ============================================================================
# 3b_flare_wgs-jointcall_clm.sh
#
# FLARE local ancestry on the SAME grid as 3b_wgs-rfmix-jointcall_clm.sh:
# the same (track x panel x chromosome) decomposition, the same simulated
# individuals, the same reference panels, the same genetic map.
#
# WHY THE GRID MUST MATCH EXACTLY. The question is "RFMix versus FLARE", so
# the only thing allowed to differ between the two sweeps is the method. If
# FLARE ran on a different panel set, or on re-simulated individuals, or with
# its own subset of chromosomes, a difference in accuracy would not be
# attributable to the method. The task-ID decomposition below is therefore
# copied from 3b, not reinvented, and both arrays are submitted with the same
# ADMIX_POP, GEN, TRACKS_TO_RUN and PANELS_TO_RUN.
#
# WHAT FLARE NEEDS, AND HOW IT DIFFERS FROM RFMix v1
#   RFMix v1 wants .alleles/.classes/.snp_locations built by shapeit2rfmix.py.
#   FLARE wants VCFs:
#     ref=        phased reference VCF (the panel samples)
#     ref-panel=  two columns, sample <TAB> ancestry  (NAT / EUR / AFR)
#     gt=         phased target VCF (the simulated admixed individuals)
#     map=        PLINK-format genetic map
#   so this script converts rather than reusing 3b's intermediates.
#
# The simulated individuals come out of 2b as SHAPEIT .haps/.sample; section 2
# writes them as a VCF in the reference's REF/ALT (2b's .haps lists ALT
# first). The reference comes from the merged phased panel BCF, subset to the
# panel's keep-file and then to the target's sites, so FLARE gets one marker
# list. Fixed 30 Nov, before any FLARE task had completed: the .haps -> VCF
# step and the map's layout stopped every task, and the chip crop's contig
# name every chip task. Checked end to end the same day (2b -> this script ->
# scripts/flare-to-lat3.py, FLARE 0.6.0 built from source, a three-population
# test panel on chr22): 99.4% of haplotype-sites called right at WGS density,
# 95.1% on a one-in-three chip crop.
#
# OUTPUT: <track>.<panel>.gen${GEN}_chr${CHR}.anc.vcf.gz
#   FORMAT/AN1 and AN2 per sample per site, plus an ##ANCESTRY= header naming
#   the ancestry codes. That is the layout the accuracy reader expects, and
#   the same layout the recorded truth tracts are written in, so truth and
#   calls are read by one reader.
#
# Usage (mirroring the RFMix submission):
#   ADMIX_POP=Brasa GEN=12 sbatch --array=1-198%15 3b_flare_wgs-jointcall_clm.sh
# ============================================================================
set -euo pipefail

CONDA_ENV="${CONDA_ENV:-shapeit5}"
PROJECT_ROOT="${PROJECT_ROOT:-/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank}"
REPO_DIR="${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"
REFS="${REFS:-${REPO_DIR}/reference_ids}"

PANEL_DIR="${PANEL_DIR:-${PROJECT_ROOT}/01_merged_phased_panel}"
PANEL_TPL="${PANEL_TPL:-${PANEL_DIR}/merged_chr%s.shapeit5_phased.softunion_maf005.rechr.bcf}"
KEEP_DIR="${KEEP_DIR:-${PROJECT_ROOT}/panel_keep_files}"

# Same reference-ID lists 3b uses, so the panels are identical.
NAT_HGDP_RFMIX="${NAT_HGDP_RFMIX:-${REFS}/amr_rfmix.txt}"
NAT_HGDPMXB_RFMIX="${NAT_HGDPMXB_RFMIX:-${REFS}/amr_hgdpmxb_rfmix.txt}"
# Panel 5's NAT component, built per task exactly as 3b builds it: HGDP NAT +
# all 50 MXB (amr_rfmix + mxb_rfmix + mxb_simulation). NOT the panel5 keep
# file: that file is the WHOLE panel -- it also holds the IBS and YRI IDs -- so
# every one of them landed under NAT and again under EUR/AFR, and the duplicate
# check below stopped every NAT_HGDPMXB_FULL task. Set this to override.
NAT_HGDPMXB_FULL_RFMIX="${NAT_HGDPMXB_FULL_RFMIX:-}"
# The HOMOG fork swaps ONLY the Indigenous American component for its
# homogeneity-filtered list, keeping the same IBS and YRI references as every
# other panel. That is the comparison it is for: whether filtering the NAT
# reference on ADMIXTURE Q improves NAT calls. Swapping all three components
# at once would confound which one caused a change.
NAT_HOMOG_RFMIX="${NAT_HOMOG_RFMIX:-${REFS}/amr_homog_rfmix.txt}"
IBS_RFMIX="${IBS_RFMIX:-${REFS}/eur_rfmix.txt}"
YRI_RFMIX="${YRI_RFMIX:-${REFS}/afr_rfmix.txt}"
PEL_RFMIX="${PEL_RFMIX:-${REFS}/pel_rfmix.txt}"
PEL_EAS_RFMIX="${PEL_EAS_RFMIX:-${REFS}/pel_eas_rfmix.txt}"

# FLARE jar. No conda package, so this is a path to flare.jar.
# FLARE is distributed as a single jar by the Browning lab; there is no conda
# package. Searched in a few plausible places so a working install is picked
# up without an env var, but NOT guessed silently: if none is found the error
# says where to get it.
_flare_default=""
for _p in "${PROJECT_ROOT}/software/flare.jar" \
          "/storage/atkinson/shared_resources/software/flare/flare.jar" \
          "/storage/atkinson/shared_resources/software/flare.jar" \
          "${HOME}/software/flare.jar" \
          "${HOME}/flare.jar"; do
    [[ -s "$_p" ]] && { _flare_default="$_p"; break; }
done
FLARE_JAR="${FLARE_JAR:-$_flare_default}"
FLARE_XMX="${FLARE_XMX:-}"      # derived from the allocation below if unset
FLARE_GEN="${FLARE_GEN:-}"      # defaults to GEN (the simulated generations)
FLARE_MIN_MAC="${FLARE_MIN_MAC:-50}"
FLARE_SEED="${FLARE_SEED:-20261105}"

# The genetic map 2b simulates with (3 columns: bp, rate, cM, under a "1 0 0"
# first line). FLARE wants PLINK's 4 (chrom, id, cM, bp); section 3 rewrites
# it per task.
GMAP_DIR="${GMAP_DIR:-${REPO_DIR}/resources/gmap_hg38}"
GMAP_TPL="${GMAP_TPL:-${GMAP_DIR}/chr%s.hg38.gmap.txt}"

# CHIP density. Unset = WGS. Set both to run FLARE at array density, so the
# RFMix-vs-FLARE comparison exists at chip density too and not only on WGS.
#
# The crop is applied to the REFERENCE AND THE TARGET ALIKE. Cropping only the
# target would leave FLARE a WGS reference panel to match array data against,
# which is a different (and easier) problem than the one RFMix is given in 5c,
# so the comparison would not be like for like.
CHIP_NAME="${CHIP_NAME:-}"
CHIP_SNPS_TPL="${CHIP_SNPS_TPL:-}"

ADMIX_POP="${ADMIX_POP:-Brasa}"
GEN="${GEN:-12}"
SIM_DIR="${SIM_DIR:-${PROJECT_ROOT}/02_simulations/${ADMIX_POP}/gen${GEN}}"
FLARE_OUTDIR="${FLARE_OUTDIR:-${PROJECT_ROOT}/03_flare${CHIP_NAME:+_${CHIP_NAME}}}"

TRACKS_TO_RUN="${TRACKS_TO_RUN:-NAT NATMXB}"
TRACKS_TO_RUN="${TRACKS_TO_RUN//+/ }"    # the driver joins tracks with + (sbatch --export splits on commas)
DEFAULT_PANELS="NAT_HGDP"
[[ -s "$PEL_RFMIX"     ]] && DEFAULT_PANELS="${DEFAULT_PANELS} NAT_PEL"
[[ -s "$PEL_EAS_RFMIX" ]] && DEFAULT_PANELS="${DEFAULT_PANELS} NAT_PEL_EAS"
DEFAULT_PANELS="${DEFAULT_PANELS} NAT_HGDPMXB NAT_HGDPMXB_FULL"
PANELS_TO_RUN="${PANELS_TO_RUN:-$DEFAULT_PANELS}"

THREADS=${SLURM_CPUS_PER_TASK:-4}

# Heap derived from the allocation, never set independently: a JVM given a
# heap larger than its cgroup grows until the kernel kills it, which is how
# 1b lost a whole array. Quarter of the allocation reserved for non-heap use.
if [[ -z "$FLARE_XMX" && -n "${SLURM_MEM_PER_NODE:-}" ]]; then
    _hdr=$(( SLURM_MEM_PER_NODE / 4 )); [[ "$_hdr" -lt 4096 ]] && _hdr=4096
    _heap=$(( (SLURM_MEM_PER_NODE - _hdr) / 1024 )); [[ "$_heap" -lt 4 ]] && _heap=4
    FLARE_XMX="${_heap}g"
fi
FLARE_XMX="${FLARE_XMX:-8g}"

module load anaconda3/2024.06
# shellcheck disable=SC1091
source "$(conda info --base)/etc/profile.d/conda.sh"
set +u
conda activate "$CONDA_ENV"
set -u
unset PYTHONHOME PYTHONPATH
export PATH="${CONDA_PREFIX}/bin:${PATH}"

# ---------------------------------------------------------------------------
# Task decomposition -- COPIED from 3b_wgs so the two sweeps line up task for
# task. Changing it here would silently compare different cells.
# ---------------------------------------------------------------------------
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
echo "[task ${SLURM_ARRAY_TASK_ID}] heap -Xmx${FLARE_XMX}, ${THREADS} threads"

PANEL=$(printf "$PANEL_TPL" "$CHR")
GMAP=$(printf "$GMAP_TPL" "$CHR")
WORKDIR="${FLARE_OUTDIR}/${ADMIX_POP}/gen${GEN}"
TMP="${WORKDIR}/tmp/chr${CHR}.${TASK_TRACK}.${TASK_PANEL}"
mkdir -p "$WORKDIR"

# The .anc.vcf.gz is moved into place only after FLARE exits cleanly (section
# 3), so its presence means a finished task and the task is skipped.
OUT_PREFIX="${WORKDIR}/${TASK_TRACK}.${TASK_PANEL}.gen${GEN}_chr${CHR}"
if [[ -s "${OUT_PREFIX}.anc.vcf.gz" ]]; then
    echo "[$(date +%T)] ${OUT_PREFIX}.anc.vcf.gz exists -- skipping"
    exit 0
fi

# This task's scratch folder starts empty. A failed earlier attempt leaves its
# files here (every task of the 30 Nov arrays did: ref.chrN.vcf.gz + .tbi),
# and bcftools index refuses to overwrite an index unless the data file is
# newer -- which a same-second rerun, or a clock difference on shared storage,
# breaks. One task per (density, cohort, chromosome, track, panel) folder.
rm -rf "$TMP"
mkdir -p "$TMP"

if [[ -z "$FLARE_JAR" || ! -s "$FLARE_JAR" ]]; then
    cat >&2 <<EOF
ERROR: flare.jar not found.

  Looked in:
    ${PROJECT_ROOT}/software/flare.jar
    /storage/atkinson/shared_resources/software/flare/flare.jar
    /storage/atkinson/shared_resources/software/flare.jar
    ${HOME}/software/flare.jar
    ${HOME}/flare.jar

  FLARE is one jar from the Browning lab, no conda package:
    mkdir -p ${PROJECT_ROOT}/software
    wget -O ${PROJECT_ROOT}/software/flare.jar https://faculty.washington.edu/browning/flare.jar
    java -jar ${PROJECT_ROOT}/software/flare.jar  # prints usage if it works

  Or point at an existing copy:
    FLARE_JAR=/path/to/flare.jar sbatch ... 3b_flare_wgs-jointcall_clm.sh

  If it is already somewhere else on this cluster:
    find /storage/atkinson -name 'flare*.jar' 2>/dev/null
EOF
    exit 1
fi
for f in "$PANEL" "$GMAP"; do
    [[ -s "$f" ]] || { echo "ERROR: missing $f"; exit 1; }
done
# FLARE's jar is compiled for Java 11 (class file version 55). The cluster's
# default java is 8 (version 52), which fails with
#     UnsupportedClassVersionError: admix/AdmixMain has been compiled by a
#     more recent version of the Java Runtime
# at class-load time -- after the job has started and the reference VCF has
# been built. So the version is checked up front, and a newer JDK inside the
# conda env is preferred over the system one when present.
JAVA_BIN="${JAVA_BIN:-}"
if [[ -z "$JAVA_BIN" ]]; then
    if [[ -x "${CONDA_PREFIX}/bin/java" ]]; then JAVA_BIN="${CONDA_PREFIX}/bin/java"
    else JAVA_BIN="$(command -v java || true)"; fi
fi
[[ -n "$JAVA_BIN" ]] || { echo "ERROR: no java on PATH (FLARE is a jar)"; exit 1; }
# "1.8.0_x" -> 8 ; "11.0.2" / "17.0.1" -> 11 / 17
JAVA_VER=$("$JAVA_BIN" -version 2>&1 | awk -F'"' '/version/ {print $2; exit}' \
           | awk -F. '{ if ($1=="1") print $2; else print $1 }')
echo "[$(date +%T)] java: ${JAVA_BIN} (major ${JAVA_VER:-?}); FLARE: ${FLARE_JAR}"
if [[ -z "$JAVA_VER" || "$JAVA_VER" -lt 11 ]]; then
    cat >&2 <<EOF
ERROR: FLARE needs Java 11 or newer; ${JAVA_BIN} is major ${JAVA_VER:-unknown}.

  Install one into the conda env (simplest, no module needed):
    conda install -n ${CONDA_ENV} -c conda-forge openjdk=17
  or point at an existing JDK:
    JAVA_BIN=/path/to/jdk-17/bin/java sbatch ... 3b_flare_wgs-jointcall_clm.sh
  or look for a module:
    module avail java 2>&1 | head
EOF
    exit 1
fi

# ---------------------------------------------------------------------------
# 1. The reference VCF and its ancestry map.
#
# ref-panel is sample <TAB> ancestry. The three ancestries are the three
# components the simulation actually used, so FLARE is asked the same question
# RFMix is: NAT, EUR, AFR.
# ---------------------------------------------------------------------------
case "$TASK_PANEL" in
    NAT_HGDP)           NAT_LIST="$NAT_HGDP_RFMIX" ;;
    NAT_PEL)            NAT_LIST="$PEL_RFMIX" ;;
    NAT_PEL_EAS)        NAT_LIST="$PEL_EAS_RFMIX" ;;
    NAT_HGDPMXB)        NAT_LIST="$NAT_HGDPMXB_RFMIX" ;;
    NAT_HGDPMXB_FULL)
        if [[ -n "$NAT_HGDPMXB_FULL_RFMIX" ]]; then NAT_LIST="$NAT_HGDPMXB_FULL_RFMIX"
        else
            NAT_LIST="${TMP}/nat_hgdpmxb_full.txt"
            cat "${REFS}/amr_rfmix.txt" "${REFS}/mxb_rfmix.txt" "${REFS}/mxb_simulation.txt" \
                | awk 'NF && !seen[$1]++ {print $1}' > "$NAT_LIST"
        fi ;;
    NAT_HOMOG)          NAT_LIST="$NAT_HOMOG_RFMIX" ;;
    *) echo "ERROR: unknown panel ${TASK_PANEL}"; exit 1 ;;
esac
[[ -s "$NAT_LIST" ]] || { echo "ERROR: missing NAT list $NAT_LIST for ${TASK_PANEL}"; exit 1; }

REF_PANEL="${TMP}/ref_panel.txt"
: > "$REF_PANEL"
awk 'NF {print $1"\tNAT"}' "$NAT_LIST"  >> "$REF_PANEL"
awk 'NF {print $1"\tEUR"}' "$IBS_RFMIX" >> "$REF_PANEL"
awk 'NF {print $1"\tAFR"}' "$YRI_RFMIX" >> "$REF_PANEL"

# A sample in two ancestry lists would be trained as two ancestries at once.
DUPS=$(cut -f1 "$REF_PANEL" | sort | uniq -d | wc -l)
[[ "$DUPS" -eq 0 ]] || {
    echo "ERROR: ${DUPS} sample(s) appear under more than one ancestry in ${TASK_PANEL}" >&2
    cut -f1 "$REF_PANEL" | sort | uniq -d | awk 'NR<=10' >&2
    exit 2; }

REF_IDS="${TMP}/ref_ids.txt"
cut -f1 "$REF_PANEL" > "$REF_IDS"
REF_VCF="${TMP}/ref.chr${CHR}.vcf.gz"
echo "[$(date +%T)] [chr${CHR}] reference: $(wc -l < "$REF_IDS") samples from $(basename "$PANEL")"
bcftools view -S "$REF_IDS" --force-samples --threads "$THREADS" -Oz -o "$REF_VCF" "$PANEL"
bcftools index -f -t "$REF_VCF"

N_REF_IN_VCF=$(bcftools query -l "$REF_VCF" | wc -l)
if [[ "$N_REF_IN_VCF" -lt "$(wc -l < "$REF_IDS")" ]]; then
    echo "[$(date +%T)] [chr${CHR}] NOTE: $(( $(wc -l < "$REF_IDS") - N_REF_IN_VCF )) reference IDs absent from the panel"
    # Keep ref-panel and the VCF in step; FLARE errors on a named sample it
    # cannot find, and --force-samples above already dropped them silently.
    bcftools query -l "$REF_VCF" | sort > "${TMP}/_present.txt"
    awk 'NR==FNR{k[$1];next} ($1 in k)' "${TMP}/_present.txt" "$REF_PANEL" > "${REF_PANEL}.tmp"
    mv "${REF_PANEL}.tmp" "$REF_PANEL"
fi

# ---------------------------------------------------------------------------
# 2. The target VCF: the simulated admixed individuals.
#    2b writes SHAPEIT .haps/.sample; FLARE wants VCF.
# ---------------------------------------------------------------------------
HAPS="${SIM_DIR}/${TASK_TRACK}.${ADMIX_POP}.chr${CHR}.haps"
SAMP="${SIM_DIR}/${TASK_TRACK}.${ADMIX_POP}.chr${CHR}.sample"
[[ -s "$HAPS" ]] || { echo "ERROR: missing $HAPS (run 2b first)"; exit 1; }
[[ -s "$SAMP" ]] || { echo "ERROR: missing $SAMP"; exit 1; }
# The pair must agree (5 + 2 x individuals columns, first and last line): the
# check the RFMix arms run on every cached .haps (scripts/haps-guard.sh).
# shellcheck source=scripts/haps-guard.sh
source "${REPO_DIR}/scripts/haps-guard.sh" || { echo "ERROR: cannot read ${REPO_DIR}/scripts/haps-guard.sh"; exit 1; }
if ! _msg=$(haps_pair_check "$HAPS" "$SAMP"); then
    echo "ERROR: [chr${CHR}] simulated cohort: ${_msg}"
    exit 1
fi

# The contig name every FLARE input must carry: the reference VCF's. The
# panel's .rechr.bcf has bare contigs ("1".."22"); the target VCF, the genetic
# map and the chip regions below are all written with this name.
CONTIG=$(bcftools index -s "$REF_VCF" | awk 'NR == 1 {print $1}')
[[ -n "$CONTIG" ]] || { echo "ERROR: [chr${CHR}] no contig with records in ${REF_VCF}"; exit 1; }

# The target VCF is written here, not by bcftools convert --hapsample2vcf,
# which cannot read 2b's .haps (30 Nov: "Wrong number of fields", exit 255,
# hidden behind a 2>/dev/null, so no FLARE task ever got past this step).
# Three properties of 2b's .haps decide how:
#   - it lists the panel's ALT allele first (plink2 --export haps codes ALT 0,
#     REF 1), so a VCF taken from its columns has REF and ALT swapped against
#     the reference VCF. Each site is matched to the reference by position and
#     written in the REFERENCE's REF/ALT, genotypes recoded to match; a site
#     whose two alleles are not the reference's pair stops the task.
#   - a site 2b's insert-map.pl placed outside the genetic map has position 0
#     (it sets both positions to 0). It has no position to match, the scorer
#     never scores it (truth and calls are joined on position), and it is left
#     out here and counted.
#   - one line per site, 5 + 2 x individuals fields, in .sample order.
GT_VCF="${TMP}/target.chr${CHR}.vcf.gz"
REF_SITES="${TMP}/ref_sites.chr${CHR}.tsv"
GT_REPORT="${TMP}/target_build.chr${CHR}.txt"
bcftools query -f '%POS\t%REF\t%ALT\n' "$REF_VCF" > "$REF_SITES"
echo "[$(date +%T)] [chr${CHR}] simulated haplotypes -> VCF, in the reference's REF/ALT (contig ${CONTIG})"
_rc=0
awk -v contig="$CONTIG" -v sfile="$SAMP" -v rfile="$REF_SITES" -v rep="$GT_REPORT" '
    BEGIN {
        while ((getline l < rfile) > 0) { split(l, f, "\t"); if (f[1] in ra) dup++; ra[f[1]] = f[2]; aa[f[1]] = f[3] }
        while ((getline l < sfile) > 0) { if (++ln > 2 && l ~ /[^ \t]/) { split(l, f, " "); s[++n] = f[2] } }
        print "##fileformat=VCFv4.2"
        print "##contig=<ID=" contig ">"
        print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
        h = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
        for (i = 1; i <= n; i++) h = h "\t" s[i]
        print h
    }
    NF != 5 + 2 * n { width++; next }
    $3 == 0         { zero++; next }
    !($3 in ra)     { absent++; next }
    {
        if (ra[$3] == $4 && aa[$3] == $5)      flip = 0
        else if (ra[$3] == $5 && aa[$3] == $4) flip = 1
        else { mism++; if (mism <= 5) ex = ex " " $3 ":" $4 "/" $5 "(ref " ra[$3] "/" aa[$3] ")"; next }
        line = contig "\t" $3 "\t.\t" ra[$3] "\t" aa[$3] "\t.\tPASS\t.\tGT"
        for (i = 6; i <= NF; i += 2) {
            a = $i; b = $(i + 1)
            if ((a != "0" && a != "1") || (b != "0" && b != "1")) { badgt++; next }
            if (flip) { a = 1 - a; b = 1 - b }
            line = line "\t" a "|" b
        }
        print line
        kept++; flipped += flip
    }
    END {
        printf "individuals %d; sites written %d (%d with REF/ALT swapped back to the reference); position 0, outside the genetic map in 2b: %d; not in the reference: %d; allele mismatch: %d%s; wrong field count: %d; non-0/1 haplotype: %d; duplicate reference positions: %d\n", \
            n, kept, flipped, zero, absent, mism, ex, width, badgt, dup > rep
        exit (kept == 0 || absent || mism || width || badgt || dup) ? 1 : 0
    }' "$HAPS" | bcftools view -Oz -o "$GT_VCF" || _rc=$?
cat "$GT_REPORT"
if [[ "${_rc:-0}" -ne 0 ]]; then
    echo "ERROR: [chr${CHR}] target VCF not built (exit ${_rc}); the counts above say why" >&2
    exit 1
fi
bcftools index -f -t "$GT_VCF"

# The reference on exactly the target's sites, so FLARE is handed one marker
# list in one orientation and nothing depends on how it matches the two files.
TARGET_SITES="${TMP}/target_sites.chr${CHR}.tsv"
bcftools query -f '%CHROM\t%POS\n' "$GT_VCF" > "$TARGET_SITES"
bcftools view -T "$TARGET_SITES" --threads "$THREADS" -Oz -o "${TMP}/ref.sites.chr${CHR}.vcf.gz" "$REF_VCF"
mv "${TMP}/ref.sites.chr${CHR}.vcf.gz" "$REF_VCF"
bcftools index -f -t "$REF_VCF"
N_REF_SITES=$(bcftools index -n "$REF_VCF")
N_GT_SITES=$(bcftools index -n "$GT_VCF")
if [[ "$N_REF_SITES" -ne "$N_GT_SITES" ]]; then
    echo "ERROR: [chr${CHR}] reference has ${N_REF_SITES} sites on the target's ${N_GT_SITES}" >&2
    exit 1
fi
echo "[$(date +%T)] [chr${CHR}] reference and target: ${N_GT_SITES} shared sites"

# --- optional chip crop, applied to BOTH sides --------------------------
if [[ -n "$CHIP_SNPS_TPL" ]]; then
    CHIP_SNPS=$(printf "$CHIP_SNPS_TPL" "$CHR")
    [[ -s "$CHIP_SNPS" ]] || { echo "ERROR: missing chip site list $CHIP_SNPS"; exit 1; }
    # The lists are chr:pos with a bare chromosome. The regions take the VCFs'
    # own contig name (CONTIG, from the reference): this line used to write
    # "chr"$1, but the .rechr.bcf panel is bare, so every chip task would have
    # cropped to nothing and stopped at the check below.
    CHIP_REG="${TMP}/chip_regions.chr${CHR}.txt"
    awk -F: -v c="$CONTIG" -v chr="$CHR" 'NF==2 && $1==chr {print c"\t"$2}' "$CHIP_SNPS" | sort -k1,1 -k2,2n > "$CHIP_REG"
    N_SITES=$(wc -l < "$CHIP_REG")
    echo "[$(date +%T)] [chr${CHR}] cropping to ${CHIP_NAME}: ${N_SITES} sites"
    for _v in REF GT; do
        _src="${TMP}/$( [[ $_v == REF ]] && echo ref || echo target ).chr${CHR}.vcf.gz"
        _dst="${_src%.vcf.gz}.chip.vcf.gz"
        # -T, not -R: a streaming targets filter, so this does not depend on
        # the index being usable for random access over ~600k scattered sites.
        bcftools view -T "$CHIP_REG" --threads "$THREADS" -Oz -o "$_dst" "$_src"
        bcftools index -f -t "$_dst"
        mv "$_dst" "$_src"; mv "${_dst}.tbi" "${_src}.tbi"
    done
    N_REF_SITES=$(bcftools index -n "$REF_VCF")
    N_GT_SITES=$(bcftools index -n "$GT_VCF")
    echo "[$(date +%T)] [chr${CHR}] after crop: ${N_REF_SITES} sites in the reference, ${N_GT_SITES} in the target"
    [[ "$N_REF_SITES" -gt 0 ]] || {
        echo "ERROR: chip crop left no sites. The site list and the panel" >&2
        echo "       probably disagree on contig naming or build." >&2; exit 5; }
    [[ "$N_REF_SITES" -eq "$N_GT_SITES" ]] || {
        echo "ERROR: [chr${CHR}] the crop left the reference and the target on different sites" >&2; exit 5; }
fi

N_GT=$(bcftools query -l "$GT_VCF" | wc -l)
echo "[$(date +%T)] [chr${CHR}] target: ${N_GT} simulated individuals"
[[ "$N_GT" -gt 0 ]] || { echo "ERROR: target VCF has no samples"; exit 1; }

# A simulated individual must never also be a reference haplotype: that is the
# circularity the whole benchmark is built to avoid, and it is cheap to assert
# here rather than infer from an implausibly good result.
OVERLAP=$(comm -12 <(bcftools query -l "$GT_VCF" | sort -u) \
                   <(bcftools query -l "$REF_VCF" | sort -u) | wc -l)
[[ "$OVERLAP" -eq 0 ]] || {
    echo "ERROR: ${OVERLAP} simulated individuals are also in the reference panel" >&2
    exit 3; }

# ---------------------------------------------------------------------------
# 3. FLARE.
# ---------------------------------------------------------------------------
# FLARE reads a PLINK map: 4 fields per line (chromosome, id, cM, bp), the
# chromosome named as in the VCFs, and it stops at the first line with fewer
# fields ("Map file format error", PlinkGenMap.divideByChrom in FLARE's
# source). resources/gmap_hg38 is the 3-column map 2b simulates with (bp,
# rate, cM) under a "1 0 0" first line that insert-map.pl skips as a header.
# It was handed to FLARE as it is, so no FLARE task could have run. It is
# rewritten here per task, skipping that first line as insert-map.pl does, so
# FLARE and the simulation use the same map points.
PLINK_MAP="${TMP}/map.chr${CHR}.plink.txt"
awk -v c="$CONTIG" 'NR == 1 { next }
    NF != 3 { bad++; next }
    { if (n++ && $1 <= p) order++; p = $1; print c, ".", $3, $1 }
    END { if (bad || order || !n) {
              printf "ERROR: %s: %d lines without 3 fields, %d positions out of order, %d map points\n", FILENAME, bad, order, n > "/dev/stderr"
              exit 1 } }' "$GMAP" > "$PLINK_MAP"
echo "[$(date +%T)] [chr${CHR}] genetic map: $(wc -l < "$PLINK_MAP") points from $(basename "$GMAP"), PLINK layout on contig ${CONTIG}"

GEN_ARG="${FLARE_GEN:-$GEN}"
echo "[$(date +%T)] [chr${CHR}] FLARE: gen=${GEN_ARG} (EM start value; FLARE re-estimates it) min-mac=${FLARE_MIN_MAC}"
# FLARE writes into the scratch folder; its files move next to the other
# combos only after it exits 0, the .anc.vcf.gz last. A task killed mid-run
# (time limit, memory) used to leave a partial .anc.vcf.gz under the final
# name, which the next submission skipped as finished.
FLARE_OUT="${TMP}/flare_out"
"$JAVA_BIN" "-Xmx${FLARE_XMX}" -jar "$FLARE_JAR" \
    ref="$REF_VCF" \
    ref-panel="$REF_PANEL" \
    gt="$GT_VCF" \
    map="$PLINK_MAP" \
    out="$FLARE_OUT" \
    nthreads="$THREADS" \
    gen="$GEN_ARG" \
    min-mac="$FLARE_MIN_MAC" \
    seed="$FLARE_SEED"

[[ -s "${FLARE_OUT}.anc.vcf.gz" ]] || {
    echo "ERROR: FLARE exited 0 but wrote no ${FLARE_OUT}.anc.vcf.gz" >&2; exit 4; }
for _f in "${FLARE_OUT}".*; do
    [[ "$_f" == "${FLARE_OUT}.anc.vcf.gz" ]] && continue
    mv "$_f" "${OUT_PREFIX}${_f#"${FLARE_OUT}"}"
done
mv "${FLARE_OUT}.anc.vcf.gz" "${OUT_PREFIX}.anc.vcf.gz"
bcftools index -f -t "${OUT_PREFIX}.anc.vcf.gz" \
    || echo "[$(date +%T)] [chr${CHR}] WARNING: could not index ${OUT_PREFIX}.anc.vcf.gz (flare-to-lat3.py reads it without an index)" >&2

# The ancestry codes in the header are what the accuracy reader maps calls
# through. If they are missing or in an unexpected order, every call is
# relabelled silently, so they are recorded here per task.
ANC_HDR=$(bcftools view -h "${OUT_PREFIX}.anc.vcf.gz" | grep '^##ANCESTRY' || true)
echo "[$(date +%T)] [chr${CHR}] ${ANC_HDR:-<no ##ANCESTRY header -- investigate>}"
N_OUT=$(bcftools query -l "${OUT_PREFIX}.anc.vcf.gz" | wc -l)
echo "[$(date +%T)] [chr${CHR}] DONE: ${N_OUT} individuals -> ${OUT_PREFIX}.anc.vcf.gz"

rm -rf "$TMP"
