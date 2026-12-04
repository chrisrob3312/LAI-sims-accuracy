#!/usr/bin/env bash
# ============================================================================
# common-sites.sh
#
# Build the per-combo site lists that let RFMix and FLARE be scored on the
# same markers.
#
# Why this is needed. RFMix is scored on an identical site set for every
# reference panel. FLARE is not: min-mac=50 drops reference markers whose
# minor-allele count is below 50, so a larger reference admits more markers.
# Measured over the finished grid, FLARE is scored on 15-23% of RFMix's
# whole-genome calls, and on monotonically more sites as the panel grows
# (212.1M calls at HGDP n=31 through 326.6M at PEL+EAS n=587). So neither
# RFMix-against-FLARE nor FLARE-across-panels is currently a fair comparison.
#
# What this writes. For every (track, panel, chromosome) that BOTH callers
# finished at a given density, the intersection of the two .Lat3 position
# columns, one hg38 position per line:
#
#   ${OUT_ROOT}/<density>/<track>.<panel>.chr<N>.pos
#
# Pass that directory to accuracy_v2.R as SITES_DIR and BOTH callers are then
# scored on exactly those positions.
#
# Read-only with respect to the pipeline: it only reads .Lat3 files and
# writes into OUT_ROOT.
#
# Usage:
#   ADMIX_POP=Brasa GEN=12 TRACK=NAT bash scripts/common-sites.sh
#   ADMIX_POP=MexLike GEN=16 TRACK=NATMXB bash scripts/common-sites.sh
#
# Environment (all have defaults):
#   PROJECT_ROOT  pipeline root
#   ADMIX_POP     Brasa | MexLike
#   GEN           12 | 16
#   TRACK         NAT | NATMXB
#   CHIP_NAME     chip tag, default gsa_jessica
#   PANELS        space-separated; default is every panel that exists
#   CHRS          space-separated; default 1..22
#   OUT_ROOT      default ${PROJECT_ROOT}/04_common_sites/${ADMIX_POP}/gen${GEN}
# ============================================================================
set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank}"
ADMIX_POP="${ADMIX_POP:-Brasa}"
GEN="${GEN:-12}"
TRACK="${TRACK:-NAT}"
CHIP_NAME="${CHIP_NAME:-gsa_jessica}"
PANELS="${PANELS:-NAT_HGDP NAT_HGDPMXB NAT_HGDPMXB_FULL NAT_HOMOG NAT_PEL NAT_PEL_EAS}"
CHRS="${CHRS:-$(seq 1 22)}"
OUT_ROOT="${OUT_ROOT:-${PROJECT_ROOT}/04_common_sites/${ADMIX_POP}/gen${GEN}}"

# The four directories the finished grid wrote into, from finalize_pilot.sbatch
# lines 42-46 and its flare-to-lat3.py call (FLARE's .Lat3 go in <dir>/lat3).
RFMIX_WGS="${PROJECT_ROOT}/03_rfmix/${ADMIX_POP}/gen${GEN}"
RFMIX_CHIP="${PROJECT_ROOT}/03_rfmix/chip_${CHIP_NAME}/${ADMIX_POP}/gen${GEN}"
FLARE_WGS="${PROJECT_ROOT}/03_flare/${ADMIX_POP}/gen${GEN}/lat3"
FLARE_CHIP="${PROJECT_ROOT}/03_flare_${CHIP_NAME}/${ADMIX_POP}/gen${GEN}/lat3"

printf '[common-sites] %s gen%s track %s\n' "$ADMIX_POP" "$GEN" "$TRACK"
for d in "$RFMIX_WGS" "$RFMIX_CHIP" "$FLARE_WGS" "$FLARE_CHIP"; do
    printf '  %-6s %s\n' "$([ -d "$d" ] && echo ok || echo MISSING)" "$d"
done

# Positions column of a .Lat3, sorted and unique, for reporting counts only.
# The file is space-separated with position in column 1 (3b line 401 and
# scripts/flare-to-lat3.py write the same layout).
lat3_pos () { awk '{print $1}' "$1" | sort -n -u; }

# Intersection of the two position columns.
#
# NOT `comm` on `sort -n` output: comm compares byte by byte, so it needs
# lexicographic order, and positions on chr1 run from 5 to 9 digits. Feeding
# it numerically sorted input makes it warn "file N is not in sorted order",
# exit non-zero, and undercount the overlap. A hash join has no collation to
# get wrong and needs no sort at all; the ~1.8M positions of a whole-genome
# RFMix chromosome are a few tens of MB in awk.
lat3_common () {
    awk 'NR == FNR { a[$1]; next } ($1 in a) { print $1 }' "$1" "$2" | sort -n -u
}

build_density () {
    local density="$1" rdir="$2" fdir="$3"
    local outdir="${OUT_ROOT}/${density}"
    [ -d "$rdir" ] && [ -d "$fdir" ] || {
        printf '  [%s] skipped: a caller directory is missing\n' "$density"; return 0; }
    mkdir -p "$outdir"
    local made=0 skipped=0
    for panel in $PANELS; do
        for chr in $CHRS; do
            local base="${TRACK}.${panel}.gen${GEN}_chr${chr}"
            local rf="${rdir}/${base}.Lat3" ff="${fdir}/${base}.Lat3"
            if [ ! -s "$rf" ] || [ ! -s "$ff" ]; then
                skipped=$((skipped + 1)); continue
            fi
            local out="${outdir}/${TRACK}.${panel}.chr${chr}.pos"
            # write-then-rename: a reader must never see a partial list
            local tmp="${out}.tmp.$$"
            lat3_common "$rf" "$ff" > "$tmp"
            local n; n=$(wc -l < "$tmp")
            if [ "$n" -lt 100 ]; then
                printf '  [%s] %s chr%-2s WARNING: only %s common sites, not written\n' \
                    "$density" "$panel" "$chr" "$n"
                rm -f "$tmp"; skipped=$((skipped + 1)); continue
            fi
            mv -f "$tmp" "$out"
            made=$((made + 1))
            if [ "$chr" = 1 ]; then
                printf '  [%s] %-18s chr1: RFMix %s, FLARE %s, common %s\n' \
                    "$density" "$panel" \
                    "$(lat3_pos "$rf" | wc -l)" "$(lat3_pos "$ff" | wc -l)" "$n"
            fi
        done
    done
    printf '  [%s] wrote %s site lists, skipped %s combos\n' "$density" "$made" "$skipped"
}

build_density wgs  "$RFMIX_WGS"  "$FLARE_WGS"
build_density chip "$RFMIX_CHIP" "$FLARE_CHIP"

printf '[common-sites] done -- pass these to accuracy_v2.R as SITES_DIR:\n'
printf '    %s/wgs\n    %s/chip\n' "$OUT_ROOT" "$OUT_ROOT"
