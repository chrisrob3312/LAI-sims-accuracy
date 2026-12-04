#!/usr/bin/env bash
# ============================================================================
# fixref-palindromic-test.sh
#
# Measure, directly, the artefact that most likely caused the August-to-rerun
# reversal in the reference-panel result.
#
# Background. Until the rebuild, 1a_prep-mxb-liftover_clm.sh ran
#   bcftools +fixref -- -f <hg38> -m flip -d
# In `flip` mode fixref "skips ambiguous pairs: A/T or C/G" and `-d` drops what
# it skipped, so every palindromic SNP left the MXB cohort -- the array-data
# recipe applied to forward-strand WGS calls. HGDP + 1000 Genomes and Almarri
# kept theirs, so the merged panel had no MXB record at any A/T or C/G site
# (part of MXB's 61.9% whole-cohort missingness) and the merge fills a missing
# record as homozygous reference. The rebuild uses `flip-all`, which keeps
# them. WORKFLOW.md "1a" documents both.
#
# A PCA of the August panel against the rebuilt one cannot be run: the August
# merged panel no longer exists on disk (01_merged_phased_panel was rebuilt
# 2026-11-12/14, and the only other copy, .stage_hg38_all_samples, is a
# 156-byte stub). This measures the mechanism itself instead, which is both
# cheaper and more direct.
#
# What it does, on ONE chromosome, writing only into a scratch directory:
#   1. runs fixref in `flip-all` mode   (the rebuild's recipe)
#   2. runs fixref in `flip` mode       (the August recipe)
#   3. reports, for each: records kept, palindromic records kept, and the
#      count of palindromic sites at which ANY MXB sample is non-reference --
#      the information the August panel could not carry.
#
# THE PRODUCTION PANEL IS NOT TOUCHED. Nothing is written under
# 01_merged_phased_panel; OUT_DIR defaults to a scratch path and is created
# fresh. The script reads the MXB post-liftover intermediate, not the panel.
#
# Usage:
#   CHR=22 bash scripts/fixref-palindromic-test.sh
#   CHR=22 OUT_DIR=/path/to/scratch bash scripts/fixref-palindromic-test.sh
#
# Needs bcftools and the hg38 reference, so run it inside the pipeline env:
#   module load anaconda3/2024.06
#   source "$(conda info --base)/etc/profile.d/conda.sh"
#   conda activate shapeit5
# ============================================================================
set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank}"
CHR="${CHR:-22}"
OUT_DIR="${OUT_DIR:-${PROJECT_ROOT}/09_fixref_test}"

echo "[fixref-test] chr${CHR}"
echo "[fixref-test] writing ONLY into ${OUT_DIR} -- the production panel is untouched"
mkdir -p "$OUT_DIR"

command -v bcftools > /dev/null || { echo "ERROR: bcftools not on PATH -- activate shapeit5" >&2; exit 1; }

# --- locate the inputs, from 1a_prep-mxb-liftover_clm.sh -------------------
# 1a step 3 writes the normalised, pre-fixref MXB calls; step 4 is the fixref
# this test re-runs two ways. Look the names up rather than assume them, and
# say which file was used.
# 1a calls it REF_FA, and its default path says b38 rather than hg38 or
# GRCh38, so take the variable's default rather than pattern-matching a path.
HG38="${HG38:-${REF_FA:-}}"
if [ -z "$HG38" ]; then
    HG38=$(sed -n 's/^REF_FA="\${REF_FA:-\(.*\)}"$/\1/p' \
             "$(dirname "$0")/../1a_prep-mxb-liftover_clm.sh" 2>/dev/null | head -1 || true)
fi
echo "[fixref-test] hg38 reference: ${HG38:-NOT FOUND}"
[ -n "$HG38" ] && [ -s "$HG38" ] || {
    echo "ERROR: set HG38=<path to the GRCh38 fasta>; 1a's copy could not be read" >&2; exit 1; }

IN_VCF="${IN_VCF:-}"
if [ -z "$IN_VCF" ]; then
    for cand in \
        "${PROJECT_ROOT}/01_merged_phased_panel/mxb_norm.chr${CHR}.bcf" \
        "${PROJECT_ROOT}/01_merged_phased_panel/mxb_lifted.chr${CHR}.bcf" \
        "${PROJECT_ROOT}/00_mxb/mxb_norm.chr${CHR}.bcf"; do
        [ -s "$cand" ] && { IN_VCF="$cand"; break; }
    done
fi
echo "[fixref-test] input: ${IN_VCF:-NOT FOUND}"
[ -n "$IN_VCF" ] && [ -s "$IN_VCF" ] || {
    echo "ERROR: no MXB chr${CHR} input found. Set IN_VCF=<the post-norm, pre-fixref MXB bcf>." >&2
    echo "       Candidates looked for are listed above; 1a step 3 is what writes it." >&2
    exit 1; }

echo "[fixref-test] NOTE: if the input above is mxb_lifted.chr${CHR}.bcf it has ALREADY had"
echo "              fixref applied once (flip-all, per the rebuild). Re-running flip on it"
echo "              measures what flip would have dropped from THAT set, which is still the"
echo "              quantity of interest, but say so when reporting the number."

# --- the two recipes ------------------------------------------------------
run_mode () {
    local mode="$1" out="${OUT_DIR}/mxb.chr${CHR}.${1}.bcf"
    echo
    echo "--- fixref -m ${mode} -d ---"
    bcftools +fixref "$IN_VCF" -Ob -o "$out" -- -f "$HG38" -m "$mode" -d 2>&1 | sed 's/^/    /'
    bcftools index -f "$out"
    echo "$out"
}

OUT_ALL=$(run_mode flip-all | tail -1)
OUT_FLIP=$(run_mode flip     | tail -1)

# --- what each recipe kept -----------------------------------------------
# A palindromic SNP is one whose two alleles are complementary: A/T or C/G.
count_all ()  { bcftools view -H "$1" | wc -l; }
count_pal ()  { bcftools view -H "$1" \
                  | awk '($4=="A"&&$5=="T")||($4=="T"&&$5=="A")||($4=="C"&&$5=="G")||($4=="G"&&$5=="C")' \
                  | wc -l; }
# Palindromic sites carrying real information: at least one MXB genotype that
# is not homozygous reference. These are exactly the sites the August panel
# could not represent, because the cohort had no record there and the merge
# filled homozygous reference.
count_pal_nonref () {
    bcftools view -H "$1" \
      | awk '($4=="A"&&$5=="T")||($4=="T"&&$5=="A")||($4=="C"&&$5=="G")||($4=="G"&&$5=="C")' \
      | awk '{ for (i = 10; i <= NF; i++) { split($i, g, ":"); if (g[1] ~ /1/) { print; break } } }' \
      | wc -l
}

echo
echo "==================================================================="
printf '%-26s %14s %14s\n' "chr${CHR}" "flip-all (now)" "flip (August)"
printf '%-26s %14s %14s\n' "records kept" "$(count_all "$OUT_ALL")" "$(count_all "$OUT_FLIP")"
printf '%-26s %14s %14s\n' "palindromic kept" "$(count_pal "$OUT_ALL")" "$(count_pal "$OUT_FLIP")"
printf '%-26s %14s %14s\n' "  of those, MXB non-ref" "$(count_pal_nonref "$OUT_ALL")" "$(count_pal_nonref "$OUT_FLIP")"
echo "==================================================================="
echo
echo "Reading it: the August recipe should keep ZERO palindromic records. The"
echo "'MXB non-ref' row under flip-all is the number of informative MXB sites"
echo "the August panel silently filled as homozygous reference on this one"
echo "chromosome -- the size of the artefact."
echo
echo "Outputs are in ${OUT_DIR} and can be deleted once the numbers are recorded."
