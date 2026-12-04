#!/usr/bin/env bash
# ============================================================================
# palindromic-af-check.sh
#
# Confirm the REBUILT panel handles palindromic SNPs correctly, so we can say
# so in the methods instead of assuming it.
#
# Background. Until the rebuild the MXB prep ran `bcftools +fixref -m flip -d`,
# which drops every A/T and C/G SNP; on chr22 that removed 22,927 records, of
# which 22,860 carried a non-reference MXB genotype. The rebuild uses
# `flip-all`, which keeps them, and 1c refuses to merge cohorts whose fixref
# stamps disagree. All three current prep scripts (1a MXB, 1b_sgdp_raw,
# 1d Almarri) default to flip-all; only the retired 1b_sgdp_liftover
# hardcoded flip.
#
# What could still be wrong. `flip-all` KEEPS palindromic sites, so if the
# strand were ever misread for one cohort the result would no longer be a
# missing record -- it would be a silently MIRRORED allele frequency, p
# against 1-p. That is worse than dropping them, because nothing downstream
# would notice. This test looks for exactly that signature.
#
# The test. For one chromosome of the merged panel, compute the allele
# frequency of MXB and of the other AMR genomes separately, split the sites
# into palindromic (A/T, C/G) and not, and correlate the two frequencies
# within each class. Correct strand handling gives a similar positive
# correlation in both. A mirrored cohort gives a NEGATIVE correlation among
# palindromic sites and a positive one among the rest.
#
# Read-only on the panel: writes nothing outside OUT_DIR.
#
# Usage, inside the pipeline env:
#   CHR=22 bash scripts/palindromic-af-check.sh
# ============================================================================
set -euo pipefail

REPO_DIR="${REPO_DIR:-$(cd "$(dirname "$0")/.." && pwd)}"
PROJECT_ROOT="${PROJECT_ROOT:-/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank}"
CHR="${CHR:-22}"
PANEL="${PANEL:-${PROJECT_ROOT}/01_merged_phased_panel/merged_chr${CHR}.shapeit5_phased.softunion_maf005.bcf}"
MANIFEST="${MANIFEST:-${REPO_DIR}/reference_ids/lai_ref_panel_samples.tsv}"
OUT_DIR="${OUT_DIR:-${PROJECT_ROOT}/09_fixref_test}"
# Only sites that are segregating in the comparison group can show a mirror.
MIN_AF="${MIN_AF:-0.05}"

command -v bcftools > /dev/null || { echo "ERROR: bcftools not on PATH -- activate shapeit5" >&2; exit 1; }
[ -s "$PANEL" ]    || { echo "ERROR: no panel at $PANEL" >&2; exit 1; }
[ -s "$MANIFEST" ] || { echo "ERROR: no manifest at $MANIFEST" >&2; exit 1; }
mkdir -p "$OUT_DIR"

echo "[af-check] chr${CHR}"
echo "[af-check] panel:    $PANEL"
echo "[af-check] manifest: $MANIFEST"

# Groups for `fill-tags -S`: MXB against the other AMR genomes. Columns of the
# manifest are sample, cohort, pop, super_pop (header row names them).
GROUPS="${OUT_DIR}/af_groups.chr${CHR}.tsv"
awk -F'\t' 'NR > 1 && $4 == "AMR" {
        print $1 "\t" ($2 == "MXB" ? "MXB" : "AMRREF")
    }' "$MANIFEST" > "$GROUPS"
printf '[af-check] groups: MXB %s, other AMR %s\n' \
    "$(awk -F'\t' '$2=="MXB"' "$GROUPS" | wc -l)" \
    "$(awk -F'\t' '$2=="AMRREF"' "$GROUPS" | wc -l)"
[ -s "$GROUPS" ] || { echo "ERROR: no AMR samples found in the manifest" >&2; exit 1; }

echo "[af-check] computing per-group allele frequencies (one pass)..."
bcftools +fill-tags "$PANEL" -Ou -- -S "$GROUPS" -t AF 2>/dev/null \
  | bcftools query -f '%REF\t%ALT\t%INFO/AF_MXB\t%INFO/AF_AMRREF\n' \
  | awk -v min="$MIN_AF" '
      function pal(r, a) {
          return (r=="A"&&a=="T")||(r=="T"&&a=="A")||(r=="C"&&a=="G")||(r=="G"&&a=="C")
      }
      $3 != "." && $4 != "." {
          x = $3 + 0; y = $4 + 0
          # a mirror is only visible where the comparison group segregates
          if (y < min || y > 1 - min) next
          k = pal($1, $2) ? "pal" : "non"
          n[k]++; sx[k]+=x; sy[k]+=y; sxx[k]+=x*x; syy[k]+=y*y; sxy[k]+=x*y
          if (x > 0.5 && y < 0.5 || x < 0.5 && y > 0.5) opp[k]++
      }
      END {
          printf "\n%-28s %12s %12s\n", "", "palindromic", "other"
          printf "%-28s %12d %12d\n", "sites tested", n["pal"], n["non"]
          for (k in n) {
              num = sxy[k] - sx[k]*sy[k]/n[k]
              den = sqrt((sxx[k]-sx[k]*sx[k]/n[k]) * (syy[k]-sy[k]*sy[k]/n[k]))
              r[k] = (den > 0) ? num/den : 0
          }
          printf "%-28s %12.4f %12.4f\n", "AF correlation, MXB vs AMR", r["pal"], r["non"]
          printf "%-28s %12.4f %12.4f\n", "mean AF, MXB", sx["pal"]/n["pal"], sx["non"]/n["non"]
          printf "%-28s %12.4f %12.4f\n", "mean AF, other AMR", sy["pal"]/n["pal"], sy["non"]/n["non"]
          printf "%-28s %11.1f%% %11.1f%%\n", "on opposite sides of 0.5",
                 100*opp["pal"]/n["pal"], 100*opp["non"]/n["non"]
      }' | tee "${OUT_DIR}/palindromic_af_check.chr${CHR}.txt"

cat <<'NOTE'

Reading it: the two columns should look alike. A similar positive correlation
in both says the strand is handled consistently and palindromic sites carry
real signal -- which is the result that lets the methods keep them.

A NEGATIVE correlation in the palindromic column, with the "opposite sides"
row near 100%, would mean MXB's palindromic alleles are mirrored against the
other AMR genomes. That is the failure `flip-all` could hide, and it would
need fixing before any result that uses the panel.
NOTE
echo
echo "[af-check] wrote ${OUT_DIR}/palindromic_af_check.chr${CHR}.txt"
