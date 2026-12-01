#!/usr/bin/env bash
# ============================================================================
# chip-filter-haps.sh -- the simulated admixed haplotypes cut to the chip's
# sites, written so that a task running beside it never reads a half-written
# file.
#
#   scripts/chip-filter-haps.sh <in.haps> <chip_chrN.snps> <chr> <out.haps>
#
#   in.haps          2b's simulated cohort, SHAPEIT .haps (column 3 = position)
#   chip_chrN.snps   the chip's sites on this chromosome, one "chr:pos" a line
#   out.haps         the rows of in.haps whose position is on the chip
#
# Why (1 Dec 2026). The two RFMix chip arms (3b_chip_wgs / 3b_chip_homog) share
# one folder, and every task of a chromosome -- one per panel, in both arms --
# used the same <track>.<cohort>.chrN.chip_<chip>.haps. The first task to find
# it missing wrote it in place with awk; a task starting a moment later found
# it non-empty, used it while it was still being written, and stopped on the
# truncated last line (or, if it read up to a line boundary, would have run
# RFMix on part of the chip). 12 chip tasks of 30 Nov failed within 3 minutes.
#
# Now the file is written under a temporary name and renamed into place, which
# is atomic on one filesystem, and a marker <out.haps>.ok (input sizes and the
# two counts) is written after it. A file without its marker -- one written
# before this fix, possibly cut short -- or older than its inputs is rebuilt.
# Two tasks that both find it missing both build it and both rename; the
# content is the same, so the second rename changes nothing. No lock: the
# rename alone keeps readers from seeing a partial file.
# ============================================================================
set -euo pipefail
[[ $# -eq 4 ]] || { echo "usage: $0 <in.haps> <chip_chrN.snps> <chr> <out.haps>" >&2; exit 2; }
in="$1"; snps="$2"; chr="$3"; out="$4"
[[ -s "$in" ]]   || { echo "ERROR: missing $in" >&2; exit 1; }
[[ -s "$snps" ]] || { echo "ERROR: missing chip site list $snps" >&2; exit 1; }

ok="${out}.ok"
if [[ -s "$out" && -s "$ok" && ! "$in" -nt "$ok" && ! "$snps" -nt "$ok" ]]; then
    echo "[$(date +%T)] [chr${chr}] chip-filtered haps current: $(basename "$out") ($(cat "$ok"))"
    exit 0
fi

tmp="${out}.tmp.$$.$(hostname -s)"
trap 'rm -f "$tmp"' EXIT
echo "[$(date +%T)] [chr${chr}] filtering $(basename "$in") to $(basename "$snps")${out:+ -> $(basename "$out")}"
awk -v chr="$chr" 'NR == FNR { k[$0] = 1; next } (chr ":" $3) in k' "$snps" "$in" > "$tmp"
n_full=$(wc -l < "$in")
n_chip=$(wc -l < "$tmp")
if [[ "$n_chip" -lt 100 ]]; then
    echo "ERROR: only ${n_chip} chip sites survived the filter -- check the chromosome format in ${snps}" >&2
    exit 1
fi
nf_first=$(head -1 "$tmp" | awk '{print NF}')
nf_last=$(tail -1 "$tmp" | awk '{print NF}')
if [[ "$nf_first" -ne "$nf_last" ]]; then
    echo "ERROR: ${tmp}: first row ${nf_first} fields, last row ${nf_last}" >&2
    exit 1
fi
mv -f "$tmp" "$out"
echo "${n_full} sites in, ${n_chip} on the chip, ${nf_first} fields" > "${ok}.tmp.$$"
mv -f "${ok}.tmp.$$" "$ok"
echo "[$(date +%T)] [chr${chr}] admixed haps: ${n_full} sites -> ${n_chip} chip sites"
