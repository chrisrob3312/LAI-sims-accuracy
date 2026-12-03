#!/usr/bin/env bash
# ============================================================================
# simset-model-vcf.sh -- one simulated model on one chromosome, as a VCF that
# merges with the real test genomes: individuals named by sim_id in roster
# order, on the contig name the real genomes use.
#
#   scripts/simset-model-vcf.sh <simset_chr_dir> <model> <chr> <roster.tsv> <contig> <out.vcf.gz>
#
#   simset_chr_dir   6b's per-chromosome folder (06_benchmark_simset/chrN)
#   roster.tsv       results/benchmark_cohort_simset_individuals.tsv
#                    (columns sim_id and model, found by name)
#   contig           the real genomes' name for this chromosome ("chr1" in the
#                    panel); 6d and 6e read it from 6c's BCF
#
# Used by 6d (chip cells) and 6e (cohort kinship), which both need the same
# VCF. Written 30 Nov, when both turned out to depend on files 6b never wrote:
#
#  - a SHAPEIT .haps + .sample per model. 6b writes the simulated haplotypes
#    as <model>.<chr>.phgeno (one line per site, one character per
#    haplotype) and, for a batched model, a batch-layout NOTE under the .haps
#    name. 6d stopped on the note ("carries 0 individuals"); 6e skipped every
#    model without a .sample WITHOUT A WORD and would have measured kinship
#    on the real genomes alone. They are built here from the .phgeno and the
#    site columns of 6b's donor extraction (plink2 --export haps: chr id pos,
#    the allele coded 0, the allele coded 1 -- the same for every component:
#    plink2 codes ALT 0 / REF 1 whatever the subset, checked 30 Nov), kept
#    beside the simset (6a ships them), and the note moves to .batches.
#  - the contig. plink2 writes "1"; the panel, and so 6c's real genomes, say
#    "chr1". bcftools merge -0 of the two put every real genome at 0/0 on
#    every simulated site, and the sample-count check still passed.
# ============================================================================
set -euo pipefail

[[ $# -eq 6 ]] || { echo "usage: $0 <simset_chr_dir> <model> <chr> <roster.tsv> <contig> <out.vcf.gz>" >&2; exit 2; }
d="$1"; model="$2"; chr="$3"; roster="$4"; contig="$5"; out="$6"
prefix="${d}/${model}.${chr}"
phg="${prefix}.phgeno"

[[ -s "$phg" ]] || { echo "ERROR: no ${phg} -- 6b has not simulated ${model} on ${chr}" >&2; exit 1; }
[[ -s "$roster" ]] || { echo "ERROR: no roster ${roster}" >&2; exit 1; }

# the roster's individuals for this model, in roster order
c_id=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="sim_id"){print i; exit}}' "$roster")
c_mo=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="model"){print i; exit}}' "$roster")
[[ -n "$c_id" && -n "$c_mo" ]] || { echo "ERROR: ${roster} has no sim_id / model column" >&2; exit 1; }
work=$(mktemp -d "${TMPDIR:-/tmp}/simset_vcf.XXXXXX")
trap 'rm -rf "$work"' EXIT
awk -F'\t' -v i="$c_id" -v m="$c_mo" -v want="$model" 'NR>1 && $m==want {print $i}' "$roster" > "${work}/names"
n=$(wc -l < "${work}/names")
[[ "$n" -gt 0 ]] || { echo "ERROR: ${model} has no individuals in ${roster}" >&2; exit 1; }

width=$(head -1 "$phg" | tr -d '\n' | wc -c)
if [[ "$width" -ne $((2 * n)) ]]; then
    echo "ERROR: ${phg} holds ${width} haplotypes; the roster lists ${n} ${model} individuals ($((2 * n)))." >&2
    exit 4
fi
nsites=$(wc -l < "$phg")

# the site columns: any component's donor extraction in this folder
sites=""
for f in "${d}"/*_"${chr}".haps; do
    [[ -s "$f" ]] && { sites="$f"; break; }
done
[[ -n "$sites" ]] || { echo "ERROR: no donor extraction (*_${chr}.haps) in ${d} to take site columns from" >&2; exit 1; }
if [[ "$(wc -l < "$sites")" -ne "$nsites" ]]; then
    echo "ERROR: ${sites} has $(wc -l < "$sites") sites, ${phg} has ${nsites}." >&2
    exit 1
fi

# --- SHAPEIT .haps + .sample, unless already right ---------------------------
haps_ok () {
    [[ -s "${prefix}.haps" && -s "${prefix}.sample" ]] || return 1
    [[ "$(head -c 1 "${prefix}.haps")" != "#" ]] || return 1
    [[ "$(awk 'NR==1{print NF; exit}' "${prefix}.haps")" -eq $((5 + 2 * n)) ]] || return 1
    [[ "$(wc -l < "${prefix}.haps")" -eq "$nsites" ]] || return 1
    awk 'NR>2 {print $2}' "${prefix}.sample" | cmp -s - "${work}/names"
}
# TWO PROCESSES CAN BE HERE AT ONCE, so every temp name carries this one's pid.
#
# 6d and 6e are queued with the SAME dependency (afterok on 6b), so they start
# together: 6d's task for chromosome N and 6e, which walks every chromosome,
# both call this script for the same (chromosome, model) and both may decide
# the pair needs building. With the fixed names ".haps.tmp" and ".sample.tmp"
# they wrote one file between them and raced to rename it: measured with six
# concurrent processes, ONE succeeded and FIVE died on
#
#   mv: cannot stat 'p.haps.tmp': No such file or directory
#
# because the winner had already moved it away. Under this script's
# `set -euo pipefail` that aborts the caller -- a 6d chip-cell task, or the
# whole of 6e -- after it has done its work. The file's CONTENT was never at
# risk: every writer produces identical bytes, so this is lost tasks, not a
# corrupt cohort. Found 3 Dec, before 6d and 6e had ever run together.
#
# With a private temp per process all six succeed. mv within one directory is
# atomic, both contents are identical, and whichever lands second simply
# wins, so a reader always sees a whole file.
if ! haps_ok; then
    if [[ -s "${prefix}.haps" && "$(head -c 1 "${prefix}.haps")" == "#" ]]; then
        # The other process may be moving the same note aside; losing that
        # race is not an error, so do not let it stop this build.
        [[ -e "${prefix}.batches" ]] || mv "${prefix}.haps" "${prefix}.batches" 2>/dev/null || true
    fi
    _t="$$"
    paste -d' ' <(cut -d' ' -f1-5 "$sites") <(sed 's/./& /g; s/ $//' "$phg") > "${prefix}.haps.tmp.${_t}"
    { echo "ID_1 ID_2 missing"; echo "0 0 0"; awk '{print $1, $1, 0}' "${work}/names"; } > "${prefix}.sample.tmp.${_t}"
    mv -f "${prefix}.haps.tmp.${_t}" "${prefix}.haps"
    mv -f "${prefix}.sample.tmp.${_t}" "${prefix}.sample"
    haps_ok || { echo "ERROR: built ${prefix}.haps/.sample but they do not check out" >&2; exit 1; }
fi

# --- VCF on the real genomes' contig name ------------------------------------
oc="MT"; [[ "$contig" == chr* ]] && oc="chrM"
plink2 --haps "${prefix}.haps" --sample "${prefix}.sample" --output-chr "$oc" \
       --export vcf bgz id-paste=iid --out "${work}/raw" --silent
bcftools reheader -s "${work}/names" -o "$out" "${work}/raw.vcf.gz"
bcftools index -f -t "$out"
got_contig=$(bcftools index -s "$out" | awk 'NR==1{print $1}')
if [[ "$got_contig" != "$contig" ]]; then
    echo "ERROR: ${out} is on contig '${got_contig}', the real genomes on '${contig}'." >&2
    exit 1
fi
if ! bcftools query -l "$out" | cmp -s - "${work}/names"; then
    echo "ERROR: ${out} sample names are not ${model}'s sim_ids in roster order." >&2
    exit 1
fi
echo "[$(date +%T)] [${chr}] [${model}] ${n} individuals, ${nsites} sites -> $(basename "$out") (${contig})"
