#!/usr/bin/env bash
# ============================================================================
# 6e_cohort_kinship_clm.sh  --  genome-wide kinship over the COMBINED cohort
#
#SBATCH --job-name=6e_kinship
#SBATCH --partition=atkinson,mhgcp
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=logs/6e_kinship_%j.out
#SBATCH --error=logs/6e_kinship_%j.err
#SBATCH --exclude=mhgcp-t01,mhgcp-t02,mhgcp-t03,mhgcp-t04,mhgcp-t05,mhgcp-t06,mhgcp-t07,mhgcp-t08,mhgcp-t09,mhgcp-t10,mhgcp-t11,mhgcp-t12
#
# NOT AN ARRAY. Kinship is a genome-wide quantity: per-chromosome estimates
# cannot be averaged into one, and a per-chromosome run would under-call every
# relationship. One job over all 22.
#
# WHY THE COHORT NEEDS THIS AT ALL. ~500 real genomes is too few for a power
# calculation, so the simulated 2,160 are used for power and GWAS simulations
# too. But simulated individuals built from a shared donor pool are cryptic
# relatives by construction -- the thinnest donor pool is the binding case
# (SAS was, until it stopped being simulated on 18 Nov) -- so the roster count
# overstates the information in the
# cohort. cohort-power-summary.py turns this table into an effective sample
# size per group, which is the number a power calculation should use.
#
# This is a DIFFERENT run from 1e_king_dedup_clm.sh. That one de-duplicates
# PEOPLE in the reference panel before ADMIXTURE and drops only pairs above
# 0.354. This one measures relatedness across the finished cohort, simulated
# individuals included, and drops nothing: the relatedness is real, GENESIS
# models it with a GRM, and the point is to quantify what it costs rather than
# to remove anybody.
#
# It also catches a leak the other checks cannot: a REAL test genome related
# to a SIMULATED one means a donor, or a donor's close relative, is in the
# test set.
#
# Chip and build do not enter here. Kinship is a property of the PEOPLE, so
# it is computed once over the distinct individuals whatever design put them
# in which cells -- and under the default paired-builds design an individual
# appears in two cells, so filtering by cell would count some twice.
# ============================================================================
set -euo pipefail

REPO_DIR="${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"
PROJECT_ROOT="${PROJECT_ROOT:-/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank}"
REAL_DIR="${REAL_DIR:-${PROJECT_ROOT}/07_benchmark_real}"
SIMSET_DIR="${SIMSET_DIR:-${PROJECT_ROOT}/06_benchmark_simset}"
OUTDIR="${OUTDIR:-${PROJECT_ROOT}/09_cohort_kinship}"
BENCH_OUT="${BENCH_OUT:-${REPO_DIR}/results}"
SIM_MANIFEST="${SIM_MANIFEST:-${BENCH_OUT}/benchmark_cohort_simset_individuals.tsv}"
REAL_MANIFEST="${REAL_MANIFEST:-${BENCH_OUT}/benchmark_cohort_manifest.tsv}"
CONDA_ENV="${CONDA_ENV:-shapeit5}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"
MAF="${MAF:-0.05}"
PRUNE="${PRUNE:-200 50 0.2}"
# UNFILTERED by default. The contract's identity/king.kin0 is "the output of
# plink2 --make-king-table, unfiltered (no --king-table-filter)", and intake
# 7.identity needs the COMPLETE pair table over every donor, LAI reference and
# real test sample. A filtered table omits the pairs it was asked about, so the
# check cannot be run on it. Set KING_MIN to filter for a quick look only --
# never for the table that ships.
KING_MIN="${KING_MIN:-}"

if [[ -z "${CONDA_PREFIX:-}" || "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV" ]]; then
    # shellcheck disable=SC1091
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV"
fi
# The system anaconda's stdlib must not be loaded against this env's python.
# `module load anaconda3/2024.06` sets PYTHONHOME and PYTHONPATH at
# /share/apps/anaconda3/2024.06, and sbatch --export=ALL (the default) carries
# them into the job. The conda activate above then puts a DIFFERENT python3
# first on PATH, so it reads the system stdlib against its own C extensions
# and dies at `import re`:
#
#   AssertionError: SRE module mismatch
#
# which is what killed all nine 6b tasks of job 3801056 on 2 Dec, each at the
# first model it actually had to simulate -- that is where the first python3
# call lands, since finished models are skipped. 2b has unset these since
# July; these stages had not.
unset PYTHONHOME PYTHONPATH
for t in bcftools plink2; do
    command -v "$t" >/dev/null || { echo "ERROR: $t not on PATH in ${CONDA_ENV}" >&2; exit 127; }
done
[[ -s "$SIM_MANIFEST" ]] || { echo "ERROR: missing $SIM_MANIFEST (run the assembler)" >&2; exit 1; }

WORK="${OUTDIR}/.work"; rm -rf "$WORK"; mkdir -p "$WORK" "$OUTDIR"; cd "$WORK"

# --- per chromosome: real + every simulated model, merged ------------------
MERGED=()
# CHROMS narrows the run for a test (e.g. CHROMS=22); the default is all 22.
for c in ${CHROMS:-$(seq 1 22)}; do
    CHR="chr${c}"
    parts=()
    real="${REAL_DIR}/benchmark_real.${CHR}.bcf"
    # The real genomes' contig name ("chr1" in the panel); every simulated VCF
    # is written on it, or bcftools merge -0 puts the real genomes at 0/0 on
    # every simulated site (see scripts/simset-model-vcf.sh).
    contig="chr${c}"
    if [[ -s "$real" ]]; then
        contig=$(bcftools index -s "$real" | awk 'NR==1{print $1}')
        bcftools view -Oz -o "real.${CHR}.vcf.gz" "$real"
        bcftools index -f -t "real.${CHR}.vcf.gz"
        parts+=("real.${CHR}.vcf.gz")
    fi
    while read -r model; do
        [[ -n "$model" ]] || continue
        # Every model of the roster, or stop: until 30 Nov a model without a
        # .haps/.sample was skipped without a word -- and 6b never wrote them,
        # so kinship would have covered the real genomes alone.
        bash "${REPO_DIR}/scripts/simset-model-vcf.sh" "${SIMSET_DIR}/${CHR}" "$model" "$CHR" \
             "$SIM_MANIFEST" "$contig" "${model}.${CHR}.vcf.gz"
        parts+=("${model}.${CHR}.vcf.gz")
    done < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="model") m=i; next} {print $m}' "$SIM_MANIFEST" | sort -u)

    [[ ${#parts[@]} -gt 0 ]] || { echo "[$(date +%T)] ${CHR}: no inputs, skipping"; continue; }
    if [[ ${#parts[@]} -eq 1 ]]; then
        cp "${parts[0]}" "cohort.${CHR}.vcf.gz"
    else
        # -0: a site missing from one part is reference there, not missing.
        bcftools merge -0 --threads "$THREADS" -Oz -o "cohort.${CHR}.vcf.gz" "${parts[@]}"
    fi
    bcftools index -f -t "cohort.${CHR}.vcf.gz"
    MERGED+=("cohort.${CHR}.vcf.gz")
    echo "[$(date +%T)] ${CHR}: merged $(( ${#parts[@]} )) part(s)"
done

[[ ${#MERGED[@]} -gt 0 ]] || { echo "ERROR: nothing merged; run 6b and 6c first" >&2; exit 1; }

echo "[$(date +%T)] concatenating ${#MERGED[@]} chromosomes"
bcftools concat --threads "$THREADS" -Oz -o cohort.all.vcf.gz "${MERGED[@]}"
bcftools index -f -t cohort.all.vcf.gz

N_SAMP=$(bcftools query -l cohort.all.vcf.gz | wc -l)
N_EXP=$(( $(awk 'NR>1' "$SIM_MANIFEST" | wc -l) \
          + $( [[ -s "$REAL_MANIFEST" ]] && awk 'NR>1' "$REAL_MANIFEST" | wc -l || echo 0 ) ))
echo "[$(date +%T)] cohort: ${N_SAMP} samples (rosters list ${N_EXP})"

# --- LD-prune, then KING --------------------------------------------------
# Kinship on LD-correlated markers is inflated; pruning is not optional.
echo "[$(date +%T)] MAF >= ${MAF}, LD prune ${PRUNE}"
plink2 --vcf cohort.all.vcf.gz --maf "$MAF" --snps-only --max-alleles 2 \
       --indep-pairwise $PRUNE --out prune --threads "$THREADS" --silent
echo "[$(date +%T)] $(wc -l < prune.prune.in) markers kept"

# ${a[@]+"${a[@]}"} below: the cluster's bash 4.2 calls an EMPTY array
# unbound under set -u, and KFILT is empty by default (unfiltered table).
KFILT=(); [[ -n "$KING_MIN" ]] && KFILT=(--king-table-filter "$KING_MIN")
if [[ -z "$KING_MIN" ]]; then
    echo "[$(date +%T)] king table UNFILTERED (contract: identity/king.kin0)"
else
    echo "[$(date +%T)] king table filtered at ${KING_MIN} -- NOT contract-conformant"
fi
plink2 --vcf cohort.all.vcf.gz --extract prune.prune.in \
       --make-king-table ${KFILT[@]+"${KFILT[@]}"} \
       --out "${OUTDIR}/cohort_king" --threads "$THREADS" --silent

KT="${OUTDIR}/cohort_king.kin0"
[[ -s "$KT" ]] || { echo "ERROR: plink2 wrote no king table at ${KT}" >&2; exit 5; }
echo "[$(date +%T)] $(( $(wc -l < "$KT") - 1 )) pair(s) in the king table"

SUM="${REPO_DIR}/scripts/cohort-power-summary.py"
if [[ -s "$SUM" ]]; then
    python3 -I "$SUM" --kinship "$KT" \
        --manifest "$REAL_MANIFEST" --individuals "$SIM_MANIFEST" \
        --out "${BENCH_OUT}/cohort_power_summary.txt" || rc=$?
    # exit 2 from the summary means a real-simulated leak, which is a finding
    # to surface loudly, not a reason to lose the kinship table we just spent
    # hours computing.
    if [[ "${rc:-0}" -eq 2 ]]; then
        echo "[$(date +%T)] *** real-simulated relatedness detected -- see"
        echo "[$(date +%T)] *** ${BENCH_OUT}/cohort_power_summary.txt"
    fi
fi

rm -rf "$WORK"
echo "[$(date +%T)] DONE -> ${KT}"
echo "[$(date +%T)]         ${BENCH_OUT}/cohort_power_summary.txt"
