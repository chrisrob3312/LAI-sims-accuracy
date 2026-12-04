#!/usr/bin/env bash
# ============================================================================
# 6b_simulate_benchmark_cohort_clm.sh  --  build step 6: simulate the 2,160
#
#SBATCH --job-name=6b_simset
#SBATCH --partition=atkinson,mhgcp
#SBATCH --array=1-22
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --output=logs/6b_simset_%a_%j.out
#SBATCH --error=logs/6b_simset_%a_%j.err
# The t-nodes cannot execute these binaries: a prior array put 270/270 tasks
# on mhgcp-t01..t12 and every one died with SIGILL (exit 132) before writing
# a log. c02 is NOT excluded -- nothing ties it to that failure, and it has
# since run chunked phasing cleanly.
#SBATCH --exclude=mhgcp-t01,mhgcp-t02,mhgcp-t03,mhgcp-t04,mhgcp-t05,mhgcp-t06,mhgcp-t07,mhgcp-t08,mhgcp-t09,mhgcp-t10,mhgcp-t11,mhgcp-t12
#
# ONE TASK PER CHROMOSOME, EVERY MODEL INSIDE (11 since SAS was dropped
# on 18 Nov; the roster is results/benchmark_cohort_simset_individuals.tsv).
# 2b extracted donor
# haplotypes once per simulated track, which meant re-running
# `plink2 --export haps` over a ~3,900-sample BCF for every model. The
# extraction dominates the runtime and the models share their component
# pools, so this extracts each component ONCE per chromosome and then loops
# the models. 22 tasks rather than 286, and the expensive step runs 6 times
# per chromosome instead of 30.
#
# WHAT IT READS
#   results/benchmark_cohort_simset_individuals.tsv   from
#       scripts/assemble-benchmark-cohort.py -- one row per simulated
#       individual, carrying its model and its chip x build cell. Step 10
#       masks against the SAME file, which is why the cell assignment lives
#       there and is not re-dealt here.
#   reference_ids/<pool>_simulation_<suffix>.txt      the benchmark donor half
#   01_merged_phased_panel/merged_chr<N>...bcf        the phased panel
#
# PATHS ARE ALL OVERRIDABLE. Nothing below assumes this repository's location,
# so the script runs unchanged from another working tree or cluster: set
# PROJECT_ROOT, PANEL_DIR, OUTDIR, REFS and ADMIXSIMU_DIR.
#
# REPRODUCIBILITY, and why it is preservation rather than seeding.
# admix-simu splits its randomness across two programs. The compiled `mixer`
# binary draws the recombination breakpoints into <prefix>.bp; it takes no
# seed and ships without source, so its RNG cannot be controlled. simu-mix.pl
# then draws which donor haplotype to copy, and scripts/simu-mix-seeded.pl
# makes that half seedable via SIMU_SEED. So every unit archives its .bp --
# the .bp file IS the recombination realisation, and simu-mix.pl's -bp mode
# replays from it exactly. Archiving .bp + SIMU_SEED makes a unit regenerable
# even though half its RNG is out of reach, which is stronger than seeding.
# ============================================================================
set -euo pipefail

# --dat-only inspects the roster and touches no chromosome, so it must not
# require a Slurm array context.
if [[ "${DAT_ONLY:-}" == "1" || "${1:-}" == "--dat-only" ]]; then
    CHR_N="${SLURM_ARRAY_TASK_ID:-1}"
else
    CHR_N="${SLURM_ARRAY_TASK_ID:?must run as a SLURM array job (1-22), or pass --dat-only}"
fi
CHR="chr${CHR_N}"

REPO_DIR="${REPO_DIR:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"
PROJECT_ROOT="${PROJECT_ROOT:-/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank}"
PANEL_DIR="${PANEL_DIR:-${PROJECT_ROOT}/01_merged_phased_panel}"
PANEL_TPL="${PANEL_TPL:-${PANEL_DIR}/merged_%s.shapeit5_phased.softunion_maf005.bcf}"
OUTDIR="${OUTDIR:-${PROJECT_ROOT}/06_benchmark_simset}"
REFS="${REFS:-${REPO_DIR}/reference_ids}"
BENCH_SUFFIX="${BENCH_SUFFIX:-bench}"
INDIV_TSV="${INDIV_TSV:-${REPO_DIR}/results/benchmark_cohort_simset_individuals.tsv}"
ADMIXSIMU_DIR="${ADMIXSIMU_DIR:-/storage/atkinson/shared_resources/past_members/jessica_mauer/lai/simu-jointcall/admix-simu-master}"
SIMU_MIX="${SIMU_MIX:-${REPO_DIR}/scripts/simu-mix-seeded.pl}"
GMAP_DIR="${GMAP_DIR:-${REPO_DIR}/resources/gmap_hg38}"
CONDA_ENV="${CONDA_ENV:-shapeit5}"
FROM_BP="${FROM_BP:-}"
SEED_BASE="${SEED_BASE:-20261108}"

# NAT is simulated from the AMR donor pool; every other component's name is
# its own pool.
declare -A COMPONENT_POOL=(
  [NAT]=AMR [EUR]=EUR [AFR]=AFR [MEN]=MEN [EAS]=EAS [SAS]=SAS [OCE]=OCE
)

# --- the .dat file per model ----------------------------------------------
# admix-simu .dat format. Line 1 is the header that simu-mix.pl validates:
#
#     <n_samples> <ADMIXED_LABEL> <POP1> <POP2> ... <POPn>
#
# and each later line is a generation followed by the migrant fraction
# contributed by each population at that generation, in the header's order.
# A single founding pulse at generation 1 followed by G generations of drift
# is written as the pulse line plus a terminal all-zero line at G:
#
#     600 LAT3 NAT EUR AFR
#     1 0.5 0.45 0.05
#     16 0 0 0
#
# VERIFY THIS AGAINST YOUR EXISTING Brasa.dat BEFORE THE FULL RUN. The header
# is checked by simu-mix.pl itself (check_pops_match_dat), so a wrong pop list
# fails loudly; the generation lines are consumed by the `mixer` binary, which
# will accept a differently-shaped history WITHOUT complaining and silently
# simulate the wrong demography. That is the one assumption in this script
# that cannot fail loudly, so `--dat-only` prints the generated .dat for every
# model and exits -- runnable anywhere, needing no panel, no conda env and no
# cluster, so the two can be diffed before 2,160 genomes are built on it.
write_dat () {
    local model="$1" comps="$2" props="$3" gen="$4" n="$5" out="$6"
    local -a c p z
    IFS=',' read -r -a c <<< "$comps"
    IFS=',' read -r -a p <<< "$props"
    if [[ ${#c[@]} -ne ${#p[@]} ]]; then
        echo "ERROR: ${model} has ${#c[@]} components but ${#p[@]} proportions" >&2
        return 1
    fi
    # THE FIRST NUMBER COUNTS HAPLOTYPES, NOT PEOPLE (admix-simu README;
    # main.cc:459). Writing n gives half the cohort.
    #
    # AND EVERY PROPORTION LINE INCLUDES THE ADMIXED POPULATION ITSELF, as its
    # first column. At generation 1 none of the population comes from the
    # admixed pop (it does not exist yet) and p_i from each source; at the
    # terminal generation all of it comes from the admixed pop and none from
    # the sources -- random mating within, no new migration. The earlier
    # version omitted that column, so the terminal line read "G 0 0 0", summed
    # to zero, and the stock mixer refuses the file outright:
    #   "Error on line 2: population proportions do not sum to 1.0"
    # which is why the batching had never actually run against the real tool.
    printf '%s %s %s\n' "$(( 2 * n ))" "$model" "${c[*]}" > "$out"
    printf '1 0 %s\n' "${p[*]}" >> "$out"
    if [[ "$gen" -gt 1 ]]; then
        z=(); for _ in "${c[@]}"; do z+=("0"); done
        printf '%s 1 %s\n' "$gen" "${z[*]}" >> "$out"
    fi
}

if [[ "${DAT_ONLY:-}" == "1" || "${1:-}" == "--dat-only" ]]; then
    [[ -s "$INDIV_TSV" ]] || { echo "ERROR: missing ${INDIV_TSV}" >&2; exit 1; }
    # write_dat truncates its output file, so it must not be handed
    # /dev/stdout here: inside a pipeline each call would rewind to offset 0
    # and overwrite the previous model, leaving only the last one. A real temp
    # file, then cat.
    _t=$(mktemp); trap 'rm -f "$_t"' EXIT
    awk -F'\t' 'NR>1{print $2"\t"$3"\t"$4"\t"$5}' "$INDIV_TSV" | sort -u |
    while IFS=$'\t' read -r model comps props gen; do
        n=$(awk -F'\t' -v m="$model" 'NR>1 && $2==m' "$INDIV_TSV" | wc -l)
        if [[ "$gen" -eq 0 ]]; then
            echo "--- ${model} (n=${n}, gen=0 CONTROL -- no .dat used) ---"
            echo "    single component ${comps}, ancestry constant; simulated by"
            echo "    sampling donor haplotype pairs, not by admix-simu."
            echo
            continue
        fi
        echo "--- ${model}.dat (n=${n}, gen=${gen}) ---"
        write_dat "$model" "$comps" "$props" "$gen" "$n" "$_t"
        cat "$_t"
        echo
    done
    exit 0
fi

# --- conda first, before any tool call -------------------------------------
# A staleness check that ran before `conda activate` once made 2 of 594 chunk
# tasks exit 127 on `bcftools: command not found`. Activation goes at the top,
# ahead of every tool invocation, not next to the first one that looks like it
# needs it.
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
for t in bcftools plink2 perl; do
    command -v "$t" >/dev/null || { echo "ERROR: $t not on PATH in env ${CONDA_ENV}" >&2; exit 127; }
done

PANEL=$(printf "$PANEL_TPL" "$CHR")
[[ -s "$PANEL" ]] || { echo "ERROR: missing panel $PANEL" >&2; exit 1; }
[[ -s "$INDIV_TSV" ]] || { echo "ERROR: missing ${INDIV_TSV}
       Run scripts/assemble-benchmark-cohort.py first -- without it there is
       no roster, so there is nothing to simulate and no cell assignment." >&2; exit 1; }
[[ -s "$SIMU_MIX" ]] || SIMU_MIX="${ADMIXSIMU_DIR}/simu-mix.pl"
[[ -s "$SIMU_MIX" ]] || { echo "ERROR: no simu-mix.pl at ${SIMU_MIX}" >&2; exit 1; }
INSERT_MAP="${ADMIXSIMU_DIR}/insert-map.pl"
BP2ANC="${ADMIXSIMU_DIR}/bp2anc.pl"
for p in "$INSERT_MAP" "$BP2ANC"; do
    [[ -s "$p" ]] || { echo "ERROR: missing ${p} (set ADMIXSIMU_DIR)" >&2; exit 1; }
done
# simu-mix-seeded.pl lives in the repo's scripts/, away from the compiled
# mixer it calls; this tells it where the mixer is (see the script).
export ADMIX_MIXER="${ADMIX_MIXER:-${ADMIXSIMU_DIR}/mixer}"
[[ -x "$ADMIX_MIXER" ]] || { echo "ERROR: no executable mixer at ${ADMIX_MIXER} (set ADMIXSIMU_DIR or ADMIX_MIXER)" >&2; exit 1; }

# The panel must be the 3,921-sample build, not the 3,448-sample July one.
# Simulating from the old panel would silently drop SGDP, Almarri and the 60
# restored samples from every donor pool.
N_PANEL=$(bcftools query -l "$PANEL" | wc -l)
echo "[$(date +%T)] [${CHR}] panel ${PANEL} -- ${N_PANEL} samples"
MIN_PANEL="${MIN_PANEL:-3900}"
if [[ "$N_PANEL" -lt "$MIN_PANEL" ]]; then
    echo "ERROR: panel has ${N_PANEL} samples, expected >= ${MIN_PANEL}.
       This looks like the pre-rerun panel. Refusing to simulate from it:
       the donor pools would be missing SGDP, Almarri and the restored
       samples, and nothing downstream would say so." >&2
    exit 3
fi

WORKDIR="${OUTDIR}/${CHR}"
PROV_DIR="${OUTDIR}/provenance/${CHR}"
mkdir -p "$WORKDIR" "$PROV_DIR"
cd "$WORKDIR"
# .done is written last, so the driver can tell a finished chromosome from
# a directory a failed task left behind; a re-run clears it first.
rm -f "${WORKDIR}/.done"

# --- which components any model needs --------------------------------------
mapfile -t COMPONENTS < <(awk -F'\t' 'NR>1{n=split($3, a, ","); for(i=1;i<=n;i++) print a[i]}' \
                          "$INDIV_TSV" | sort -u)
[[ ${#COMPONENTS[@]} -gt 0 ]] || { echo "ERROR: no components in $INDIV_TSV" >&2; exit 1; }
echo "[$(date +%T)] [${CHR}] components needed: ${COMPONENTS[*]}"

# The split writes LOWER-case names (afr_simulation_bench.txt); upper-case is
# accepted too, as the assembler and check-simset-contract.py do. Until 30 Nov
# only the upper-case name was tried, and all 22 tasks of job 3790302 stopped
# here. The batch sizing below used the same wrong name with its error hidden,
# and would have read 0 donors.
donor_list () {   # <pool> -> its donor list (the lower-case name if neither exists)
    local lc p
    lc="${REFS}/$(tr 'A-Z' 'a-z' <<< "$1")_simulation_${BENCH_SUFFIX}.txt"
    for p in "$lc" "${REFS}/${1}_simulation_${BENCH_SUFFIX}.txt"; do
        [[ -s "$p" ]] && { echo "$p"; return 0; }
    done
    echo "$lc"
}

# --- extract each component's donor haplotypes ONCE ------------------------
for comp in "${COMPONENTS[@]}"; do
    pool="${COMPONENT_POOL[$comp]:-$comp}"
    keep=$(donor_list "$pool")
    if [[ ! -s "$keep" ]]; then
        echo "ERROR: no donor list ${keep} for component ${comp}.
       Run split-homog-donors-reference.py --mode benchmark --suffix ${BENCH_SUFFIX}" >&2
        exit 1
    fi
    n_don=$(awk 'NF && $1 !~ /^#/' "$keep" | wc -l)
    # A component with too few donors makes its simulated individuals cryptic
    # relatives of one another. That is a real finding to report, not a reason
    # to stop (SAS, the case this was written for, is no longer simulated:
    # 18 Nov, read from real genomes instead) -- so warn loudly and continue.
    if [[ "$n_don" -lt 25 ]]; then
        echo "[$(date +%T)] [${CHR}] WARNING: component ${comp} (pool ${pool}) has only ${n_don} donors -> $((2*n_don)) haplotypes. Heavy reuse; check the kinship distribution."
    fi
    if [[ -s "${comp}.phgeno" ]]; then
        echo "[$(date +%T)] [${CHR}] ${comp}.phgeno present, reusing"
    else
        echo "[$(date +%T)] [${CHR}] extracting ${comp} haps (${n_don} donors from ${pool})"
        # "0 IID": a --bcf import names samples by IID with no FID, which
        # plink2 matches as FID 0 (4a and 2b write their keep files the same
        # way). "IID IID", as here until 30 Nov, matches nobody: "No samples
        # remaining after main filters", exit 13 (plink2 v2.00a6).
        plink2 --bcf "$PANEL" --keep <(awk 'NF && $1 !~ /^#/ {print 0, $1}' "$keep") \
               --export haps --out "${comp}_${CHR}" --silent
        # .phgeno = one line per site, concatenated 0/1 with no separators.
        cut -d' ' -f 6- "${comp}_${CHR}.haps" | tr -d ' \t' > "${comp}.phgeno"
        [[ -s "${comp}.phgeno" ]] || { echo "ERROR: ${comp}.phgeno is empty" >&2; exit 1; }
    fi
    # plink2 --keep skips a listed ID it cannot find WITHOUT an error, and the
    # batch sizing below counts the haplotypes actually extracted -- so a short
    # pool is a stop, not a smaller simulation nobody noticed.
    got=$(head -1 "${comp}.phgeno" | tr -d '\n' | wc -c)
    if [[ "$got" -ne $((2 * n_don)) ]]; then
        echo "ERROR: ${comp}.phgeno holds ${got} haplotypes; ${keep} lists ${n_don} donors ($((2 * n_don)) haplotypes).
       Some listed donors are not in ${PANEL} under that name." >&2
        exit 1
    fi
done

# --- the .snp file with cM positions, built once ---------------------------
SNP="${CHR}.snp"
if [[ ! -s "$SNP" ]]; then
    first="${COMPONENTS[0]}"
    echo "[$(date +%T)] [${CHR}] building ${SNP}"
    plink2 --haps "${first}_${CHR}.haps" --sample "${first}_${CHR}.sample" \
           --make-just-bim --out "${CHR}_sites" --silent
    # The map by its exact name, as 2b does. `ls *chr1*` also matched
    # chr10-chr19 and depended on sort order to pick the right one.
    GMAP="${GMAP_DIR}/${CHR}.hg38.gmap.txt"
    [[ -s "$GMAP" ]] || { echo "ERROR: no genetic map ${GMAP}" >&2; exit 1; }
    # insert-map.pl SKIPS the map's first line as a header and gives any SNP
    # outside the map physical position 0 AND map position 0. Our maps have no
    # header (line 1 is "1 0 0"), so the map effectively started at line 2
    # (chr1 55,550; chr21 5,123,929; chr22 15,287,922), and SNPs past the last
    # line (chr1 248,924,793) were zeroed too. The mixer asserts strictly
    # increasing positions, so two such SNPs abort it -- reproduced 30 Nov with
    # the cluster's insert-map.pl and a mixer built from admix-simu's source.
    # A header line restores line 1, and a flat point after the last line
    # keeps the chromosome's tail inside the map (no recombination past it).
    GMAP_X="${CHR}.gmap.for_insert_map.txt"
    { echo "position rate cM"; cat "$GMAP"; awk 'END {print 999999999, 0, $3}' "$GMAP"; } > "$GMAP_X"
    perl "$INSERT_MAP" "${CHR}_sites.bim" "$GMAP_X" > "${CHR}.pos"
    # insert-map.pl writes the .bim layout (chr id map pos a1 a2) with the map
    # position filled in; the mixer reads "%s %d %lf %d %c %c" -- name, INTEGER
    # chromosome, Morgans, position, two single-letter alleles (main.cc
    # Marker::readMarkerFile). 2b reshapes it with this awk; 6b used the .bim
    # layout as-is until 30 Nov, so the mixer read "1" as a marker name and
    # stopped parsing at the id column: no markers at all.
    awk '{ print $1":"$4"_"$5"_"$6, $1, $3, $4, $5, $6 }' "${CHR}.pos" > "$SNP"
    [[ -s "$SNP" ]] || { echo "ERROR: ${SNP} is empty" >&2; exit 1; }
fi
# The mixer parses until the first line that does not fit, silently, and
# aborts on a position that does not increase; check the layout, the mixer's
# own ordering rule (positions strictly increasing and > 0, map positions not
# decreasing), and that it covers every site the donor haplotypes carry.
BAD_SNP=$(awk 'NF != 6 || $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9.eE+-]+$/ || $4 !~ /^[0-9]+$/ \
               || length($5) != 1 || length($6) != 1 || $4 + 0 <= 0 \
               || (NR > 1 && ($4 + 0 <= p4 || $3 + 0 < p3)) {n++}
               {p3 = $3 + 0; p4 = $4 + 0} END {print n + 0}' "$SNP")
N_PHG=$(wc -l < "${COMPONENTS[0]}.phgeno")
if [[ "$BAD_SNP" -gt 0 || "$(wc -l < "$SNP")" -ne "$N_PHG" ]]; then
    echo "ERROR: ${SNP}: ${BAD_SNP} line(s) not 'name chr(int) morgans pos a1 a2' with positions increasing, or $(wc -l < "$SNP") lines for ${N_PHG} sites." >&2
    head -3 "$SNP" >&2
    exit 1
fi
N_SITES=$(wc -l < "$SNP")
echo "[$(date +%T)] [${CHR}] ${N_SITES} sites"

# ---------------------------------------------------------------------------
# DONOR-CONCURRENCY FEASIBILITY. The hard limit nobody documents.
#
# simu-mix.pl draws a donor haplotype uniformly at random but REJECTS any that
# is already being copied from by another simulated haplotype at that marker
# (scripts/simu-mix-seeded.pl ~line 310: the do/while skips
# $copying_sample[$pop][$id] when set). Every simulated haplotype holds its
# donor until its next breakpoint, so the draws are WITHOUT REPLACEMENT across
# the whole simulated set. When a population runs out it does not degrade --
# it dies:
#
#   die "Error: used all $num_haplotypes haplotypes in pop $pop_name ..."
#
# So a model needs, at every marker, at least as many donor haplotypes in
# component P as it has simulated haplotypes currently drawing from P --
# roughly 2 * n * proportion(P), and that is a random quantity, so headroom is
# needed, not equality.
#
# This is why 2b has never hit it and 6b would: 2b's model is small against
# its ~30-donor pools, while Table 1's sizes (LAT3 600, the rest 200) were set
# from the experimental design without reference to donor-pool size.
#
# HOW MUCH HEADROOM (20 Nov). Until then a batch filled 80% of the pool ON
# AVERAGE (FEAS_MARGIN=0.80). The count at a marker is binomial -- `mixer`
# samples the output haplotypes from a population of max(10000, 20N), so
# they are independent -- and along a chromosome it takes many independent
# values, so an average at 80% crosses 100% somewhere on most chromosomes. A
# Monte Carlo of the two programs' code (mixer's pulse + random mating;
# simu-mix's draw without reuse within a run) at the 18 Nov donor counts had
# a chromosome task DIE on ~90% of chromosomes for LAT3, ~78% CAR3, ~67%
# MENA3 and ~15% MENEUR/EASEUR. Now the mean sits FEAS_Z standard deviations
# below the pool, minus the one haplotype a same-pop breakpoint may not
# re-take:  2np + z*sqrt(2np(1-p)) <= 2*donors - 1  for every component.
# At z=5: 0 deaths in 4,400 chromosome runs per model, for one or two more
# batches per model. More batches cost no extra relatedness per pair:
# two individuals in different batches share donor segments at the same
# rate however many batches there are.
#
# Checked HERE, before any extraction, because the alternative is discovering
# it hours in, on the primary model, after the haplotypes are built.
FEAS_Z="${FEAS_Z:-5}"
feasible_batch () {   # <components csv> <proportions csv> -> max n per batch
    local comps="$1" props="$2" c p i=0 best=0 n_hap
    local -a ca pa
    IFS=',' read -r -a ca <<< "$comps"
    IFS=',' read -r -a pa <<< "$props"
    for i in "${!ca[@]}"; do
        c="${ca[$i]}"; p="${pa[$i]}"
        [[ "$(awk -v x="$p" 'BEGIN{print (x>0)?1:0}')" == "1" ]] || continue
        # The haplotypes actually extracted for this component (the width of
        # its .phgeno, checked against the donor list above), not a list
        # count: the list used to be looked up under the wrong name here, with
        # its error sent to /dev/null, so it would have read 0 donors.
        n_hap=$(head -1 "${c}.phgeno" | tr -d '\n' | wc -c)
        if [[ "$n_hap" -lt 2 ]]; then
            echo "ERROR: no haplotypes in ${c}.phgeno -- cannot size a batch for ${c}" >&2
            return 1
        fi
        # largest n with 2np + z*sqrt(2np(1-p)) <= n_hap - 1, solved for
        # x = sqrt(n):  2p x^2 + z*sqrt(2p(1-p)) x - (n_hap - 1) <= 0
        local cap; cap=$(awk -v h="$n_hap" -v p="$p" -v z="$FEAS_Z" 'BEGIN{
            if (p >= 1) { v = int((h - 1) / 2) }
            else { b = z * sqrt(2 * p * (1 - p))
                   x = (-b + sqrt(b * b + 8 * p * (h - 1))) / (4 * p)
                   v = int(x * x) }
            print (v < 1) ? 1 : v }')
        if [[ "$best" -eq 0 || "$cap" -lt "$best" ]]; then best="$cap"; fi
    done
    echo "$best"
}

# --- simulate each model ---------------------------------------------------
# One pass over the distinct models in the roster. Generations and proportions
# come from the roster, not from this script, so Table 1 lives in exactly one
# place and a change there does not need a change here.
awk -F'\t' 'NR>1{print $2"\t"$3"\t"$4"\t"$5}' "$INDIV_TSV" | sort -u > .models.tsv
N_MODELS=$(wc -l < .models.tsv)
echo "[$(date +%T)] [${CHR}] ${N_MODELS} models to simulate"

while IFS=$'\t' read -r model comps props gen; do
    n=$(awk -F'\t' -v m="$model" 'NR>1 && $2==m' "$INDIV_TSV" | wc -l)
    prefix="${model}.${CHR}"

    # Done = the three files every model writes. It tested .haps, which a
    # single-batch model never wrote (so it re-simulated on every re-run and
    # overwrote its archived .bp) and which a batched model filled with a
    # layout note (now .batches; the real SHAPEIT .haps/.sample are built
    # from the .phgeno by scripts/simset-model-vcf.sh, for 6d and 6e).
    if [[ -s "${prefix}.hanc" && -s "${prefix}.hanc2" && -s "${prefix}.phgeno" ]]; then
        echo "[$(date +%T)] [${CHR}] [${model}] already done (n=${n}), skipping"
        continue
    fi

    # Controls have gen 0 and a single component at proportion 1.0: there is
    # no admixture to simulate, so admix-simu is not the right tool. Sample
    # donor haplotype PAIRS directly instead; the ancestry is constant, which
    # is exactly what makes a control's error pure method error.
    if [[ "$gen" -eq 0 ]]; then
        echo "[$(date +%T)] [${CHR}] [${model}] gen 0 control (n=${n}) -- sampling donor haplotype pairs"
        comp="${comps%%,*}"
        SIMU_SEED="${SEED_BASE}${CHR_N}" \
        awk -v n="$n" -v seed="${SEED_BASE}${CHR_N}" -v model="$model" '
            BEGIN { srand(seed) }
            { nh = length($0); for (i = 1; i <= nh; i++) h[NR,i] = substr($0,i,1); ns = NR }
            END {
              for (j = 1; j <= n; j++) {
                a = int(rand()*nh)+1; b = int(rand()*nh)+1
                while (b == a && nh > 1) b = int(rand()*nh)+1
                pa[j] = a; pb[j] = b
              }
              for (s = 1; s <= ns; s++) {
                line = ""
                for (j = 1; j <= n; j++) line = line h[s,pa[j]] h[s,pb[j]]
                print line
              }
            }' "${comp}.phgeno" > "${prefix}.phgeno"
        # Constant ancestry: every site of every haplotype is this component.
        # The SAME two layouts as every admixed model: .hanc one line per
        # haplotype (as bp2anc.pl writes it), .hanc2 one line per site. Until
        # 30 Nov the site-per-line one was written under the .hanc name and
        # there was no .hanc2, so a control's .hanc meant something different
        # from every other model's.
        # (the N_SITES-long line stays in a bash builtin: as an awk -v argument
        # it would pass Linux's 128 KB per-argument limit on a long chromosome)
        _z=$(head -c "$N_SITES" /dev/zero | tr '\0' '0')
        for ((_j = 0; _j < 2 * n; _j++)); do printf '%s\n' "$_z"; done > "${prefix}.hanc"
        unset _z
        awk -v ns="$N_SITES" -v k=$((2 * n)) 'BEGIN{
            line=""; for(j=1;j<=k;j++) line=line "0"
            for(s=1;s<=ns;s++) print line }' > "${prefix}.hanc2"
        # A NON-empty marker: the already-done check above tests -s, so an
        # empty one re-simulated every control on every re-run.
        echo "# ${model} ${CHR}: gen-0 control, n=${n}, donor haplotype pairs sampled (seed ${SEED_BASE}${CHR_N}), no admix-simu run" > "${prefix}.batches"
        echo "${model} gen0 control component=${comp} n=${n}" > "${prefix}.provenance"
        continue
    fi

    DAT="${prefix}.dat"          # set BEFORE the batch loop: the stitch step
                                 # below referenced it while it was still unset,
                                 # which aborts under `set -u` and, worse,
                                 # overwrites the PREVIOUS model's .dat when a
                                 # stale value is left over.
    # -POP args in the .dat header's order.
    popargs=()
    IFS=',' read -r -a carr <<< "$comps"
    for comp in "${carr[@]}"; do
        [[ -s "${comp}.phgeno" ]] || { echo "ERROR: missing ${comp}.phgeno for ${model}" >&2; exit 1; }
        popargs+=("-${comp}" "${comp}.phgeno")
    done

    # --- BATCH SIZE, from the donor-concurrency limit --------------------
    CAP=$(feasible_batch "$comps" "$props")
    if [[ "$CAP" -ge "$n" ]]; then
        NBATCH=1; BSIZE="$n"
    else
        NBATCH=$(( (n + CAP - 1) / CAP )); BSIZE="$CAP"
        echo "[$(date +%T)] [${CHR}] [${model}] n=${n} exceeds the donor-concurrency"
        echo "            cap of ${CAP}; simulating in ${NBATCH} batches of <= ${BSIZE}."
        echo "            simu-mix holds one donor haplotype per simulated"
        echo "            haplotype and dies when a component runs out, so this"
        echo "            is a hard limit, not a quality knob. Individuals in"
        echo "            DIFFERENT batches may share donors -- that relatedness"
        echo "            is real and is what 6e measures."
    fi

    SEED_M="${SEED_BASE}$(printf '%02d%02d' "$CHR_N" "$(cksum <<< "$model" | cut -c1-2)")"
    rm -f "${prefix}.batchlist"
    left="$n"; b=0
    while [[ "$left" -gt 0 ]]; do
        b=$(( b + 1 ))
        take=$(( left < BSIZE ? left : BSIZE ))
        bp_prefix="${prefix}.b${b}"
        BDAT="${bp_prefix}.dat"
        write_dat "$model" "$comps" "$props" "$gen" "$take" "$BDAT"
        # A distinct seed per (model, chr, batch): independent realisations,
        # each individually regenerable.
        SEED="${SEED_M}${b}"
        archived="${FROM_BP}/${bp_prefix}.bp"
        if [[ -n "$FROM_BP" ]]; then
            if [[ ! -s "$archived" ]]; then
                echo "ERROR: FROM_BP set but ${archived} is missing. Refusing to draw
       fresh breakpoints under a name that implies replay -- that would be a
       different realisation presented as the same one." >&2
                exit 4
            fi
            echo "[$(date +%T)] [${CHR}] [${model}] batch ${b}/${NBATCH} REPLAY from ${archived}"
            cp "$archived" "${bp_prefix}.bp"
            SIMU_SEED="$SEED" perl "$SIMU_MIX" -bp "${bp_prefix}.bp" "$bp_prefix" "${popargs[@]}"
        else
            echo "[$(date +%T)] [${CHR}] [${model}] batch ${b}/${NBATCH} n=${take} gen=${gen} seed=${SEED}"
            SIMU_SEED="$SEED" perl "$SIMU_MIX" "$BDAT" "$SNP" "$bp_prefix" "${popargs[@]}"
        fi
        [[ -s "${bp_prefix}.bp" ]] || { echo "ERROR: ${bp_prefix}.bp was not written" >&2; exit 1; }
        perl "$BP2ANC" "${bp_prefix}.bp" > "${bp_prefix}.hanc"
        [[ -s "${bp_prefix}.hanc" ]] || { echo "ERROR: ${bp_prefix}.hanc is empty" >&2; exit 1; }
        cp "${bp_prefix}.bp"  "${PROV_DIR}/${bp_prefix}.bp"
        cp "$BDAT"            "${PROV_DIR}/${bp_prefix}.dat"
        echo "SIMU_SEED=${SEED}" > "${PROV_DIR}/${bp_prefix}.seed"
        echo "$bp_prefix" >> "${prefix}.batchlist"
        left=$(( left - take ))
    done

    # --- stitch the batches ----------------------------------------------
    # THE TWO FILES HAVE DIFFERENT LAYOUTS AND NEED DIFFERENT JOINS.
    #
    #   .hanc   from bp2anc.pl: ONE LINE PER HAPLOTYPE, each line N_SITES
    #           characters. Batches STACK -- plain `cat`. 2b has always done
    #           it this way (it then transposes to .hanc2); 6b did not.
    #   .phgeno one line per SITE, one character per haplotype. Batches join
    #           SIDE BY SIDE -- `paste -d ''`.
    #
    # An earlier version pasted both, on the belief that .hanc was
    # site-per-line. The fixture that "verified" it was hand-written in
    # site-per-line layout, so it tested the assumption against itself and
    # could not have caught this.
    #
    # The per-batch check is on LINE LENGTH, not line count: every batch
    # covers the same markers but holds a different number of haplotypes, so
    # the last (short) batch fails a line-count check on every model.
    if [[ "$NBATCH" -eq 1 ]]; then
        mv "${prefix}.b1.hanc" "${prefix}.hanc"
        [[ -s "${prefix}.b1.phgeno" ]] && mv "${prefix}.b1.phgeno" "${prefix}.phgeno"
        { echo "# ${model} ${CHR}: 1 batch, n=${n}"; cat "${prefix}.batchlist"; } > "${prefix}.batches"
        cp "${PROV_DIR}/${prefix}.b1.dat" "${PROV_DIR}/${prefix}.dat" 2>/dev/null || true
    else
        width=$(head -1 "${prefix}.b1.hanc" | tr -d '\n' | wc -c)
        while read -r bpx; do
            w=$(head -1 "${bpx}.hanc" | tr -d '\n' | wc -c)
            [[ "$w" -eq "$width" ]] || { echo "ERROR: ${bpx}.hanc lines are ${w} sites, ${prefix}.b1.hanc is ${width}. Batches must share a marker set." >&2; exit 6; }
        done < "${prefix}.batchlist"
        cat $(awk '{printf "%s.hanc ", $0}' "${prefix}.batchlist") > "${prefix}.hanc"
        if ls "${prefix}".b*.phgeno >/dev/null 2>&1; then
            paste -d '' $(awk '{printf "%s.phgeno ", $0}' "${prefix}.batchlist") > "${prefix}.phgeno"
        fi
        # The batch layout, for the record (it was written under the .haps
        # name until 30 Nov; 6d read it as haplotypes and stopped).
        {
            echo "# ${model} ${CHR}: ${NBATCH} batch(es), n=${n}"
            cat "${prefix}.batchlist"
        } > "${prefix}.batches"
        # The model's .dat records the FULL n; the per-batch ones are archived.
        write_dat "$model" "$comps" "$props" "$gen" "$n" "${prefix}.dat"
        cp "${prefix}.dat" "${PROV_DIR}/${prefix}.dat"
        echo "[$(date +%T)] [${CHR}] [${model}] stitched ${NBATCH} batches -> $(wc -l < "${prefix}.hanc") haplotypes x ${width} sites"
    fi

    # SITE-PER-LINE COPY, as 2b's .hanc2. The validators
    # (validate-simset-tracts.py, cohort-ancestry-summary.py) read one line
    # per site; bp2anc.pl writes one line per haplotype. Transpose once here
    # rather than making every reader guess.
    sed 's/./& /g' "${prefix}.hanc" > "${prefix}.hanc1"
    # -I (isolated): ignores PYTHONHOME / PYTHONPATH / the user site dir, so a
    # leaked system-anaconda environment cannot reach this interpreter. Every
    # other python3 call in these stages already had it; this one did not.
    python3 -I -c "import sys; rows=[l.split() for l in sys.stdin if l.strip()]; print('\n'.join(' '.join(c) for c in zip(*rows)))" \
        < "${prefix}.hanc1" | tr -d ' ' > "${prefix}.hanc2"
    rm -f "${prefix}.hanc1"
    n_hap_out=$(wc -l < "${prefix}.hanc")
    n_site_out=$(wc -l < "${prefix}.hanc2")
    echo "[$(date +%T)] [${CHR}] [${model}] .hanc ${n_hap_out} haplotypes -> .hanc2 ${n_site_out} sites"
    if [[ "$n_hap_out" -ne $(( 2 * n )) ]]; then
        echo "ERROR: ${prefix}.hanc has ${n_hap_out} haplotypes, expected $(( 2 * n )) for n=${n}." >&2
        exit 7
    fi
    if [[ "$n_site_out" -ne "$N_SITES" ]]; then
        echo "ERROR: ${prefix}.hanc2 has ${n_site_out} sites, the .snp has ${N_SITES}." >&2
        exit 7
    fi
done < .models.tsv
rm -f .models.tsv

echo "[$(date +%T)] [${CHR}] DONE -> ${WORKDIR}"
echo "[$(date +%T)] [${CHR}] breakpoints + seeds archived in ${PROV_DIR}"

# The .dat generation lines are the one assumption here that cannot fail
# loudly: `mixer` simulates whatever history it parses and reports nothing if
# that is not the history that was meant. Tract length is the observable that
# betrays it, so the check runs as part of the job rather than waiting to be
# remembered. It does not fail the task -- the output is still a valid
# realisation of SOME demography, and one chromosome's deviation is noisy --
# but the verdict lands in the log next to the run that produced it.
#
# TWO CHECKS, DELIBERATELY DIFFERENT STATISTICS over the same truth, so a bug
# in one does not reproduce in the other:
#
#   validate-simset-tracts.py    counts ancestry SWITCHES per Morgan
#   cohort-ancestry-summary.py   measures ancestry FRACTIONS per individual
#
# The second exists because the ancestry MEANS stay correct under the failure
# -- the pulse proportions come off the .dat's first line and survive even
# when the terminal generation line is ignored -- so checking means alone is a
# false reassurance. It is the between-individual SPREAD that carries the
# signal: ~0.30 at gen 2 against ~0.077 at gen 16 per chromosome. A cohort
# that silently ran one generation shows right means with SDs several times
# too wide, uniformly.
VALIDATE="${VALIDATE:-${REPO_DIR}/scripts/validate-simset-tracts.py}"
ANCSUM="${ANCSUM:-${REPO_DIR}/scripts/cohort-ancestry-summary.py}"
if [[ -s "$VALIDATE" ]] && command -v python3 >/dev/null; then
    echo "[$(date +%T)] [${CHR}] validating tract lengths against intended generations"
    python3 -I "$VALIDATE" --simset "$OUTDIR" --individuals "$INDIV_TSV" \
        --chr "$CHR" || {
        echo "[$(date +%T)] [${CHR}] *** TRACT VALIDATION FAILED -- read the table above"
        echo "[$(date +%T)] [${CHR}] *** do not score this cohort until it passes"
    }
fi
if [[ -s "$ANCSUM" ]] && command -v python3 >/dev/null; then
    echo "[$(date +%T)] [${CHR}] ancestry proportions: mean AND between-individual spread"
    python3 -I "$ANCSUM" --simset "$OUTDIR" --individuals "$INDIV_TSV" \
        --chr "$CHR" --out "${PROV_DIR}/ancestry_summary.${CHR}.txt" || {
        echo "[$(date +%T)] [${CHR}] *** ANCESTRY SPREAD DISAGREES WITH THE INTENDED GENERATIONS"
        echo "[$(date +%T)] [${CHR}] *** note the MEANS can look right while this fails"
    }
fi

date +%FT%T > "${WORKDIR}/.done"
echo "[$(date +%T)] [${CHR}] marked done: ${WORKDIR}/.done"
