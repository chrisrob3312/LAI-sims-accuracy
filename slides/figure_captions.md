# Figure and table captions — 3-way LAI accuracy rerun

Drafted 4 Dec 2026. The figures carry a title, a key and the numbers; everything
else lives here, so the images stay clean enough for a slide. Regenerate the
images with `python3 slides/make_composition_figure.py`,
`python3 slides/make_rerun_figures.py` and
`python3 slides/make_metrics_table.py` (off the cluster — the shapeit5 env has
no matplotlib). Each is written as PNG and as SVG with live text, so every
label can be edited in PowerPoint.

---

## Figure 1 — `fig_composition_vs_size`

**The Indigenous American genomes we add improve inference in both cohorts; a
bigger single-population panel does not.**

Rows are reference panels in the order they were **built**, not ranked by
size. The upper block holds the four panels of this study — HGDP (n = 31),
+25 MXB (56), +50 MXB (81) and the homogeneity-filtered panel (88) — and the
lower block the two from Honorato-Mauer et al. 2025, PEL only (86, a single
population) and PEL + EAS (587, of which 501 genomes are East Asian).

**Left column.** Each panel's Indigenous American reference component drawn
as 100 % of its own samples and divided into populations. **Colour is the
population's geographic region**, ordered north to south, with shades
separating the populations inside a region — so HGDP Maya, MXB Maya and MXB
Tzotzil sit together in one hue rather than being split by which project
sequenced them. East Asia is grey, the one block that is not the ancestry
being inferred. Row labels give total size *n*, population count and region
count.

Regions come from `reference_ids/population_regions.tsv`, which records every
assignment and flags the judgement calls. They are **geographic and linguistic
groupings, not measured genetic affinity** — no clustering was run to produce
them, and two entries deserve care: PEL and MXL are 1000 Genomes *cohort*
samples (Peruvians in Lima, Mexican-ancestry individuals in Los Angeles), not
community samples, and PEL is used unfiltered in the PEL-only and PEL + EAS
panels but Q ≥ 0.94 filtered in the homogeneity panel, so the same label means
different things in different rows.

**Which archive supplied which genomes** is reference material rather than
part of the claim, so it is text and supplement rather than a second strip on
the figure. Across all six panels, 685 distinct samples: 594 from 1000
Genomes, 50 from the Mexican Biobank, 27 from HGDP and 14 from SGDP. The SGDP
contribution is easy to miss and worth stating — it supplies most of the
homogeneity panel's Oaxacan diversity (Mixe ×3, Zapotec ×2, Mixtec ×1) and all
of its Quechua (×3) and Chane (×1); and four SGDP genomes
(`LP6005441-DNA_B04`, `_B12`, `_F10`, `_H06` — Simons sequencing of Colombian,
Surui, Pima and Karitiana individuals) are in every HGDP-derived panel
including the HGDP-only baseline, so no panel here is single-archive.
`results/tables/panel_samples.tsv` lists all 685 sample identifiers with
archive, population, region and panel membership;
`panel_composition_populations.tsv` is the same thing aggregated per
population.

**Centre and right columns.** Change in Indigenous American true-positive rate
against the HGDP panel, one subplot per simulated cohort, two bars per row for
whole-genome and GSA-array density. Bars carry a 95 % percentile bootstrap
interval on the paired difference; stars are Benjamini–Hochberg adjusted
(\* p < 0.05, \*\* p < 0.01, \*\*\* p < 0.001, \*\*\*\* p < 0.0001).

**Measurement follows Honorato-Mauer et al.** so the numbers sit beside the
published ones: one true-positive rate per haplotype, pooled across the 22
autosomes, n = 60 per arm, paired Wilcoxon. RFMix only — FLARE's `min-mac=50`
admits more markers as the panel grows, so it cannot be compared across panels
on a fixed denominator.

**The two blocks use separate x scales**, marked on the axes. PEL + EAS loses
1.7 pp on the array; on one shared scale that single bar sets the range and
compresses the four panels the figure is about into a sliver.

What the rows show:

- **Every panel we added beats the HGDP baseline, in both cohorts, at both
  densities — eight comparisons, all p.adj < 1e-4.** +25 MXB gives +0.17 pp
  (Brazilian-like, WGS) and +0.18 pp (Mexican-like); the homogeneous panel
  +0.23 and +0.19 pp. On the array the same additions are worth roughly twice
  as much: +0.32 to +0.44 pp.
- **The gain arrives early and then flattens.** Most of it is bought by the
  first 25 MXB genomes; +50 MXB and the homogeneous panel add little beyond
  that on whole-genome data, and the three are within 0.06 pp of one another.
- **Going bigger without going broader costs accuracy.** PEL only is 2.8× the
  size of HGDP and *below* it (−0.22 pp Brazilian-like, p.adj = 0.020).
  PEL + EAS is 19× the size and the worst panel tested (−0.52 pp WGS,
  −1.68 pp array).
- **Size held, composition varied.** PEL only (86 samples, 1 population) and
  the homogeneous panel (88 samples, 18 populations) are effectively the same
  size: +0.45 and +0.69 pp for the Brazilian-like cohort on WGS and array,
  +0.26 and +0.34 pp for the Mexican-like cohort, all four p.adj ≤ 8.7e-09.

Two caveats belong here rather than in the plot. The homogeneous panel differs
from the Peruvian panel on two axes at once — breadth (18 vs 1 population) and
ancestry homogeneity (Q ≥ 0.94 filtered vs unfiltered) — so that contrast
bounds their combined effect, not breadth alone; HGDP vs PEL is the less
confounded comparison and points the same way. The Mexican-like +50 MXB cell
is marked *n/a — donor leak* rather than drawn as zero, and it is impossible
rather than pending: the 50 Mexican Biobank genomes are split 25 into the
reference and 25 held out as simulation donors, with no overlap, and the
+50 MXB panel puts all 50 in the reference. For the Mexican-like cohort,
whose Indigenous American donors are those held-out genomes, all 25 would sit
inside the panel under test. The Brazilian-like cohort is unaffected — its
donors are HGDP only, and its overlap with that panel is zero. Nine East
Asian identifiers in the PEL + EAS list resolve to no named population; they
are counted in *n* and in the East Asian block. Composition counts come from
`reference_ids/`, tabulated in `results/tables/panel_composition.tsv`; the
tests, with intervals, are in `results/tables/honorato_mauer_panel_tests.tsv`.

An earlier version of this figure plotted accuracy against the overlap between
each panel's population mix and the simulated cohort's donor mix. That axis
was dropped as circular — the Brazilian-like donors *are* the HGDP panel
samples, so it scores near 1 for the panel the donors came from and 0 for any
panel excluding them, and within the HGDP family it runs backwards against
accuracy.

---

## Figure 2 — `fig_panel_balacc`

**Indigenous American accuracy by reference panel, caller and marker density.**

Balanced accuracy, (recall + specificity)/2, for Indigenous American ancestry in
30 simulated individuals per cohort across all 22 autosomes. Each group of bars
is one reference panel; within a group the four bars are RFMix and FLARE at
whole-genome and at Illumina GSA array density. The light rule separates the
four panels that **keep** the 31 HGDP genomes and add to them from the two that
**replace** them. The + 50 MXB panel was not run for the Mexican-like cohort,
because the extra 25 Mexican Biobank genomes it adds are that cohort's own
simulation donors. Every panel shares the same European (74 1000 Genomes IBS)
and African (72 1000 Genomes YRI) reference; only the Indigenous American
component differs. The y axis is cut at 0.88 and the cut is labelled.

Balanced accuracy is used rather than F1 because it does not move with how much
of the genome an ancestry is, which differs between the two cohorts. F1 ranks
the panels in the same order; see Supplementary Figure S1.

> **Caveat to state wherever RFMix and FLARE appear together.** The two callers
> are not scored on the same sites. FLARE's `min-mac=50` drops reference markers
> whose minor-allele count is below 50, so FLARE is scored on 15–23% of RFMix's
> whole-genome calls, and on steadily **more** sites as the reference panel grows
> (212.1M calls with HGDP, n=31, through 326.6M with PEL + EAS, n=587). RFMix is
> scored on an identical site set for every panel. Read each caller's shape
> across panels, not the vertical gap between callers, until the common-site
> rescoring is done.

## Supplementary Figure S1 — `fig_panel_f1`

As Figure 1, with F1 in place of balanced accuracy. Included to show that the
panel ranking does not depend on the choice of summary metric.

## Figure 3 — `fig_ancestry_by_cohort`

**F1 falls for a rare ancestry; balanced accuracy does not.**

Per-ancestry balanced accuracy and F1 for RFMix at whole-genome density on the
homogeneous reference panel (88 Indigenous American genomes), 30 simulated
individuals per cohort, all 22 autosomes. Indigenous American, European and
African ancestry make up 14.9%, 60.3% and 24.8% of the Brazilian-like genome and
50.5%, 44.3% and 5.2% of the Mexican-like one.

The gap between the two bars is the prevalence effect. It is negligible
everywhere except African ancestry in the Mexican-like cohort, where balanced
accuracy is 0.9874 and F1 is 0.9250. That run makes **fewer** African errors per
non-African call than the Brazilian-like one — 0.78% against 1.02% — but African
ancestry is 5% of its genome instead of 25%, so a far larger share of the
African calls it does make are wrong. Precision and F1 move with the base rate;
recall, specificity and balanced accuracy do not.

The practical point: in an admixed cohort with unbalanced ancestry proportions,
report recall and precision separately, or a prevalence-free summary. A single
concordance or F1 figure will make the rarest ancestry look like a caller
failure when the caller is behaving identically.

## Figure 4 — `fig_error_modes` (and `_flare`)

**An Indigenous American miscall is a European call, whatever the panel.**

Where true Indigenous American sites actually get called, counted from
truth-by-call pairs over the 60 haplotypes and 22 autosomes. Facets are cohort
(columns) by marker density (rows); bars are stacked by what the miscall was
instead, and the number above each bar is the total miscall rate. A red *n*/22
marks an arm scored on fewer than 22 chromosomes. `fig_error_modes` is RFMix,
`_flare` is FLARE.

The result is the same in **all 22 scored arms**: European miscalls outnumber
African ones **6.0 to 8.4 to one**. And every panel effect, gain or loss, is
almost entirely an Indigenous-American-to-European exchange with the African
rate nearly flat — for the Brazilian-like cohort on whole-genome data the
homogeneity panel's +0.22 pp over HGDP is −0.21 pp European and −0.02 pp
African; for the Mexican-like cohort the +0.19 pp is −0.20 pp European and
+0.01 pp African. PEL + EAS does the same thing in reverse, and on the FLARE
array arm it reaches 19.8 % European.

This **corrects an earlier reading of ours.** Decomposing pooled counts, we
had inferred that the Brazilian-like cohort's extra errors were absorbed
almost entirely as African false positives (+1.58M) while European false
positives fell. Counted directly, that is wrong: the exchange is with European
in both cohorts. The pooled-count decomposition could not see it, because a
false positive for one ancestry is a false negative for another and the pooled
totals do not record which — exactly why the inference was labelled a lead
rather than a result, and why this job was run to settle it. It settles it
against us, and in agreement with Honorato-Mauer et al. 2025, who report
miscalls most often calling European at true Indigenous American sites.

Source: `results/tables/confusion/` (eight tables, one per cohort, caller and
density), summarised to `results/tables/confusion_summary.tsv` by
`slides/make_confusion_summary.py`.

Coverage: the Brazilian-like tables are complete, 132 of 132 combinations. The
Mexican-like tables omit the +50 MXB arm, which cannot exist (see Figure 1),
and the whole-genome table is missing `NAT_PEL` chromosome 16, where a
concurrently running simulation job rewrote the shared truth position file
mid-read; the file is intact and that arm is 21 of 22 chromosomes. Re-running
the Mexican-like job while nothing else writes to the simulation directory
will close it.
- **A common-site RFMix against FLARE comparison**, intersecting the two callers'
  call sets before scoring. Until this exists, the caller comparison is
  directional only.
- **Runtime.** FLARE's 484 cells finished in far less wall time than RFMix's,
  which is a real argument for FLARE that none of these figures captures. Pull
  the per-task elapsed times out of `sacct` and add a panel.

---

## Internal check (not for the paper) — `fig_aug_vs_rerun`

**Adding Mexican Biobank genomes hurt the Brazilian-like cohort before the panel
was rebuilt, and helps it now.**

Indigenous American balanced accuracy for RFMix at whole-genome density, in the
August 2026 pilot (commit `26eee4e`, archived in `results/archive_aug2026/`) and
in this rerun. In the August run both cohorts were simulated from `Brasa.dat`
(15/60/25, g=12) and differed only in their Indigenous American donors, so only
the **Brazilian-like** cohort's levels are comparable between the two runs; for
the Mexican-like cohort compare the shape across panels, not the height.

Between the runs the joint reference panel was rebuilt from unfiltered inputs,
all 4,557 genomes were phased together in one SHAPEIT5 run, KING de-duplication
was applied, NAT_HOMOG was rebuilt at Q ≥ 0.94 with donors and their first-degree
relatives removed, and three YRI donors were swapped. The admixture model and
the Indigenous American donors of the Brazilian-like cohort did not change.

In August, adding Mexican Biobank genomes to the Brazilian-like cohort's
reference **cost** accuracy: +25 MXB −0.0049, +50 MXB −0.0136 and the homogeneous
panel −0.0059 in balanced accuracy against the HGDP baseline. After the rebuild
the same additions **gain** 0.0009 to 0.0011. The Mexican-like cohort preferred
the MXB-augmented and homogeneous panels in both runs (+0.0028 and +0.0021 in
August, +0.0008 and +0.0010 now).

The second thing this figure shows is that **every** panel effect shrank. Across
the six Brazilian-like panels the spread in balanced accuracy was 1.41
percentage points in August and is 0.38 now; the largest single deviation from
baseline fell from −0.0136 to −0.0027. So most of what looked like a
reference-panel effect in the pilot was a data-processing effect. Once all 4,557
genomes are called and phased together, the choice among Indigenous American
reference panels barely moves RFMix at whole-genome density.

Where panel choice still matters is where information is scarce. In the rerun
the Brazilian-like spread across panels is 0.38 pp for RFMix at whole-genome
density, 1.15 pp for RFMix at array density, 1.61 pp for FLARE at whole-genome
density and 5.64 pp for FLARE at array density.

The cause is **not** a phasing batch effect — the Mexican Biobank genomes were
phased together with HGDP + 1000 Genomes in both runs. Until the rebuild the
MXB preparation ran `bcftools +fixref -m flip -d`, which skips ambiguous A/T and
C/G pairs and drops them: the array recipe applied to forward-strand
whole-genome calls. HGDP + 1000 Genomes and Almarri kept theirs, so the merged
panel held no MXB record at any palindromic site, and the merge fills a missing
record as homozygous reference.

**Measured, on chromosome 22** (`scripts/fixref-palindromic-test.sh`): the old
recipe drops 22,927 palindromic records, 22,860 of them — 99.7% — carrying a
non-reference MXB genotype. That is 16.2% of the chromosome's records, nearly
all informative, silently set to homozygous reference for every MXB genome.

A distorted reference haplotype only hurts when the target does not share the
distortion. The Mexican-like cohort's donors are MXB genomes from the same
prepared panel, so reference and target carried the same artefact and its
ranking never moved; the Brazilian-like cohort's donors are HGDP, with real
palindromic genotypes, so the MXB reference haplotypes were a poor match.

**The rebuilt panel is clean** (`scripts/palindromic-af-check.sh`). Keeping
these sites has its own failure mode — a misread strand becomes a silently
mirrored allele frequency rather than a missing record. On chromosome 22, MXB
allele frequencies against the other 395 Indigenous American genomes correlate
0.9162 across 9,212 palindromic sites and 0.9170 across 55,641 others, with
9.6% against 9.8% on opposite sides of 0.5. A mirrored cohort would show a
negative correlation among palindromic sites alone.

---

## Table 1 — `publication_table_ancestry`

**Accuracy by ancestry, both callers, both densities.** Homogeneous reference
panel. Recall, precision, F1, balanced accuracy and one-vs-rest per-site
accuracy for each of the three ancestries, in each cohort, for RFMix and FLARE
at both densities. Source: `results/tables/publication_table_ancestry.tsv`;
confidence intervals for recall, precision and F1 are in
`publication_table_full.tsv`.

Accuracy here is (TP + TN) / N for that ancestry against the other two. For an
ancestry that is a small share of the genome it is dominated by correct
rejections and sits close to 1 however the caller performs — African ancestry in
the Mexican-like cohort scores 0.9917 on it while scoring 0.9250 on F1. It is
reported because it is the number most readers expect, but balanced accuracy is
the one to compare on.

## Table 2 — `publication_table_panel`

**Indigenous American accuracy by reference panel, both callers, both
densities.** Best panel per arm × cohort × metric in bold. Source:
`results/tables/publication_table_panel.tsv`; the paired Wilcoxon tests against
the HGDP baseline are in `publication_table_panel_vs_baseline.tsv`.

Note that the precision column often picks a different winner from the other
four. A panel that makes the caller conservative — PEL + EAS for FLARE, for
instance — calls Indigenous American ancestry less often, so it is right more
often when it does, at a large cost in recall. Read precision together with
recall, or read the F1 and balanced-accuracy columns.

---

## Table 3 — `publication_table_balacc` (and `_flare`)

**Improvement in Indigenous American balanced accuracy, by reference panel.**

Balanced accuracy, (recall + specificity) / 2, per reference panel and cohort,
at both marker densities, with the change against the HGDP panel. Computed per
haplotype from counts pooled over the 22 autosomes, then averaged over the 60
haplotypes; the change is a paired comparison on the same haplotypes
(Wilcoxon, Benjamini–Hochberg adjusted) with a 95 % percentile bootstrap
interval on the paired difference. Bold marks an improvement whose interval
excludes zero.

**Why balanced accuracy as well as the true-positive rate.** A TPR says how
much of an ancestry was recovered and nothing about how much of everything
else was wrongly called that ancestry. For Indigenous American tracts — a
seventh of the Brazilian-like genome and about half the Mexican-like one —
false positives are the error that matters, and balanced accuracy is the
cheapest summary that sees them. It is also prevalence-free, so the two
cohorts can be read side by side despite carrying very different amounts of
the ancestry.

Every panel added in this study improves on HGDP in both cohorts at both
densities: +0.08 to +0.21 pp, all eight BH-adjusted p < 1e-4, every interval
clear of zero. PEL only is at or below baseline (−0.19 to −0.01 pp); PEL + EAS
is below it everywhere (−0.19 to −0.97 pp). `publication_table_balacc_flare`
is the same table for FLARE and should be read with the marker-set caveat: its
`min-mac=50` filter admits more markers as the panel grows, so its
across-panel differences are confounded with marker count.

Source: `results/tables/balanced_accuracy.tsv` and
`balanced_accuracy_panel_tests.tsv`, written by
`slides/balanced_accuracy_tests.py`.

---

## Supplementary Figure S2 — `fig_panel_boxplot_balacc` (and `_tpr`)

**Indigenous American accuracy by reference panel, over the 60 simulated
haplotypes.**

The same comparison as Figure 1, drawn as distributions rather than paired
differences, in the layout of Honorato-Mauer et al. 2025 figure 2A. Facets are
cohort (columns) by marker density (rows); x is the reference panel, ours in
build order and the published benchmark's after a rule. Boxes give the median
and interquartile range over the 60 haplotypes, whiskers 1.5 × IQR, dots
beyond. The dashed line is the HGDP median. Stars are the paired Wilcoxon
against HGDP on the same haplotypes, Benjamini–Hochberg adjusted. RFMix only.
`_tpr` is the same figure on the true-positive rate, directly comparable to
her figure 2A; `_balacc` uses balanced accuracy.

**What Honorato-Mauer et al. actually measure.** The true-positive rate, and
nothing else: it is the y axis of every panel of their figures 1 and 2, the
body of their Table 1 and the quantity compared in their Table S2. Balanced
accuracy, specificity and F1 do not appear in that paper, and the only two
uses of the word “precision” in it are “precision medicine” and “the highest
precision” in the statistical sense. Their one other measurement is the
miscall decomposition of their figure 3 — percentage of wrong calls along
chromosome 1 and total miscall counts, split by directed error mode (AMR
miscalled EUR, EUR miscalled AFR, and so on), which is a directed confusion
matrix drawn as bars.

So: the **layout** of this figure is theirs, and `_tpr`'s **metric** is theirs;
`_balacc`'s metric is this study's addition, and its footer says so on the
figure. Anything presented as “scored the way the published benchmark scores
it” should use the true-positive rate; balanced accuracy belongs beside it as
the thing a true-positive rate cannot see, not as a reproduction of it.

**What this figure adds, and what it costs.** It shows the spread, which the
paired-difference figure hides: haplotype-to-haplotype variation runs from
about 0.92 to 0.99, while the shift between panels is on the order of 0.001.
The boxes therefore overlap almost completely. That is not a contradiction of
Figure 1 — the test is paired, so a shift far smaller than the spread can still
be highly consistent — but it is the honest scale of the effect, and it is why
the main figure plots differences. Use this one to show how much of the
error budget is haplotype variation rather than panel choice; use Figure 1 to
show what changing the panel buys.

---

## Still to make

- **Re-run the Mexican-like confusion job** once the 2x2 chain is quiet, to
  recover `NAT_PEL` chromosome 16. Nothing is damaged; the read raced a
  concurrent write to the shared simulation directory.
- **A common-site FLARE-across-panels comparison.** FLARE's `min-mac=50`
  admits more markers as the panel grows, so its across-panel differences are
  confounded with marker count. The RFMix-vs-FLARE comparison on shared
  markers is done; this one, an intersection across panels within FLARE, is
  not.
- **The HGDP + PEL arm**, which would separate "add Peruvians to HGDP" from
  "replace HGDP with Peruvians". Only the replacement has been run.
- **Runtime.** FLARE finished its cells in far less wall time than RFMix,
  which is a real argument for FLARE that none of these figures captures.
  Pull the per-task elapsed times out of `sacct` and add a panel.

