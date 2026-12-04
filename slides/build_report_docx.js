// Build the shareable Word report for the 3-way LAI accuracy rerun.
//   node slides/build_report_docx.js
// Writes slides/LAI_accuracy_rerun_report.docx, embedding the PNGs that
// slides/make_rerun_figures.py and slides/make_metrics_table.py produce.
const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, ImageRun, PageBreak,
  Table, TableRow, TableCell, WidthType, ShadingType, AlignmentType,
  BorderStyle, LevelFormat, PageOrientation, LineRuleType,
} = require("docx");

const REPO = path.resolve(__dirname, "..");
const NAVY = "0E2841", TEAL = "156082", ORANGE = "E97132", GREY = "595959";
const BODY = 22;            // 11 pt, in half-points
const CONTENT_PX = 624;     // US Letter, 1" margins

const img = (rel, h, caption) => {
  const p = path.join(REPO, rel);
  const out = [new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { before: 160, after: 60 },
    children: [new ImageRun({
      type: "png", data: fs.readFileSync(p),
      transformation: { width: CONTENT_PX, height: h },
    })],
  })];
  if (caption) {
    out.push(new Paragraph({
      spacing: { after: 200 },
      children: [new TextRun({ text: caption, size: 18, italics: true, color: GREY })],
    }));
  }
  return out;
};

const p = (text, opts = {}) => new Paragraph({
  spacing: { after: opts.after === undefined ? 120 : opts.after },
  children: [new TextRun({ text, size: BODY, bold: !!opts.bold, italics: !!opts.italics,
                           color: opts.color })],
});

// A paragraph built from [text, {bold}] pairs, so a bullet can carry a lead-in.
const rich = (parts, opts = {}) => new Paragraph({
  spacing: { after: opts.after === undefined ? 120 : opts.after },
  numbering: opts.bullet ? { reference: "bullets", level: opts.level || 0 } : undefined,
  children: parts.map(([t, o = {}]) => new TextRun({
    text: t, size: BODY, bold: !!o.b, italics: !!o.i, color: o.c,
  })),
});

const bullet = (parts, level = 0) => rich(parts, { bullet: true, level, after: 100 });

const h1 = (t) => new Paragraph({ text: t, heading: HeadingLevel.HEADING_1 });
const h2 = (t) => new Paragraph({ text: t, heading: HeadingLevel.HEADING_2 });

// ------------------------------------------------------------------ tables
const cell = (text, { bold, bg, align, width } = {}) => new TableCell({
  width: { size: width, type: WidthType.DXA },
  shading: bg ? { type: ShadingType.CLEAR, fill: bg, color: "auto" } : undefined,
  margins: { top: 60, bottom: 60, left: 90, right: 90 },
  children: [new Paragraph({
    alignment: align === "c" ? AlignmentType.CENTER
             : align === "r" ? AlignmentType.RIGHT : AlignmentType.LEFT,
    children: [new TextRun({
      text, size: 19, bold: !!bold,
      color: bg === NAVY || bg === TEAL || bg === ORANGE ? "FFFFFF" : undefined,
    })],
  })],
});

const simpleTable = (widths, header, rows, headerBg = NAVY) => new Table({
  columnWidths: widths,
  width: { size: widths.reduce((a, b) => a + b, 0), type: WidthType.DXA },
  rows: [
    new TableRow({
      tableHeader: true,
      children: header.map((t, i) =>
        cell(t, { bold: true, bg: headerBg, width: widths[i], align: i ? "c" : "l" })),
    }),
    ...rows.map((r, ri) => new TableRow({
      children: r.map((t, i) => cell(t, {
        width: widths[i], align: i ? "c" : "l",
        bg: ri % 2 ? "F2F6F9" : undefined,
      })),
    })),
  ],
});

// ------------------------------------------------------------------ content
const children = [];

children.push(new Paragraph({
  spacing: { after: 80 },
  children: [new TextRun({
    text: "Local ancestry inference accuracy in simulated three-way admixed genomes",
    size: 36, bold: true, color: NAVY,
  })],
}));
children.push(new Paragraph({
  spacing: { after: 60 },
  children: [new TextRun({
    text: "Reference-panel composition, caller and marker density in a Brazilian-like and a Mexican-like cohort",
    size: 24, color: TEAL,
  })],
}));
children.push(new Paragraph({
  spacing: { after: 240 },
  border: { bottom: { style: BorderStyle.SINGLE, size: 6, color: "C9D6E0", space: 6 } },
  children: [new TextRun({
    text: "Atkinson Lab, Baylor College of Medicine  ·  internal results summary  ·  4 December 2026  ·  not for circulation outside the lab",
    size: 18, italics: true, color: GREY,
  })],
}));

children.push(h1("1. Summary"));
children.push(p(
  "We measured local ancestry inference (LAI) accuracy against known truth in simulated three-way admixed " +
  "genomes (Indigenous American, European, African) under two admixture histories, and asked what the " +
  "Indigenous American reference panel, the caller and the marker density each contribute. The grid is " +
  "complete: 2 cohorts × 2 callers × 2 densities × 5 or 6 reference panels × 22 autosomes, 968 runs, " +
  "all scored."));
children.push(rich([["Three findings carry the work.", { b: true }]], { after: 80 }));
children.push(bullet([
  ["Composition beats size. ", { b: true }],
  ["At essentially identical size, a reference panel spread across 18 Indigenous American populations " +
   "(the homogeneity-filtered panel, n = 88) beats one drawn from a single population (1000 Genomes " +
   "Peruvians, n = 86) in all 8 cohort × caller × density arms. Diluting the Indigenous American " +
   "reference with 501 East Asian genomes (n = 587, the largest panel tested) is the worst option " +
   "everywhere, by up to 5.6 percentage points."],
]));
children.push(bullet([
  ["Panel choice matters most where information is scarce. ", { b: true }],
  ["In the Brazilian-like cohort the spread across the six panels is 0.38 percentage points for RFMix at " +
   "whole-genome density and 5.64 for FLARE at array density. At whole-genome density with RFMix, the " +
   "panel is close to irrelevant; at array density, or with a less robust caller, it is the dominant choice."],
]));
children.push(bullet([
  ["Upstream data handling can manufacture a panel effect. ", { b: true }],
  ["The August 2026 pilot found that adding Mexican Biobank genomes to the Brazilian-like cohort's " +
   "reference cost accuracy. After the panel was rebuilt, the same additions help. Two documented input " +
   "changes explain it (§6.2). Any reference-panel recommendation is conditional on how the panel was built."],
]));
children.push(p(
  "A fourth point is about reporting rather than biology: F1 and precision fall for an ancestry that is a " +
  "small share of the genome even when the caller behaves identically, so cross-cohort comparisons need a " +
  "prevalence-free metric (§6.4)."));

children.push(h1("2. Decisions we would like your view on"));
children.push(bullet([
  ["Run the missing 2 × 2 cell(s)? ", { b: true }],
  ["Two simulated cohorts currently confound Indigenous American ancestry fraction with donor " +
   "composition, so we cannot say why the Mexican Biobank panel helps (§7.2). Two more runs with the " +
   "existing models and donor sets would separate them. We think this is the highest-value next run."],
]));
children.push(bullet([
  ["Where does this belong — a section of the Brazilian reference-panel paper, or its own? ", { b: true }],
  ["Our view in §7.4: as a section, with a bridging analysis that runs local ancestry inference on " +
   "imputed array data panel by panel, so the imputation and local-ancestry halves make one argument " +
   "instead of two parallel ones."],
]));
children.push(bullet([
  ["Should the simulation be recalibrated to the target cohort's own ancestry proportions? ", { b: true }],
  ["The Brazilian-like cohort currently uses 15/60/25 at 12 generations. If the paper's cohort has its " +
   "own ADMIXTURE proportions and a generations estimate, a recalibrated run is one line of model file."],
]));
children.push(bullet([
  ["How much of the metric discussion (§6.5) to keep? ", { b: true }],
  ["It is a short methods contribution, not the point of the paper, but it affects how our numbers should " +
   "be compared with published ones."],
]));
children.push(p(
  "Two analyses are queued and will change parts of §6.3 and §6.1: scoring both callers on their common " +
  "markers, and a true confusion matrix. Nothing in those sections should be quoted until they land.",
  { after: 200 }));

children.push(h1("3. What was simulated"));
children.push(simpleTable([2300, 3200, 3200], ["", "Brazilian-like", "Mexican-like"], [
  ["Ancestry at the pulse (NAT / EUR / AFR)", "0.15 / 0.60 / 0.25", "0.50 / 0.45 / 0.05"],
  ["Measured share of scored calls", "14.9% / 60.3% / 24.8%", "50.5% / 44.3% / 5.2%"],
  ["Generations since admixture", "12", "16"],
  ["Individuals (haplotypes)", "30 (60)", "30 (60)"],
  ["Indigenous American donors", "31 HGDP", "the same 31 + 25 MXB"],
  ["European / African donors", "30 1KG IBS / 29 1KG YRI", "the same"],
  ["admix-simu model", "Brasa.dat", "MexLike.dat"],
]));
children.push(p("", { after: 80 }));
children.push(p(
  "Donors are excluded from every reference panel, and the simulation aborts if any donor has a " +
  "first-degree relative (KING ≥ 0.177) in a panel. Simulated haplotypes are passed to the callers in " +
  "true phase.", { after: 200 }));

children.push(h1("4. Reference panels"));
children.push(p(
  "Every panel shares the same European reference (74 1000 Genomes IBS) and the same African reference " +
  "(72 1000 Genomes YRI); they differ only in the Indigenous American component. The distinction that " +
  "matters for reading the results is whether a panel keeps the 31 HGDP Indigenous American genomes and " +
  "adds to them, or replaces them."));
children.push(simpleTable([2500, 4100, 900, 1200],
  ["Panel", "Indigenous American component", "n", "Relation to HGDP"], [
  ["NAT_HGDP (baseline)", "HGDP: Maya 11, Pima 7, Karitiana 6, Surui 4, Colombian 3", "31", "baseline"],
  ["NAT_HGDPMXB", "the 31 HGDP + 25 Mexican Biobank", "56", "adds"],
  ["NAT_HGDPMXB_FULL", "the 31 HGDP + all 50 Mexican Biobank (Brazilian-like only)", "81", "adds"],
  ["NAT_HOMOG", "88 AMR genomes homogeneous at K = 5, across 19 populations", "88", "adds"],
  ["NAT_PEL", "1000 Genomes Peruvians only", "86", "replaces"],
  ["NAT_PEL_EAS", "Peruvians + 501 1000 Genomes East Asians", "587", "replaces"],
]));
children.push(p("", { after: 80 }));
children.push(rich([
  ["Note on NAT_PEL. ", { b: true }],
  ["As run, NAT_PEL and NAT_PEL_EAS replace the HGDP genomes rather than adding to them — " +
   "build-pel-panels.sh was written to reproduce the panel composition of Honorato-Mauer et al. 2025 " +
   "(Panel 2 = 1KG PEL alone). If the intended design for this paper is HGDP + PEL, that arm has not been " +
   "run and should be added: it is what separates “PEL is a poor match for these donors” from “replacing " +
   "the matched populations is what hurts”.", { i: true }],
], { after: 200 }));

children.push(new Paragraph({ children: [new PageBreak()] }));

children.push(h1("5. Methods"));
children.push(h2("5.1 Reference data and phasing"));
children.push(p(
  "Four whole-genome resources were merged on GRCh38, 4,557 genomes: the harmonized high-coverage " +
  "HGDP + 1000 Genomes release (Koenig et al. 2024, 4,091 genomes after their QC), 50 Mexican Biobank " +
  "genomes (GATK HaplotypeCaller/GenotypeGVCFs, lifted hg19 → GRCh38 with Picard), 279 Simons Genome " +
  "Diversity Project genomes from the raw per-sample calls, and 137 Middle Eastern genomes (Almarri et al.). " +
  "Biallelic SNVs only. Where a cohort had no record at a site its genotypes were filled homozygous " +
  "reference, with positions dropped where that fill would hide an allele carried by another cohort of the " +
  "same super-population. A site was kept if its MAF was at least 0.005 in at least one super-population. " +
  "All 4,557 genomes were phased together with SHAPEIT5 phase_common in 594 chunks of 8 cM with 2 cM " +
  "overlap, then ligated. Duplicates were removed with KING-robust."));
children.push(h2("5.2 Callers"));
children.push(p(
  "RFMix v1.5.4 in TrioPhased mode (-e 2, -w 0.2, -n 5, -G at the simulated generation, " +
  "--forward-backward, --use-reference-panels-in-EM), scoring the Viterbi path, on SHAPEIT4's GRCh38 maps. " +
  "FLARE on the same grid, with gen started at the simulated value and re-estimated by EM, min-mac = 50, " +
  "seed 20261105, on the map the simulation drew its breakpoints from. Array density is an Illumina Global " +
  "Screening Array list of 385,602 GRCh38 autosomal positions, applied to both the simulated and the " +
  "reference haplotypes; genotypes at those positions are the true ones, with no genotyping error simulated."));
children.push(h2("5.3 Metrics"));
children.push(p(
  "Per cohort × caller × density × panel × ancestry, true positives, false positives and false negatives " +
  "are pooled over all sites, haplotypes and chromosomes. Because every scored call belongs to exactly one " +
  "of three ancestries, the one-vs-rest true negatives follow (TN = N − TP − FP − FN), giving specificity " +
  "and balanced accuracy alongside recall, precision and F1. 95% intervals for recall, precision and F1 come " +
  "from a block bootstrap over the 1,320 chromosome × haplotype blocks (B = 1,000, seed 20261010). Panels are " +
  "compared with the HGDP baseline by paired Wilcoxon signed-rank test on per-block recall, Bonferroni-corrected."));
children.push(rich([
  ["Which metric to read. ", { b: true }],
  ["Recall and specificity, and therefore balanced accuracy, do not change when an ancestry's share of the " +
   "genome changes. Precision and F1 do. One-vs-rest per-site accuracy, (TP+TN)/N, is reported because it is " +
   "the number most readers expect, but for a rare ancestry it is dominated by correct rejections and sits " +
   "near 1 whatever happens — African ancestry in the Mexican-like cohort scores 0.9917 on it and 0.9250 on F1."],
], { after: 200 }));

children.push(new Paragraph({ children: [new PageBreak()] }));

children.push(h1("6. Results"));

children.push(h2("6.1 The Indigenous American reference panel"));
children.push(...img("slides/figures/fig_panel_balacc.png", 250,
  "Figure 1. Indigenous American balanced accuracy by reference panel. One group per panel; within a group, " +
  "one bar per caller × density. The rule separates panels that keep the HGDP genomes from those that " +
  "replace them. + 50 MXB was not run for the Mexican-like cohort because its extra genomes are that " +
  "cohort's own donors. The y axis is cut at 0.88. F1 ranks the panels identically (Supplementary Figure S1)."));
children.push(bullet([
  ["At matched size, diversity wins. ", { b: true }],
  ["The homogeneity-filtered panel (n = 88, 18 populations) and the single-population Peruvian panel " +
   "(n = 86) are the same size. The homogeneous panel beats the Peruvian one in all 8 arms and is the " +
   "single best panel in 5 of them; the Peruvian panel is never better than fourth. A panel that adds to " +
   "the HGDP genomes is top in 7 of the 8 arms. This is the cleanest size-controlled comparison in the " +
   "dataset."],
]));
children.push(bullet([
  ["The largest panel is the worst panel. ", { b: true }],
  ["PEL + EAS (n = 587) is last in 7 of 8 arms, costing 0.3 to 5.6 percentage points of balanced accuracy. " +
   "Reference size without ancestry match is not merely unhelpful, it is actively harmful."],
]));
children.push(bullet([
  ["Where the lost Indigenous American calls go differs by cohort. ", { b: true }],
  ["Decomposing the extra errors under PEL + EAS against the baseline: in the Brazilian-like cohort the " +
   "1.08M additional missed Indigenous American sites are absorbed almost entirely as African false " +
   "positives (+1.58M), while European false positives actually fall; in the Mexican-like cohort they " +
   "split, with the larger share going to European (+1.82M against +1.24M). Honorato-Mauer et al. 2025, " +
   "measuring this directly, report that miscalls most often call European at true Indigenous American " +
   "sites. Our decomposition is indirect — it comes from pooled counts, not a confusion matrix — so treat " +
   "it as a lead, not a result, until the confusion matrix is computed."],
]));
children.push(bullet([
  ["Adding Mexican Biobank genomes helps both cohorts, by a little. ", { b: true }],
  ["For RFMix the gain over the HGDP baseline is significant in all four arms (paired Wilcoxon, " +
   "Bonferroni-corrected) but small: +0.20 to +0.70 percentage points of recall."],
]));
children.push(bullet([
  ["European accuracy is untouched by the Indigenous American panel ", { b: true }],
  ["(every difference within ±0.25 pp, most not significant after correction), which confirms the " +
   "comparison is isolating what it should."],
]));

children.push(...img("slides/tables/publication_table_panel.png", 584,
  "Table 1. Indigenous American accuracy by reference panel, both callers, both densities. Best panel per " +
  "arm × cohort × metric in bold. Note that the precision column often picks a different winner: a panel " +
  "that makes a caller conservative calls Indigenous American ancestry less often, so it is right more " +
  "often when it does, at a large cost in recall."));

children.push(new Paragraph({ children: [new PageBreak()] }));

children.push(h2("6.2 Why this differs from the August 2026 pilot"));
children.push(...img("slides/figures/fig_aug_vs_rerun.png", 270,
  "Figure 2. The August 2026 pilot against this rerun. In the pilot both cohorts were simulated from the " +
  "Brazilian model and differed only in their Indigenous American donors, so only the Brazilian-like " +
  "cohort's levels are comparable between runs; for the Mexican-like cohort compare the shape across " +
  "panels, not the height."));
children.push(p(
  "The pilot favoured the Peruvian panel for the Brazilian-like cohort and the Mexican Biobank and " +
  "homogeneous panels for the Mexican-like one. The archived tables confirm it, and show that the " +
  "Brazilian-like result reversed:"));
children.push(simpleTable([2600, 1800, 1800, 1800, 1800],
  ["Δ balanced accuracy vs HGDP", "Brazilian, Aug", "Brazilian, now", "Mexican, Aug", "Mexican, now"], [
  ["+ 25 MXB", "−0.0049", "+0.0009", "+0.0028", "+0.0008"],
  ["+ 50 MXB", "−0.0136", "+0.0010", "—", "—"],
  ["Homogeneous", "−0.0059", "+0.0011", "+0.0021", "+0.0010"],
  ["PEL only", "+0.0005", "−0.0010", "−0.0003", "−0.0000"],
  ["PEL + EAS", "−0.0011", "−0.0027", "−0.0120", "−0.0019"],
]));
children.push(p("", { after: 80 }));
children.push(bullet([
  ["The pilot's “Brazilian-like prefers PEL” was +0.0005 — noise. ", { b: true }],
  ["The real pilot signal was that the Mexican Biobank panels were clearly worse for that cohort, and that " +
   "is what reversed."],
]));
children.push(bullet([
  ["Every panel effect shrank. ", { b: true }],
  ["The spread across the six Brazilian-like panels fell from 1.41 percentage points to 0.38, and the " +
   "largest deviation from baseline from −0.0136 to −0.0027."],
]));
children.push(bullet([
  ["It is not a phasing batch effect. ", { b: true }],
  ["The Mexican Biobank genomes were phased together with HGDP + 1000 Genomes in both runs, specifically " +
   "to avoid that. Two documented input changes explain it instead."],
]));
children.push(bullet([
  ["(1) The Mexican Biobank liftover discarded every palindromic SNP, for that cohort alone. ", { b: true }],
  ["Until the rebuild, the prep ran bcftools +fixref -m flip -d, which skips ambiguous A/T and C/G pairs " +
   "and drops what it skipped — the recipe for array data, applied to forward-strand whole-genome calls. " +
   "HGDP + 1000 Genomes and Almarri kept theirs. The merged panel therefore held no Mexican Biobank record " +
   "at any A/T or C/G site, part of that cohort's 61.9% whole-cohort missingness, and the merge fills a " +
   "missing record as homozygous reference. The rebuild uses flip-all, and the merge step now refuses " +
   "cohorts whose stamps record different fixref modes."],
], 1));
children.push(bullet([
  ["(2) The August HGDP + 1000 Genomes input was pre-cut at global MAF ≥ 0.005 ", { b: true }],
  ["before the per-super-population site union could see it — on chr21, 201,120 of 923,540 SNPs kept. That " +
   "removes variants common in one super-population but globally rare, which falls hardest on the smallest " +
   "super-population in the release. The rebuild starts from the unfiltered release."],
], 1));
children.push(bullet([
  ["Why the sign flips for one cohort and not the other. ", { b: true }],
  ["A distorted reference haplotype only hurts if the target does not share the distortion. The " +
   "Mexican-like cohort's donors are Mexican Biobank genomes from the same prepped panel, so reference and " +
   "target carried the same artefact and matching still worked — its ranking never moved. The " +
   "Brazilian-like cohort's donors are HGDP, with real palindromic genotypes, so the Mexican Biobank " +
   "reference haplotypes were a poor match and adding them cost accuracy."],
]));
children.push(rich([
  ["Measured, not inferred. ", { b: true }],
  ["Re-running the liftover both ways on chromosome 22 gives the size of the artefact directly. The August " +
   "recipe drops 22,927 palindromic records, and 22,860 of them \u2014 99.7% \u2014 carry a non-reference Mexican " +
   "Biobank genotype. That is 16.2% of the chromosome's records, essentially all of them informative, " +
   "filled as homozygous reference for every Mexican Biobank genome because the cohort had no record " +
   "there. The input had already had flip-all applied, so this measures what the old recipe would drop " +
   "from that set, which is the quantity of interest."],
], { after: 120 }));
children.push(rich([
  ["And the rebuilt panel is clean. ", { b: true }],
  ["Keeping palindromic sites has its own failure mode: a misread strand would no longer show up as a " +
   "missing record but as a silently mirrored allele frequency, which nothing downstream would catch. " +
   "Comparing Mexican Biobank allele frequencies against the other 395 Indigenous American genomes on " +
   "chromosome 22, palindromic sites behave exactly like the rest \u2014 correlation 0.9162 across 9,212 " +
   "palindromic sites against 0.9170 across 55,641 others, with 9.6% against 9.8% of sites falling on " +
   "opposite sides of 0.5. A mirrored cohort would show a negative correlation among the palindromic " +
   "sites and nowhere else."],
], { after: 120 }));
children.push(p(
  "Two practical conclusions. Nothing needs rerunning: the artefact was in the August panel, and all three " +
  "current cohort preparations use the recipe that keeps these sites. And the sites should be kept \u2014 A/T " +
  "and C/G variants are dropped when merging data genotyped on unknown strands, but these are " +
  "forward-strand whole-genome calls aligned to GRCh38, where the reference base orients the allele. " +
  "Dropping them would discard about one informative site in six, and dropping them from one cohort is " +
  "what caused the problem in the first place.", { after: 200 }));

children.push(new Paragraph({ children: [new PageBreak()] }));

children.push(h2("6.3 Caller and marker density"));
children.push(p(
  "RFMix has the higher Indigenous American F1 in all 22 cohort × density × panel comparisons, by +0.0012 " +
  "to +0.0612, and the higher balanced accuracy in all 22, by +0.0011 to +0.0621. The gap is narrowest " +
  "where the problem is easiest (Mexican-like, whole genome, a good panel) and widest where it is hardest " +
  "(Brazilian-like, array density, a diluted panel). FLARE is much the more panel-sensitive of the two."));
children.push(p(
  "Thinning from whole genomes to 385,602 array positions costs RFMix about 1 percentage point of " +
  "Indigenous American F1 and FLARE 2 to 3."));
children.push(rich([
  ["Caveat, and it is a real one. ", { b: true }],
  ["The two callers are not scored on the same sites. FLARE's min-mac = 50 drops reference markers whose " +
   "minor-allele count is below 50, so FLARE is scored on 15–23% of RFMix's whole-genome calls, and on " +
   "steadily more sites as the reference panel grows (212.1M calls with HGDP, n = 31, through 326.6M with " +
   "PEL + EAS, n = 587). RFMix is scored on an identical site set for every panel. Two consequences: " +
   "FLARE's panel comparison is confounded with its site set changing, and the caller comparison is " +
   "directional rather than quantitative. A common-site rescoring is queued; until it lands, do not quote " +
   "the RFMix-minus-FLARE margins.", { i: true }],
], { after: 160 }));
children.push(p(
  "One thing does favour FLARE and makes the direction safer: it was given the genetic map the simulation " +
  "drew its breakpoints from, and RFMix a different one, and RFMix still wins every cell. Runtime, which " +
  "clearly favours FLARE, is not captured in any of these tables and should be measured.", { after: 200 }));

children.push(h2("6.4 Per-ancestry accuracy, and a reporting trap"));
children.push(...img("slides/figures/fig_ancestry_by_cohort.png", 297,
  "Figure 3. Balanced accuracy against F1 per ancestry, RFMix at whole-genome density on the homogeneous " +
  "panel. The gap between the two bars is the prevalence effect."));
children.push(bullet([
  ["Every ancestry is called better in the cohort where it is more of the genome. ", { b: true }],
  ["Recall: Indigenous American 0.9440 at 14.9% against 0.9551 at 50.5%; European 0.9851 at 60.3% against " +
   "0.9761 at 44.3%; African 0.9894 at 24.8% against 0.9826 at 5.2%. The pattern holds for all three."],
]));
children.push(bullet([
  ["But precision falls much faster than the error rate rises. ", { b: true }],
  ["African precision is 0.9699 in the Brazilian-like cohort and 0.8738 in the Mexican-like one — yet the " +
   "Mexican-like run makes fewer African errors per non-African call, 0.78% against 1.02%. African ancestry " +
   "is 5% of that genome instead of 25%, so the same per-site error rate spoils a far larger share of its " +
   "African calls. Balanced accuracy, which does not move with prevalence, is 0.9874 against 0.9896: " +
   "essentially equal."],
]));
children.push(bullet([
  ["The practical consequence. ", { b: true }],
  ["A single concordance or F1 figure will make the rarest ancestry in a cohort look like a caller failure " +
   "when the caller is behaving identically. Report recall and precision separately, or a prevalence-free " +
   "summary, and never compare a single F1 across cohorts with different ancestry proportions."],
]));
children.push(...img("slides/tables/publication_table_ancestry.png", 402,
  "Table 2. Accuracy by ancestry, both callers, both densities, on the homogeneous panel. Genome shares: " +
  "Brazilian-like NAT 14.9%, EUR 60.3%, AFR 24.8%; Mexican-like NAT 50.5%, EUR 44.3%, AFR 5.2%."));

children.push(h2("6.5 Comparison with Honorato-Mauer et al. 2025"));
children.push(p(
  "That paper reports ancestry-specific accuracy as true positive rate means — TPR is recall, but a mean " +
  "over strata, not the pooled value. Scored the same way, our numbers agree with its published ranges: " +
  "Brazilian-like Indigenous American TPR is 0.9246 against its 88–94%, European 0.9846 against 96–99%, " +
  "African 0.9776 just below its 98–99%. The Mexican-like cohort sits outside those ranges in both " +
  "directions, which is expected: its models were all Brazilian-like in composition."));
children.push(...img("slides/tables/publication_table_tpr.png", 300,
  "Table 3. True positive rate in the Honorato-Mauer convention (mean over chromosome × haplotype strata) " +
  "with the pooled value beside it, and the published ranges from Honorato-Mauer J et al., Am J Hum Genet " +
  "2025;112(2):224–234 (PMID 39753130). A mean outside the published range is bold."));
children.push(rich([
  ["A metric result worth reporting in its own right. ", { b: true }],
  ["The mean over strata is biased low for a rare ancestry, and the bias tracks that ancestry's share of " +
   "the genome almost perfectly. Mean minus pooled TPR, RFMix at whole-genome density: −0.0005 at 60.3% of " +
   "the genome, −0.0009 at 50.5%, −0.0031 at 44.3%, −0.0118 at 24.8%, −0.0194 at 14.9% and −0.0633 at " +
   "5.2%, with the between-stratum SD rising from 0.021 to 0.233 across the same range. A rare ancestry " +
   "leaves many chromosome × haplotype strata holding few of its sites; those strata have noisy recall and " +
   "an unweighted mean gives them full weight."],
], { after: 120 }));
children.push(p(
  "So the two conventions are biased in the same direction for the same cohorts, by different mechanisms: " +
  "precision and F1 through the base rate, mean TPR through low-count strata. Part of the reduced " +
  "Indigenous American accuracy reported across this literature is therefore a property of how the metric " +
  "is computed in a cohort where Indigenous American ancestry is the minority, not only of the inference. " +
  "Pooled TPR and balanced accuracy are free of both effects and should be reported alongside.", { after: 200 }));

children.push(new Paragraph({ children: [new PageBreak()] }));

children.push(h1("7. Discussion"));

children.push(h2("7.1 What these results support"));
children.push(bullet([
  ["A reference panel should be representative of the target's ancestry, not merely large. ", { b: true }],
  ["This is the finding with the cleanest evidence, because size is held constant: 88 genomes across 18 " +
   "Indigenous American populations beat 86 genomes from one, in all 8 arms. Going the other way, the " +
   "587-genome panel is the worst of the six. For a methods or reference-panel paper this is the sentence " +
   "worth writing: at fixed size, breadth of population representation is what buys accuracy, and size " +
   "bought with the wrong ancestry is negative value."],
]));
children.push(bullet([
  ["A panel should not be dominated by one geographic sub-population of the ancestry being optimised. ", { b: true }],
  ["The Peruvian panel is 86 genomes of a single, strongly drifted Andean population. It performs like the " +
   "smallest panel tested despite being nearly three times its size. The homogeneous panel contains those " +
   "same Peruvians (22 of its 88) alongside 18 other populations and performs best. The problem is not PEL; " +
   "it is PEL alone."],
]));
children.push(bullet([
  ["An ancestry that is a small fraction of the genome is the one that suffers. ", { b: true }],
  ["Confirmed on recall for all three ancestries, and compounded on precision by the base-rate effect. " +
   "The ancestry a study most often cares about in a Latin American cohort — Indigenous American — is " +
   "usually the minority ancestry, which is exactly where panel choice has the most room to help."],
]));
children.push(bullet([
  ["Panel curation pays off in proportion to how little information the caller has. ", { b: true }],
  ["Negligible for RFMix on whole genomes (0.38 pp of spread), substantial at array density (1.15 pp) and " +
   "large for a more panel-sensitive caller (5.64 pp). Most real cohorts are array-genotyped, so the " +
   "array-density column is the one that should drive a recommendation."],
]));

children.push(h2("7.2 Does the Mexican Biobank panel help Mexican-like ancestry most?"));
children.push(p(
  "Partly. It is worth separating the two things that could be true: that the panel helps most when the " +
  "target's Indigenous American ancestry resembles the panel's, and that the proportional gain is largest " +
  "when that ancestry is a small share of the genome. The first is supported; the second is not."));
children.push(simpleTable([2550, 1550, 1550, 1550, 1550],
  ["Gain over HGDP baseline, RFMix", "Brazilian-like Δ recall", "rel. error red.",
   "Mexican-like Δ recall", "rel. error red."], [
  ["+ 25 MXB, whole genome", "+0.0017", "2.9%", "+0.0017", "3.6%"],
  ["+ 25 MXB, array", "+0.0032", "4.8%", "+0.0030", "5.6%"],
  ["Homogeneous, whole genome", "+0.0022", "3.8%", "+0.0019", "4.1%"],
  ["Homogeneous, array", "+0.0033", "5.0%", "+0.0039", "7.2%"],
]));
children.push(p("", { after: 80 }));
children.push(bullet([
  ["The Mexican-like cohort gains more, not less, on every normalisation. ", { b: true }],
  ["Absolute change in pooled recall is a wash; relative error reduction is higher in the Mexican-like " +
   "cohort in all four RFMix arms; and the practical payoff is three to four times larger, because the " +
   "ancestry being improved is half that genome rather than a seventh. Translated into genome corrected " +
   "per individual, the homogeneous panel recovers 1.9 Mb in the Brazilian-like cohort and 5.5 Mb in the " +
   "Mexican-like one at whole-genome density, and 2.8 against 11.3 Mb at array density."],
]));
children.push(bullet([
  ["But the design cannot say why. ", { b: true }],
  ["The Brazilian-like cohort is low Indigenous American ancestry (14.9%) simulated from HGDP donors; the " +
   "Mexican-like cohort is high (50.5%) simulated from HGDP plus Mexican Biobank donors. Ancestry fraction " +
   "and donor composition move together, so no comparison in this dataset separates “Mexican Biobank " +
   "genomes help because the target's ancestry is Mexican-like” from “they help because there is more " +
   "Indigenous American ancestry to get right”. That is the question the Mexican Biobank contribution " +
   "turns on, and it is currently unanswerable."],
]));
children.push(rich([
  ["Tested on the published convention, the gain is significant in every RFMix arm. ", { b: true }],
  ["Honorato-Mauer et al. report accuracy as a true positive rate per haplotype and compare panels with a " +
   "Wilcoxon signed-rank test over the 60 haplotypes. Scoring our data the same way, a panel that adds to " +
   "the HGDP baseline beats it in 10 of 10 RFMix arms, every one at an adjusted p below 1e-4:"],
], { after: 100 }));
children.push(simpleTable([2200, 1700, 1700, 1700, 1700],
  ["Indigenous American TPR gain over HGDP", "+ 25 MXB", "+ 50 MXB", "Homogeneous", "all p.adj"], [
  ["Brazilian-like, whole genome", "+0.0017", "+0.0021", "+0.0023", "< 1e-4"],
  ["Brazilian-like, array", "+0.0032", "+0.0044", "+0.0034", "< 1e-4"],
  ["Mexican-like, whole genome", "+0.0018", "\u2014", "+0.0019", "< 1e-8"],
  ["Mexican-like, array", "+0.0029", "\u2014", "+0.0039", "< 1e-9"],
]));
children.push(p("", { after: 80 }));
children.push(bullet([
  ["The gain is largest where information is scarcest, ", { b: true }],
  ["as the panel spread predicts: every array-density gain exceeds its whole-genome counterpart."],
]));
children.push(bullet([
  ["For FLARE it holds at whole-genome density and reverses at array density ", { b: true }],
  ["(+0.0026 and +0.0052 for + 25 MXB, against \u22120.0083 and \u22120.0046). That is the site-set confound of " +
   "\u00a76.3 \u2014 FLARE is scored on more markers as the panel grows \u2014 and the common-site rescoring is what " +
   "will say whether any of it is real."],
]));
children.push(rich([
  ["The experiment that answers it, and it is nearly free. ", { b: true }],
  ["2b_simulation_clm.sh already builds both donor tracks for any admixture model — NAT (31 HGDP) and " +
   "NATMXB (31 HGDP + 25 Mexican Biobank) — and its default is to run both. The August pilot in fact ran " +
   "both tracks off the Brazilian model. The rerun ran only one track per model, leaving two cells of a " +
   "2 × 2 empty:"],
], { after: 100 }));
children.push(simpleTable([2550, 2550, 2550],
  ["", "NAT donors (31 HGDP)", "NATMXB donors (HGDP + 25 MXB)"], [
  ["Brasa.dat — 15% Indigenous American", "run", "NOT RUN"],
  ["MexLike.dat — 50% Indigenous American", "NOT RUN", "run"],
]));
children.push(p("", { after: 80 }));
children.push(p(
  "Filling them is ADMIX_POP=Brasa GEN=12 TRACKS_TO_RUN=NATMXB and ADMIX_POP=MexLike GEN=16 " +
  "TRACKS_TO_RUN=NAT. Same models, same donor sets, same reference panels, no new data. With all four " +
  "cells the ancestry-fraction effect is read down the columns and the donor-composition effect across " +
  "the rows, and the Mexican Biobank claim becomes a main-text result with its own 2 × 2 figure rather " +
  "than an inference from two diagonal cells. The NAT_HGDPMXB_FULL panel is skipped for the Brazilian " +
  "NATMXB cell automatically, because its extra genomes would then be donors."));

children.push(h2("7.3 Implications for LAI-informed GWAS"));
children.push(bullet([
  ["Misclassification is differential by ancestry and by cohort. ", { b: true }],
  ["In the Brazilian-like cohort roughly 5.6% of true Indigenous American calls are missed and 1.9% of " +
   "Indigenous American calls are wrong; in the Mexican-like cohort the same caller and panel miss 4.5% " +
   "and get 1.3% wrong. Admixture mapping and ancestry-specific effect estimation inherit those rates, " +
   "and they differ between cohorts."],
]));
children.push(bullet([
  ["That is a source of spurious heterogeneity in cross-cohort meta-analysis. ", { b: true }],
  ["Two cohorts with different ancestry proportions have different per-ancestry error rates even with an " +
   "identical pipeline. An ancestry-specific effect estimate attenuated by 5% in one cohort and 4% in " +
   "another will not meta-analyse cleanly, and the difference is methodological, not biological."],
]));
children.push(bullet([
  ["The cohorts whose minority ancestry is rarest are the ones most exposed. ", { b: true }],
  ["African ancestry at 5% of the Mexican-like genome has 12.6% of its calls wrong, against 3.0% at 25%. " +
   "Any analysis conditioning on a low-fraction ancestry tract should expect that level of contamination " +
   "and should be powered, or filtered, accordingly."],
]));
children.push(bullet([
  ["A better panel narrows the gap, but does not close it. ", { b: true }],
  ["Moving from the HGDP baseline to the best panel buys 0.2 to 0.7 percentage points of Indigenous " +
   "American recall at whole-genome density. Useful and free, but not a substitute for modelling the " +
   "misclassification in downstream analysis."],
]));

children.push(h2("7.4 Is this publishable, and where does it belong?"));
children.push(bullet([
  ["Not as a standalone “Mexican Biobank genomes improve LAI” claim. ", { b: true }],
  ["The gain at whole-genome density is +0.08 to +0.10 percentage points of balanced accuracy for the " +
   "Mexican-like cohort. It is real and significant on 1,320 paired blocks, but it is too small to carry " +
   "a paper on its own, and a reviewer will say so."],
]));
children.push(bullet([
  ["Yes, as the reference-panel section of a broader methods paper. ", { b: true }],
  ["The size-controlled composition result, the harm from an unmatched continental group, the " +
   "density interaction and the prevalence/metric result are each a figure, and together they make a " +
   "coherent recommendation. This fits naturally alongside a Brazilian-cohort panel paper covering " +
   "phasing and imputation — the same panel-construction question asked of a different downstream task, " +
   "and worth reporting together, since a panel chosen for imputation is usually the panel that will be " +
   "used for LAI."],
]));
children.push(bullet([
  ["The August-versus-rerun contrast may be the most useful result for other groups. ", { b: true }],
  ["It is a worked example of an upstream strand-handling choice producing a plausible, publishable-looking " +
   "and entirely artefactual reference-panel effect, caught only because the pipeline was rebuilt and " +
   "re-run. Few papers report that. It needs the confirmatory tests in §8 before it can be claimed."],
]));
children.push(bullet([
  ["Two of the three conventions in common use penalise a minority ancestry for being a minority. ", { b: true }],
  ["F1 and precision through the base rate, and the mean-over-strata TPR through low-count strata (§6.5). " +
   "Both make the same cohort look worse at the same ancestry, which is one reason the field's Indigenous " +
   "American accuracy figures may read lower than the inference itself warrants. A short, concrete methods " +
   "contribution that costs a paragraph and a supplementary table."],
]));
children.push(bullet([
  ["State the prevalence result explicitly. ", { b: true }],
  ["It costs a paragraph and it is the part most likely to be useful to readers comparing accuracy numbers " +
   "across published cohorts with different admixture proportions."],
]));

children.push(h1("8. Limitations and what is still to run"));
children.push(bullet([
  ["Scored on an upper bound. ", { b: true }],
  ["Simulated haplotypes are given to the callers in true phase, the generation count is given, there is " +
   "one replicate per cohort, and array density is true genotypes subsetted to a manifest with no " +
   "genotyping error. Avadhanam and Williams (2025) put the cost of statistical phasing at 2.6–4.6%."],
]));
children.push(bullet([
  ["European and African accuracy is a best case. ", { b: true }],
  ["Those donors come from the same populations as their references (IBS, YRI). The Indigenous American " +
   "references are small and heterogeneous, which is what the panel comparison tests."],
]));
children.push(bullet([
  ["Common-site rescoring of RFMix against FLARE — queued. ", { b: true }],
  ["Required before any caller margin is quoted."],
]));
children.push(bullet([
  ["The §6.2 mechanism is measured, not queued. ", { b: true }],
  ["The planned PCA is unnecessary: re-running the liftover both ways measures the artefact directly, and " +
   "an allele-frequency check confirms the rebuilt panel handles these sites correctly."],
]));
children.push(bullet([
  ["An HGDP + PEL arm. ", { b: true }],
  ["Not yet run; separates “PEL is a poor match” from “replacing the matched populations is what hurts”."],
]));
children.push(bullet([
  ["A confusion matrix for PEL + EAS against the baseline, ", { b: true }],
  ["to show the Indigenous American → African leak directly. Needs false positives broken down by the true " +
   "class they came from, which the pooled summary does not carry."],
]));
children.push(bullet([
  ["Runtime for both callers from sacct.", { b: true }],
]));

children.push(new Paragraph({ children: [new PageBreak()] }));
children.push(h1("Supplementary"));
children.push(...img("slides/figures/fig_panel_f1.png", 250,
  "Supplementary Figure S1. As Figure 1, with F1 in place of balanced accuracy, showing that the panel " +
  "ranking does not depend on the choice of summary metric."));
children.push(p(
  "Source tables, all on branch claude/setup-shapeit5-conda-xlcdl: " +
  "results/tables/publication_table_full.tsv (every arm × ancestry with bootstrap intervals), " +
  "publication_table_panel.tsv, publication_table_ancestry.tsv, publication_table_overall.tsv, " +
  "publication_table_method.tsv and publication_table_panel_vs_baseline.tsv. The August 2026 tables are " +
  "archived in results/archive_aug2026/. Figures and captions are in slides/."));

// ------------------------------------------------------------------ document
const doc = new Document({
  styles: {
    default: {
      // lineRule must be AUTO explicitly: without it LibreOffice treats the
      // 276-twip line spacing as a fixed height and squashes every embedded
      // image to 0.19 inch.
      document: {
        run: { font: "Calibri", size: BODY },
        paragraph: { spacing: { line: 276, lineRule: LineRuleType.AUTO } },
      },
      heading1: {
        run: { font: "Calibri", size: 30, bold: true, color: NAVY },
        paragraph: { spacing: { before: 320, after: 140 }, keepNext: true },
      },
      heading2: {
        run: { font: "Calibri", size: 24, bold: true, color: TEAL },
        paragraph: { spacing: { before: 240, after: 100 }, keepNext: true },
      },
    },
  },
  numbering: {
    config: [{
      reference: "bullets",
      levels: [
        { level: 0, format: LevelFormat.BULLET, text: "•", alignment: AlignmentType.LEFT,
          style: { paragraph: { indent: { left: 360, hanging: 240 } } } },
        { level: 1, format: LevelFormat.BULLET, text: "◦", alignment: AlignmentType.LEFT,
          style: { paragraph: { indent: { left: 720, hanging: 240 } } } },
      ],
    }],
  },
  sections: [{
    properties: {
      page: {
        size: { width: 12240, height: 15840, orientation: PageOrientation.PORTRAIT },
        margin: { top: 1080, right: 1080, bottom: 1080, left: 1080 },
      },
    },
    children,
  }],
});

Packer.toBuffer(doc).then((buf) => {
  const out = path.join(REPO, "slides", "LAI_accuracy_rerun_report.docx");
  fs.writeFileSync(out, buf);
  console.log("wrote " + out);
});
