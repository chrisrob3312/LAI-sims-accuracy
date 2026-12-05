// Build the shareable Word report for the 3-way LAI accuracy rerun.
//   node slides/build_report_docx.js
// Writes slides/LAI_accuracy_rerun_report.docx, embedding the PNGs that
// slides/make_rerun_figures.py and slides/make_metrics_table.py produce.
//
// Deliberately short and bulleted: headline, objective, methods, results,
// discussion, outstanding. Only the three figures that carry an argument are
// in the main text; everything else is listed as supplementary.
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
  const out = [new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { before: 160, after: 60 },
    children: [new ImageRun({
      type: "png", data: fs.readFileSync(path.join(REPO, rel)),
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
  children: [new TextRun({ text, size: BODY, bold: !!opts.bold, italics: !!opts.italics })],
});

const rich = (parts, opts = {}) => new Paragraph({
  spacing: { after: opts.after === undefined ? 120 : opts.after },
  numbering: opts.bullet ? { reference: "bullets", level: opts.level || 0 } : undefined,
  children: parts.map(([t, o = {}]) => new TextRun({
    text: t, size: BODY, bold: !!o.b, italics: !!o.i,
  })),
});

const bullet = (parts, level = 0) => rich(parts, { bullet: true, level, after: 90 });
const h1 = (t) => new Paragraph({ text: t, heading: HeadingLevel.HEADING_1 });
const h2 = (t) => new Paragraph({ text: t, heading: HeadingLevel.HEADING_2 });

const cell = (text, { bold, bg, align, width } = {}) => new TableCell({
  width: { size: width, type: WidthType.DXA },
  shading: bg ? { type: ShadingType.CLEAR, fill: bg, color: "auto" } : undefined,
  margins: { top: 60, bottom: 60, left: 90, right: 90 },
  children: [new Paragraph({
    alignment: align === "c" ? AlignmentType.CENTER : AlignmentType.LEFT,
    children: [new TextRun({
      text, size: 19, bold: !!bold,
      color: (bg === NAVY || bg === TEAL || bg === ORANGE) ? "FFFFFF" : undefined,
    })],
  })],
});

const table = (widths, header, rows) => new Table({
  columnWidths: widths,
  width: { size: widths.reduce((a, b) => a + b, 0), type: WidthType.DXA },
  rows: [
    new TableRow({
      tableHeader: true,
      children: header.map((t, i) =>
        cell(t, { bold: true, bg: NAVY, width: widths[i], align: i ? "c" : "l" })),
    }),
    ...rows.map((r, ri) => new TableRow({
      children: r.map((t, i) => cell(t, {
        width: widths[i], align: i ? "c" : "l", bg: ri % 2 ? "F2F6F9" : undefined,
      })),
    })),
  ],
});

const children = [];

// ----------------------------------------------------------------- title
children.push(new Paragraph({
  spacing: { after: 80 },
  children: [new TextRun({
    text: "Reference-panel composition drives local ancestry inference accuracy",
    size: 34, bold: true, color: NAVY,
  })],
}));
children.push(new Paragraph({
  spacing: { after: 60 },
  children: [new TextRun({
    text: "Two simulated admixed cohorts, six Indigenous American reference panels, two callers, two marker densities",
    size: 23, color: TEAL,
  })],
}));
children.push(new Paragraph({
  spacing: { after: 240 },
  border: { bottom: { style: BorderStyle.SINGLE, size: 6, color: "C9D6E0", space: 6 } },
  children: [new TextRun({
    text: "Atkinson Lab, Baylor College of Medicine  ·  internal results summary  ·  4 December 2026",
    size: 18, italics: true, color: GREY,
  })],
}));

// ------------------------------------------------------- key takeaways
children.push(h1("Key takeaways"));
children.push(bullet([
  ["What a panel is made of matters more than how big it is. ", { b: true }],
  ["At effectively matched size, 88 Indigenous American genomes drawn from 18 populations beat 86 drawn " +
   "from one, in all 8 cohort × caller × density arms. The largest panel tested — 587 genomes, of which " +
   "only 86 are Indigenous American — is the worst in 7 of 8. The pattern holds whether the target " +
   "ancestry is a seventh of the genome or half of it."],
]));
children.push(bullet([
  ["Every panel we added beats the standard HGDP reference. ", { b: true }],
  ["Both cohorts, both marker densities, eight comparisons, all adjusted p < 1e-4 — scored and tested on " +
   "the published benchmark's own unit so the numbers sit beside it without a unit mismatch."],
]));
children.push(bullet([
  ["The gain arrives early and then saturates. ", { b: true }],
  ["Most of it is bought by the first 25 Mexican Biobank genomes; the later additions add little on " +
   "whole-genome data. Where they keep earning is array density."],
]));
children.push(bullet([
  ["An Indigenous American miscall is a European call. ", { b: true }],
  ["Counted directly from truth-by-call pairs, European miscalls outnumber African ones 6- to 8-fold in " +
   "all 22 scored arms, and every panel effect — gain or loss — is almost entirely an " +
   "Indigenous-American-to-European exchange, with the African rate nearly flat."],
]));
children.push(bullet([
  ["The published benchmark found no panel effect because it used one chromosome. ", { b: true }],
  ["Its nine panel comparisons are all non-significant on chromosome 1; run identically over 22 autosomes, " +
   "27 of 36 are significant. A refinement of a published recommendation, not a contradiction of it."],
]));
children.push(bullet([
  ["RFMix beats FLARE everywhere, and it is not a marker-set artefact. ", { b: true }],
  ["Ahead in 22 of 22 comparisons on each caller's own markers, and 22 of 22 again once both are cut to " +
   "the markers they share, with no margin moving by more than 0.0004."],
]));
children.push(bullet([
  ["The effect is consistent, not large. ", { b: true }],
  ["Haplotype-to-haplotype spread runs 0.92–0.99 while the shift between panels is around 0.001. The " +
   "paired tests are highly significant because the comparison is within haplotype; the absolute gain is " +
   "0.1–0.2 percentage points of balanced accuracy at whole-genome density, 0.1–0.4 on arrays."],
]));

// ------------------------------------------------------------ objective
children.push(h1("Objective"));
children.push(bullet([["Establish which Indigenous American reference panel gives the most accurate local " +
  "ancestry inference for admixed Latin American cohorts, and whether the answer depends on how much of " +
  "the genome that ancestry occupies."]]));
children.push(bullet([["Test specifically whether panel size or panel composition is the operative " +
  "variable, since the two are confounded in most published comparisons."]]));
children.push(bullet([["Quantify what the 50 Mexican Biobank genomes buy, as a reference resource for " +
  "cohorts whose Indigenous American ancestry is Mesoamerican rather than Andean."]]));
children.push(bullet([["Do all of it on the measurement convention of the existing benchmark " +
  "(Honorato-Mauer et al. 2025), so the results extend that work rather than sitting beside it " +
  "incomparably."]]));

// -------------------------------------------------------------- methods
children.push(h1("Methods"));
children.push(p("Simulated cohorts", { bold: true, after: 60 }));
children.push(bullet([["Two three-way admixed cohorts simulated with admix-simu from jointly phased whole " +
  "genomes, 30 individuals (60 haplotypes) each, all 22 autosomes."]]));
children.push(bullet([["Brazilian-like: 15% Indigenous American / 60% European / 25% African at the " +
  "admixture pulse, 12 generations. Measured shares of scored calls: 14.9 / 60.3 / 24.8%."]], 1));
children.push(bullet([["Mexican-like: 50 / 45 / 5%, 16 generations. Measured: 50.5 / 44.3 / 5.2%."]], 1));
children.push(bullet([["Donors are disjoint from every reference panel, and no donor has a first-degree " +
  "relative (KING ≥ 0.177) in any panel. The simulation aborts if either check fails."]]));
children.push(bullet([["Truth is read per site and per haplotype from the recorded breakpoints. " +
  "Haplotypes go to the callers in true phase."]]));

children.push(p("Reference panels", { bold: true, after: 60 }));
children.push(bullet([["Every panel shares the same European (74 1000 Genomes IBS) and African " +
  "(72 1000 Genomes YRI) reference. They differ only in the Indigenous American component."]]));
children.push(table(
  [2100, 900, 1000, 1100, 3760],
  ["Indigenous American component", "n", "populations", "regions", "note"],
  [
    ["HGDP (baseline)", "31", "5", "4", "the reference in common use"],
    ["+ 25 MXB", "56", "11", "6", "HGDP plus half the Mexican Biobank genomes"],
    ["+ 50 MXB", "81", "11", "6", "Brazilian-like only — see limitations"],
    ["Homogeneous", "88", "18", "7", "Q ≥ 0.94 at K = 5, 25 of them MXB"],
    ["PEL only", "86", "1", "1", "replaces HGDP, does not add to it"],
    ["PEL + EAS", "587", "1", "1", "86 Indigenous American, 501 East Asian"],
  ]));
children.push(p("Populations are counted after merging labels that name the same population across projects " +
  "(HGDP “Maya”, MXB “Maya” and SGDP “Mayan” are one population). Across all six panels: 685 distinct " +
  "samples — 594 from 1000 Genomes, 50 Mexican Biobank, 27 HGDP, 14 SGDP.",
  { italics: true, after: 160 }));

children.push(p("Inference and scoring", { bold: true, after: 60 }));
children.push(bullet([["RFMix v1.5.4 (TrioPhased, 0.2 cM windows, 2 EM iterations, generations fixed at " +
  "the simulated value) and FLARE, on the same grid: every panel × chromosome × density × cohort."]]));
children.push(bullet([["Two marker densities: all shared sites (whole genome) and an Illumina GSA manifest " +
  "of 385,602 autosomal positions. Array genotypes are the true ones subset to the manifest."]]));
children.push(bullet([["Primary metric is the true-positive rate on the published benchmark's unit: one " +
  "value per haplotype pooled across chromosomes, n = 60 per arm, paired Wilcoxon against the HGDP panel, " +
  "Benjamini–Hochberg adjusted, with a 95% percentile bootstrap interval on the paired difference."]]));
children.push(bullet([["Balanced accuracy, (recall + specificity) / 2, is reported alongside it. A " +
  "true-positive rate cannot see false positives, which for an ancestry covering a seventh of one genome " +
  "and half the other is the error that matters; balanced accuracy is also prevalence-free, so the two " +
  "cohorts are directly comparable."]]));
children.push(bullet([["Error direction is counted from truth-by-call pairs rather than inferred from " +
  "pooled totals, which cannot attribute a false positive to the true class it came from."]]));

// ---------------------------------------------------------- key results
children.push(h1("Key results"));

children.push(h2("1. Composition beats size"));
children.push(...img("slides/figures/fig_composition_vs_size.png", 441,
  "Figure 1. Panel composition (left, coloured by geographic region with shades separating populations " +
  "within a region) against the change in Indigenous American true-positive rate versus the HGDP panel, " +
  "one subplot per cohort. Our panels in build order above the published benchmark's. The two blocks use " +
  "separate x scales, marked on the axes. Bars carry a 95% bootstrap interval; stars are BH-adjusted."));
children.push(bullet([
  ["Every panel we added beats HGDP in both cohorts at both densities — 8 comparisons, all p.adj < 1e-4."],
]));
children.push(bullet([
  ["Size held, composition varied. ", { b: true }],
  ["PEL only (86 genomes, 1 population) against the homogeneous panel (88 genomes, 18 populations): " +
   "+0.45 and +0.69 percentage points of Indigenous American TPR for the Brazilian-like cohort at " +
   "whole-genome and array density, +0.26 and +0.34 for the Mexican-like cohort. All four p.adj ≤ 8.7e-09."],
]));
children.push(bullet([
  ["Size up, breadth lost. ", { b: true }],
  ["HGDP (31) to PEL only (86) nearly triples the panel and accuracy falls. PEL + EAS is 19× the size of " +
   "HGDP and is the worst panel tested: −0.52 pp at whole-genome density, −1.68 on arrays."],
]));
children.push(bullet([
  ["The gain saturates. ", { b: true }],
  ["+25 MXB, +50 MXB and the homogeneous panel sit within 0.06 pp of one another on whole-genome data. " +
   "The array arm is where the later additions still earn their keep."],
]));

children.push(h2("2. Improvement in balanced accuracy"));
children.push(...img("slides/tables/publication_table_balacc.png", 413,
  "Table 1. Indigenous American balanced accuracy per panel and cohort, at both densities, with the " +
  "change against HGDP. Paired Wilcoxon on the same haplotypes, BH-adjusted, with a 95% percentile " +
  "bootstrap interval on the paired difference. Bold marks an improvement whose interval excludes zero. " +
  "RFMix; the FLARE equivalent is supplementary and carries a marker-set caveat."));
children.push(bullet([["Gains of +0.08 to +0.21 percentage points, every interval clear of zero. PEL only " +
  "is at or below baseline; PEL + EAS is below it everywhere, to −0.97 pp on arrays."]]));
children.push(bullet([["The same ordering as the true-positive rate, so the conclusion is not an artefact " +
  "of which metric was chosen."]]));

children.push(h2("3. Where the wrong calls go"));
children.push(...img("slides/figures/fig_error_modes.png", 423,
  "Figure 2. Where true Indigenous American sites get called, counted from truth-by-call pairs over the " +
  "60 haplotypes and 22 autosomes. Numbers above the bars are the total miscall rate; a red n/22 marks an " +
  "arm scored on fewer than 22 chromosomes. RFMix."));
children.push(bullet([["European miscalls outnumber African ones 6.0 to 8.4 to one in all 22 scored arms."]]));
children.push(bullet([["Every panel effect is an Indigenous-American-to-European exchange. The homogeneous " +
  "panel's +0.22 pp over HGDP for the Brazilian-like cohort is −0.21 pp European and −0.02 pp African; " +
  "for the Mexican-like cohort the +0.19 pp is −0.20 pp European and +0.01 pp African."]]));
children.push(bullet([["This reverses an earlier reading of ours that had inferred the opposite from " +
  "pooled counts, and it agrees with the published benchmark, which reports the same direction."]]));

children.push(h2("4. Caller and marker density"));
children.push(...img("slides/figures/fig_panel_balacc.png", 250,
  "Figure 3. Indigenous American balanced accuracy by panel, caller and density, one subplot per cohort."));
children.push(bullet([["RFMix is ahead of FLARE in 22 of 22 comparisons, by +0.0012 to +0.0612 of F1, and " +
  "the ranking survives rescoring both callers on their shared markers."]]));
children.push(bullet([["Thinning to array density costs RFMix about 1 percentage point of Indigenous " +
  "American F1 and FLARE 1.7–2.7."]]));
children.push(table(
  [2600, 1500, 1500, 1800],
  ["Indigenous American F1, homogeneous panel", "whole genome", "GSA array", "cost of thinning"],
  [
    ["Brazilian-like, RFMix", "0.9623", "0.9503", "−0.0120"],
    ["Brazilian-like, FLARE", "0.9577", "0.9303", "−0.0274"],
    ["Mexican-like, RFMix", "0.9706", "0.9610", "−0.0097"],
    ["Mexican-like, FLARE", "0.9694", "0.9524", "−0.0170"],
  ]));
children.push(bullet([["Panel choice matters most where information is scarce: across the six panels the " +
  "spread at array density is several times the whole-genome spread, for both callers."]]));

children.push(h2("5. Which ancestry looks worst depends on the metric"));
children.push(bullet([["Indigenous American is the hardest ancestry on recall in both cohorts — 0.9440 " +
  "and 0.9551, against 0.976–0.989 for European and African."]]));
children.push(bullet([["African precision falls to 0.874 in the Mexican-like cohort, and it is a base-rate " +
  "effect rather than a defect. That run makes fewer African errors per opportunity (0.76% of non-African " +
  "calls against 0.99%) yet scores 9 points lower on precision, because the true African class it is " +
  "measured against is a fifth the size."]]));
children.push(bullet([["Report recall and precision together for any cohort with unbalanced ancestry " +
  "proportions. Concordance or TPR alone hides this, and the ancestry that looks worst changes with the " +
  "cohort."]]));

// ----------------------------------------------------------- discussion
children.push(new Paragraph({ children: [new PageBreak()] }));
children.push(h1("Discussion points"));
children.push(bullet([
  ["Choose a reference for match, not for size. ", { b: true }],
  ["This is the result that would change someone's analysis. Bolting 501 East Asian genomes onto an " +
   "Indigenous American reference costs up to 1.7 percentage points of true-positive rate; a panel a " +
   "third the size but drawn from the right populations beats it comfortably."],
]));
children.push(bullet([
  ["It supports and sharpens the published recommendation. ", { b: true }],
  ["Honorato-Mauer et al. conclude that a well-matched panel is accurate even at smaller sample size. " +
   "They could not show a panel effect because chromosome 1 lacked the power; over 22 autosomes it is " +
   "there, and it points the same way."],
]));
children.push(bullet([
  ["Underrepresented reference populations are the limiting resource. ", { b: true }],
  ["Fifty Mexican Biobank genomes measurably improve inference for both an Andean-leaning and a " +
   "Mesoamerican-leaning cohort. The argument for sequencing underrepresented populations is not only " +
   "equity; it is measurable accuracy in cohorts already being analysed."],
]));
children.push(bullet([
  ["The error is directional, and that matters downstream. ", { b: true }],
  ["Indigenous American tracts are lost to European calls, not African ones. In an admixture-mapping or " +
   "ancestry-stratified GWAS this biases toward overstating European local ancestry at precisely the " +
   "loci where Indigenous American ancestry is hardest to call."],
]));
children.push(bullet([
  ["Panel choice is an array-data decision. ", { b: true }],
  ["At whole-genome density RFMix is near its ceiling with the standard HGDP panel and the panel is a " +
   "second-order lever. Most cohorts have array data, where the spread across panels is several times " +
   "larger."],
]));
children.push(bullet([
  ["Caller choice outranks panel choice. ", { b: true }],
  ["Moving from RFMix to FLARE costs more Indigenous American F1 than any panel change within RFMix " +
   "gains. For a cohort paper choosing a pipeline, the caller is the first-order decision."],
]));
children.push(bullet([
  ["Be honest about the size of the effect. ", { b: true }],
  ["These are tenths of a percentage point, highly consistent rather than large. The right claim is that " +
   "composition reliably beats size, not that it transforms accuracy."],
]));

// ---------------------------------------------------------- limitations
children.push(h1("Limitations"));
children.push(bullet([["True phase. ", { b: true }], ["Simulated haplotypes are given to the callers in " +
  "true phase. Phase-based methods lose accuracy on statistically phased real data — Avadhanam and " +
  "Williams (2025) report 2.6–4.6%. Read these accuracies as an upper bound."]]));
children.push(bullet([["One replicate per cohort. ", { b: true }], ["All blocks share one donor pool, so " +
  "the bootstrap does not capture donor-sampling variance."]]));
children.push(bullet([["The +50 MXB panel cannot be run for the Mexican-like cohort. ", { b: true }],
  ["The 50 Mexican Biobank genomes split 25 into the reference and 25 held out as donors; that panel puts " +
   "all 50 in the reference, so all 25 of that cohort's MXB donors would sit inside the panel under test " +
   "(0 of 31 for the Brazilian-like cohort, which is why its arm runs). This is structural, not pending."]]));
children.push(bullet([["The size-matched contrast is confounded on two axes. ", { b: true }],
  ["The homogeneous panel differs from the Peruvian panel in breadth (18 vs 1 population) and in ancestry " +
   "homogeneity (Q ≥ 0.94 filtered vs unfiltered), so it bounds their combined effect. HGDP vs PEL is the " +
   "cleaner comparison — a third the size and still ahead — and points the same way."]]));
children.push(bullet([["FLARE cannot be compared across panels. ", { b: true }],
  ["Its min-mac=50 filter admits more markers as the reference grows (212M with HGDP, 327M with " +
   "PEL + EAS), so its across-panel differences are confounded with marker count. The RFMix panel results " +
   "are unaffected: RFMix uses an identical marker set for every panel. The caller comparison has been " +
   "settled on shared markers; the FLARE-across-panels comparison has not."]]));
children.push(bullet([["Ideal array data. ", { b: true }], ["Array density is true genotypes subset to a " +
  "manifest, with no genotyping error or missingness."]]));
children.push(bullet([["Known generation count. ", { b: true }], ["Both callers are given the true number " +
  "of generations; FLARE re-estimates from it."]]));
children.push(bullet([["Geographic grouping is not measured affinity. ", { b: true }], ["The regions in " +
  "Figure 1 are geographic and linguistic groupings recorded in reference_ids/population_regions.tsv. No " +
  "clustering was run to produce them, and PEL and MXL are cohort samples rather than community samples."]]));

// -------------------------------------------------------- supplementary
children.push(new Paragraph({ children: [new PageBreak()] }));
children.push(h1("Supplementary material"));
children.push(p("All on branch claude/setup-shapeit5-conda-xlcdl, each figure as PNG and as SVG with " +
  "live text. Captions and caveats are in slides/figure_captions.md.", { italics: true, after: 160 }));

children.push(h2("Supplementary figures"));
children.push(bullet([["S1 · fig_panel_boxplot_tpr, fig_panel_boxplot_balacc. ", { b: true }],
  ["The panel comparison drawn as distributions over the 60 haplotypes, in the published figure 2A's " +
   "layout. Shows that haplotype spread dwarfs the between-panel shift — the gains are consistent, not " +
   "large — which is why the main figure plots paired differences."]]));
children.push(bullet([["S2 · fig_panel_f1. ", { b: true }], ["Figure 3 repeated on F1, to show the " +
  "ranking does not depend on the metric."]]));
children.push(bullet([["S3 · fig_ancestry_by_cohort. ", { b: true }], ["Balanced accuracy against F1 per " +
  "ancestry. The gap between the bars is the prevalence effect of result 5."]]));
children.push(bullet([["S4 · fig_error_modes_flare. ", { b: true }], ["Figure 2 for FLARE, to be read " +
  "with the marker-set caveat."]]));

children.push(h2("Supplementary tables"));
children.push(bullet([["S1 · publication_table_panel. ", { b: true }], ["Six panels × two callers × two " +
  "densities × two cohorts, with recall, precision, F1, balanced accuracy and one-vs-rest per-site " +
  "accuracy."]]));
children.push(bullet([["S2 · publication_table_ancestry. ", { b: true }], ["The same five metrics for all " +
  "three ancestries in every arm."]]));
children.push(bullet([["S3 · publication_table_balacc_flare. ", { b: true }], ["Table 1 for FLARE."]]));
children.push(bullet([["S4 · publication_table_full. ", { b: true }], ["Every arm × ancestry with " +
  "block-bootstrap intervals on recall, precision and F1."]]));
children.push(bullet([["S5 · confusion_summary.tsv. ", { b: true }], ["Directed error modes per cohort, " +
  "caller, density and panel, with the number of chromosomes contributing to each row."]]));
children.push(bullet([["S6 · panel_samples.tsv, panel_composition_populations.tsv. ", { b: true }],
  ["All 685 sample identifiers with archive, population, region and panel membership, and the same " +
   "aggregated per population."]]));

children.push(h2("Minor findings"));
children.push(bullet([["No panel here is single-archive. ", { b: true }], ["Four SGDP genomes " +
  "(LP6005441-DNA_*, Simons sequencing of Pima, Colombian, Karitiana and Surui individuals) sit in every " +
  "HGDP-derived panel, including the one named after HGDP. SGDP also supplies most of the homogeneous " +
  "panel's Oaxacan diversity and all of its Quechua and Chane."]]));
children.push(bullet([["European accuracy is untouched by the Indigenous American panel. ", { b: true }],
  ["Every difference is within ±0.25 pp and most are not significant after correction — the comparison " +
   "is testing what it is meant to test."]]));
children.push(bullet([["African recall rises under PEL + EAS. ", { b: true }], ["It is the panel that " +
  "raises African recall most of any. That is a fact about the African row of the matrix and says nothing " +
  "about where Indigenous American losses go, which is the mistake we made before counting them."]]));
children.push(bullet([["Reproducibility. ", { b: true }], ["python3 scripts/verify-report-numbers.py " +
  "recomputes 43 headline numbers from the raw per-haplotype counts in results/accuracy_long/ — not from " +
  "the derived tables — and prints the claim, the source file and PASS or FAIL for each. All 43 pass. " +
  "results/README.md maps questions to files."]]));

children.push(h2("Outstanding"));
children.push(bullet([["The 2 × 2 donor/panel fill-in is still running, which will add two cells and " +
  "shift some numbers in results 1 and 2."]]));
children.push(bullet([["The Mexican-like confusion job needs re-running to recover NAT_PEL chromosome 16, " +
  "dropped when a concurrent simulation rewrote the shared truth position file mid-read. Nothing is " +
  "damaged; that arm is 21 of 22 chromosomes."]]));
children.push(bullet([["A FLARE-across-panels comparison on a fixed marker set, which is the one thing " +
  "that would make FLARE's panel rows interpretable."]]));
children.push(bullet([["An HGDP + PEL arm, to separate “add Peruvians to HGDP” from “replace HGDP " +
  "with Peruvians”. Only the replacement has been run."]]));
children.push(bullet([["Runtime. FLARE finished its cells in far less wall time than RFMix, which is a " +
  "real argument for FLARE that none of these figures captures."]]));
const doc = new Document({
  styles: {
    default: {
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
