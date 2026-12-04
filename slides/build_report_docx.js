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

// ------------------------------------------------------------- headline
children.push(h1("Headline"));
children.push(bullet([
  ["A representative panel beats a larger one. ", { b: true }],
  ["At matched size, 88 Indigenous American genomes spread across 18 populations beat 86 from a single " +
   "population in all 8 cohort × caller × density arms. The largest panel tested, 587 genomes diluted with " +
   "East Asians, is the worst in 7 of 8."],
]));
children.push(bullet([
  ["Adding Mexican Biobank genomes helps, significantly, in every RFMix arm. ", { b: true }],
  ["Scored and tested exactly as the published benchmark does: 10 of 10, every one at an adjusted p below 1e-4."],
]));
children.push(bullet([
  ["That benchmark found no panel effect because it used one chromosome. ", { b: true }],
  ["Its three panel comparisons are all non-significant on chromosome 1; run identically over 22 autosomes, " +
   "27 of 36 are significant. A refinement of a published recommendation, not a contradiction of it."],
]));
children.push(bullet([
  ["Panel choice matters most where information is scarce. ", { b: true }],
  ["Every array-density gain exceeds its whole-genome counterpart, and the spread across panels runs from " +
   "0.38 percentage points (RFMix, whole genome) to 5.64 (FLARE, array)."],
]));
children.push(bullet([
  ["How the panel was built can manufacture a panel effect. ", { b: true }],
  ["A strand-handling choice in one cohort's liftover reversed the August pilot's conclusion. Measured, " +
   "fixed, and verified."],
]));
children.push(bullet([
  ["Two conventions in common use penalise a minority ancestry for being a minority, ", { b: true }],
  ["which is worth a paragraph in any paper comparing accuracy across cohorts."],
]));

// ------------------------------------------------------------ objective
children.push(h1("1. Objective"));
children.push(bullet([["Which Indigenous American reference panel should an admixed Latin American cohort " +
  "use for local ancestry inference, and does the answer depend on the cohort's own ancestry composition?"]]));
children.push(bullet([["Specifically: do Mexican Biobank genomes improve inference, and for which cohorts?"]]));
children.push(bullet([["Does the answer survive a change of caller, of marker density, or of the metric used " +
  "to score it?"]]));
children.push(bullet([["Local ancestry truth is not knowable in a real cohort, so the question can only be " +
  "answered in simulation. We simulate two cohorts calibrated to contrasting Latin American admixture " +
  "profiles and score every call against the mosaic it came from."]]));

// -------------------------------------------------------------- methods
children.push(h1("2. Methods"));
children.push(h2("Reference data"));
children.push(bullet([["4,557 genomes on GRCh38 from four sources: the harmonized HGDP + 1000 Genomes " +
  "release (Koenig et al. 2024), 50 Mexican Biobank genomes, 279 Simons Genome Diversity Project genomes, " +
  "and 137 Middle Eastern genomes (Almarri et al.). Biallelic SNVs only."]]));
children.push(bullet([["All 4,557 phased together with SHAPEIT5 phase_common in 594 chunks of 8 cM, then " +
  "ligated. Duplicates removed with KING-robust."]]));
children.push(h2("Simulated cohorts"));
children.push(table([2500, 3400, 3400], ["", "Brazilian-like", "Mexican-like"], [
  ["Ancestry at the pulse (NAT / EUR / AFR)", "0.15 / 0.60 / 0.25", "0.50 / 0.45 / 0.05"],
  ["Measured share of scored calls", "14.9% / 60.3% / 24.8%", "50.5% / 44.3% / 5.2%"],
  ["Generations since admixture", "12", "16"],
  ["Individuals (haplotypes)", "30 (60)", "30 (60)"],
  ["Indigenous American donors", "31 HGDP", "the same 31 + 25 MXB"],
]));
children.push(p("", { after: 80 }));
children.push(bullet([["Donors are excluded from every reference panel, and the simulation aborts if any " +
  "donor has a first-degree relative (KING ≥ 0.177) in one. Haplotypes reach the callers in true phase."]]));
children.push(h2("Reference panels"));
children.push(bullet([["All six share the same European (74 1000 Genomes IBS) and African (72 YRI) " +
  "reference; only the Indigenous American component differs."]]));
children.push(bullet([["Four ", {}], ["add to", { b: true }],
  [" the 31 HGDP genomes: + 25 MXB (n = 56), + 50 MXB (n = 81, Brazilian-like only), and the " +
   "homogeneity-filtered panel (n = 88, 18 populations, Q ≥ 0.94 at K = 5)."]]));
children.push(bullet([["Two ", {}], ["replace", { b: true }],
  [" them, reproducing the published benchmark's design: 1000 Genomes Peruvians alone (n = 86) and " +
   "Peruvians + 501 East Asians (n = 587)."]]));
children.push(h2("Inference and scoring"));
children.push(bullet([["RFMix v1.5.4 (TrioPhased; -e 2, -w 0.2, -n 5, -G at the simulated generation) and " +
  "FLARE on the same grid: 2 cohorts × 2 callers × 2 densities × 5 or 6 panels × 22 autosomes = 968 runs, " +
  "all scored."]]));
children.push(bullet([["Array density is an Illumina GSA list of 385,602 positions applied to both the " +
  "simulated and the reference haplotypes, with true genotypes and no simulated genotyping error."]]));
children.push(bullet([["Per ancestry: recall (= TPR), precision, F1 and balanced accuracy. Every call " +
  "belongs to exactly one of three ancestries, so true negatives follow and balanced accuracy is " +
  "available; unlike precision and F1 it does not move with how much of the genome an ancestry is."]]));
children.push(bullet([["Two inference frameworks, both reported: a block bootstrap and paired Wilcoxon over " +
  "the ~1,320 (chromosome × haplotype) blocks, and — for comparability with the published benchmark — one " +
  "TPR per haplotype pooled across chromosomes, n = 60, Wilcoxon with Benjamini-Hochberg."]]));

children.push(new Paragraph({ children: [new PageBreak()] }));

// -------------------------------------------------------------- results
children.push(h1("3. Results"));

children.push(h2("3.1 The pipeline reproduces the published benchmark"));
children.push(bullet([["Scored on its unit, its model (15/60/25, 12 generations, all autosomes) and its " +
  "baseline panel, all six RFMix values land within 0.007 of Honorato-Mauer et al. 2025 Table 1, standard " +
  "deviations included — a different panel build, phasing run and pipeline reaching the same answer."]]));
children.push(table([2400, 1500, 1500, 1500, 1500],
  ["TPR (SD), n = 60 haplotypes", "ours, WGS", "theirs, WGS", "ours, array", "theirs, array"], [
  ["Indigenous American", "0.9415 (0.031)", "0.935 (0.025)", "0.9323 (0.032)", "0.938 (0.029)"],
  ["European", "0.9854 (0.004)", "0.983 (0.005)", "0.9755 (0.007)", "0.977 (0.008)"],
  ["African", "0.9876 (0.004)", "0.989 (0.004)", "0.9793 (0.007)", "0.982 (0.004)"],
]));
children.push(p("", { after: 160 }));

children.push(h2("3.2 Composition beats size"));
children.push(...img("slides/figures/fig_panel_balacc.png", 250,
  "Figure 1. Indigenous American balanced accuracy by reference panel. One group per panel, one bar per " +
  "caller × density, one subplot per cohort. The rule separates panels that keep the HGDP genomes from " +
  "those that replace them. Y axis cut at 0.88. F1 ranks the panels identically (Figure S1)."));
children.push(bullet([
  ["At matched size, breadth wins. ", { b: true }],
  ["The homogeneity-filtered panel (88 genomes, 18 populations) beats the single-population Peruvian panel " +
   "(86) in all 8 arms and is the single best panel in 5. A panel that adds to HGDP is best in 7 of 8."],
]));
children.push(bullet([
  ["The largest panel is the worst. ", { b: true }],
  ["Peruvians + East Asians (587) is last in 7 of 8 arms, costing 0.3 to 5.6 percentage points. Reference " +
   "size without ancestry match is actively harmful, not merely unhelpful."],
]));
children.push(bullet([
  ["European accuracy is untouched ", { b: true }],
  ["by the Indigenous American panel (every difference within ±0.25 pp), confirming the comparison isolates " +
   "what it should."],
]));

children.push(h2("3.3 Mexican Biobank genomes improve inference, on the published test"));
children.push(bullet([["Indigenous American TPR gain over the HGDP baseline, scored and tested exactly as " +
  "the published benchmark does. All ten RFMix comparisons are significant."]]));
children.push(table([2300, 1600, 1600, 1600, 1600],
  ["TPR gain over HGDP, RFMix", "+ 25 MXB", "+ 50 MXB", "Homogeneous", "all p.adj"], [
  ["Brazilian-like, whole genome", "+0.0017", "+0.0021", "+0.0023", "< 1e-4"],
  ["Brazilian-like, array", "+0.0032", "+0.0044", "+0.0034", "< 1e-4"],
  ["Mexican-like, whole genome", "+0.0018", "—", "+0.0019", "< 1e-8"],
  ["Mexican-like, array", "+0.0029", "—", "+0.0039", "< 1e-9"],
]));
children.push(p("", { after: 80 }));
children.push(bullet([
  ["Every array-density gain exceeds its whole-genome counterpart, ", { b: true }],
  ["which is what the panel spread predicts: curation pays off where the caller has least information."],
]));
children.push(bullet([
  ["For FLARE it holds at whole-genome density and reverses at array density. ", { b: true }],
  ["That is the site-set confound in §3.5; the common-site rescoring will settle whether any of it is real."],
]));

children.push(h2("3.4 The published null result was coverage, not absence"));
children.push(bullet([["Honorato-Mauer et al. report all nine of their reference-panel comparisons as " +
  "non-significant and conclude that panel choice affects runtime but not accuracy. Those tests use " +
  "chromosome 1."]]));
children.push(bullet([["Running the same three panel pairs, on the same unit, with the same test and " +
  "correction, over all 22 autosomes: ", {}], ["27 of 36 are significant.", { b: true }]]));
children.push(bullet([["For Indigenous American ancestry, Peruvians + East Asians is worse than baseline in " +
  "all four arms (−0.0032 to −0.0168, every one p.adj < 1e-6) and Peruvians alone in three of four."]]));

children.push(new Paragraph({ children: [new PageBreak()] }));

children.push(h2("3.5 Caller and marker density"));
children.push(bullet([["RFMix has the higher Indigenous American F1 in all 22 cohort × density × panel " +
  "comparisons (+0.0012 to +0.0612) and the higher balanced accuracy in all 22. FLARE is much the more " +
  "panel-sensitive of the two."]]));
children.push(bullet([["Thinning to array density costs RFMix about 1 percentage point of Indigenous " +
  "American F1 and FLARE 2 to 3."]]));
children.push(bullet([
  ["Caveat, and it is material. ", { b: true }],
  ["The two callers are not scored on the same sites. FLARE's min-mac = 50 drops reference markers below a " +
   "minor-allele count of 50, so FLARE is scored on 15–23% of RFMix's whole-genome calls, and on more sites " +
   "as the panel grows (212.1M with HGDP, 326.6M with Peruvians + East Asians, against RFMix's constant " +
   "1,402,127,100). FLARE's panel comparison is therefore confounded and the caller margins are directional " +
   "only. A common-site rescoring is complete and will be folded in."],
]));
children.push(bullet([["One thing favours FLARE and makes the direction safer: it was given the genetic map " +
  "the simulation drew its breakpoints from and RFMix a different one, and RFMix still wins every cell."]]));

children.push(h2("3.6 Metric choice changes which ancestry looks worst"));
children.push(...img("slides/figures/fig_ancestry_by_cohort.png", 297,
  "Figure 2. Balanced accuracy against F1 per ancestry, RFMix at whole-genome density on the homogeneous " +
  "panel. The gap between the two bars is the prevalence effect."));
children.push(bullet([["Every ancestry is called better in the cohort where it is more of the genome: " +
  "Indigenous American recall is 0.9440 at 14.9% and 0.9551 at 50.5%, and the pattern holds for European " +
  "and African too."]]));
children.push(bullet([
  ["But precision falls far faster than the error rate rises. ", { b: true }],
  ["African precision is 0.9699 in the Brazilian-like cohort and 0.8738 in the Mexican-like one — yet the " +
   "Mexican-like run makes fewer African errors per non-African call, 0.78% against 1.02%. Balanced " +
   "accuracy, which does not move with prevalence, is 0.9874 against 0.9896: essentially equal."],
]));
children.push(bullet([
  ["The published convention has the same bias by a different route. ", { b: true }],
  ["A mean over (chromosome × haplotype) strata is dragged down by the many low-count strata a rare " +
   "ancestry leaves. Mean minus pooled TPR tracks the ancestry's share almost perfectly: −0.0005 at 60.3% " +
   "of the genome through −0.0633 at 5.2%."],
]));
children.push(bullet([
  ["Practical consequence. ", { b: true }],
  ["A single concordance or F1 figure makes the rarest ancestry look like a caller failure when the caller " +
   "is behaving identically. Report recall and precision separately, or a prevalence-free summary, and " +
   "never compare one F1 across cohorts with different ancestry proportions."],
]));

children.push(new Paragraph({ children: [new PageBreak()] }));

children.push(h2("3.7 How the panel is built can manufacture a panel effect"));
children.push(...img("slides/figures/fig_aug_vs_rerun.png", 270,
  "Figure 3. The August 2026 pilot against this rerun, per panel. Both runs gave the Brazilian-like cohort " +
  "the same model and donors, so only its levels are comparable; for the Mexican-like cohort compare the " +
  "shape across panels, not the height."));
children.push(bullet([["The August pilot found that adding Mexican Biobank genomes to the Brazilian-like " +
  "cohort's reference ", {}], ["cost", { b: true }],
  [" accuracy: −0.0049, −0.0136 and −0.0059 in balanced accuracy. After the panel was rebuilt the same " +
   "additions gain +0.0009 to +0.0011. The Mexican-like ranking never moved."]]));
children.push(bullet([["Every panel effect also shrank — the spread across the six Brazilian-like panels " +
  "fell from 1.41 percentage points to 0.38. Most of what looked like a panel effect was a data-processing " +
  "effect."]]));
children.push(bullet([
  ["The cause, measured. ", { b: true }],
  ["The old Mexican Biobank liftover ran bcftools +fixref -m flip -d, which drops A/T and C/G SNPs — the " +
   "array recipe applied to forward-strand whole-genome calls. On chromosome 22 that discards 22,927 " +
   "palindromic records, 22,860 of them (99.7%) carrying a non-reference Mexican Biobank genotype: 16.2% of " +
   "the chromosome's records, silently filled as homozygous reference because the cohort had no record there."],
]));
children.push(bullet([
  ["Why the sign flipped for one cohort only. ", { b: true }],
  ["A distorted reference haplotype hurts only when the target does not share the distortion. The " +
   "Mexican-like cohort's donors are Mexican Biobank genomes from the same prepared panel, so the error " +
   "cancelled; the Brazilian-like cohort's donors are HGDP, so it did not."],
]));
children.push(bullet([
  ["The rebuilt panel is clean, and the sites are kept. ", { b: true }],
  ["Keeping them has its own failure mode — a misread strand becomes a mirrored allele frequency rather " +
   "than a missing record. On chromosome 22, Mexican Biobank allele frequencies against the other 395 " +
   "Indigenous American genomes correlate 0.9162 across 9,212 palindromic sites and 0.9170 across 55,641 " +
   "others. Indistinguishable. Dropping them would discard one informative site in six."],
]));

// ----------------------------------------------------------- discussion
children.push(h1("4. Discussion"));
children.push(h2("4.1 What these results support"));
children.push(bullet([
  ["Build a reference panel for representation, not size. ", { b: true }],
  ["The finding with the cleanest evidence, because size is held constant, and it cuts both ways: breadth " +
   "at fixed size helps, and size bought with the wrong ancestry has negative value."],
]));
children.push(bullet([
  ["Do not let one geographic sub-population dominate the ancestry being optimised. ", { b: true }],
  ["86 genomes of a single drifted Andean population perform like the smallest panel tested despite being " +
   "nearly three times its size. The homogeneous panel holds those same Peruvians alongside 17 other " +
   "populations and performs best. The problem is not PEL; it is PEL alone."],
]));
children.push(bullet([
  ["The minority ancestry suffers most, and it is usually the one of interest. ", { b: true }],
  ["Confirmed on recall for all three ancestries and compounded on precision by the base rate. In Latin " +
   "American cohorts the ancestry a study cares about is typically the Indigenous American minority — " +
   "exactly where panel choice has the most room to help."],
]));
children.push(bullet([
  ["Panel curation pays off in proportion to how little information the caller has. ", { b: true }],
  ["Most cohorts are array-genotyped, so the array-density column should drive any recommendation."],
]));

children.push(h2("4.2 Implications for LAI-informed GWAS"));
children.push(bullet([
  ["Misclassification is differential by ancestry and by cohort. ", { b: true }],
  ["The Brazilian-like cohort misses 5.6% of true Indigenous American calls and gets 1.9% of its " +
   "Indigenous American calls wrong; the Mexican-like cohort, same caller and panel, 4.5% and 1.3%. " +
   "Admixture mapping and ancestry-specific effect estimation inherit those rates."],
]));
children.push(bullet([
  ["That is a source of spurious heterogeneity in cross-cohort meta-analysis. ", { b: true }],
  ["An ancestry-specific effect attenuated by 5% in one cohort and 4% in another will not meta-analyse " +
   "cleanly, and the difference is methodological rather than biological."],
]));
children.push(bullet([
  ["Cohorts whose minority ancestry is rarest are the most exposed. ", { b: true }],
  ["African ancestry at 5% of the Mexican-like genome has 12.6% of its calls wrong, against 3.0% at 25%."],
]));
children.push(bullet([
  ["A better panel narrows the gap but does not close it. ", { b: true }],
  ["Useful and free, but not a substitute for modelling the misclassification downstream."],
]));

children.push(h2("4.3 Where this belongs"));
children.push(bullet([
  ["Not as a standalone “Mexican Biobank genomes improve LAI” claim. ", { b: true }],
  ["The whole-genome gain is under a tenth of a percentage point. Real and significant on every test we can " +
   "apply, but too small to carry a paper alone."],
]));
children.push(bullet([
  ["Yes as the reference-panel section of a broader methods paper. ", { b: true }],
  ["Imputation and local ancestry inference are the same kind of haplotype-copying model, so they fail on " +
   "the same segments for the same reason: no reference haplotype resembles that stretch of the target. " +
   "Their errors land on the same variants in the same individuals and compound into GWAS rather than " +
   "cancelling. That is a thesis, not a benchmark."],
]));
children.push(bullet([
  ["The bridging experiment that would prove it: ", { b: true }],
  ["run local ancestry inference on array data imputed with each imputation panel. We already have the two " +
   "bounds — unimputed array and full whole-genome — and imputation should land between them, with the " +
   "imputation panel deciding where."],
]));
children.push(bullet([
  ["The data-handling result may be the most useful part for other groups. ", { b: true }],
  ["A worked example of an upstream strand choice producing a plausible, publishable-looking and entirely " +
   "artefactual reference-panel effect, caught only because the pipeline was rebuilt and rerun."],
]));

children.push(new Paragraph({ children: [new PageBreak()] }));

// ------------------------------------------------------- what is open
children.push(h1("5. Limitations and what is running"));
children.push(bullet([
  ["These are upper bounds. ", { b: true }],
  ["True phase, known generation count, one replicate per cohort, and array density built from true " +
   "genotypes with no genotyping error. Avadhanam and Williams (2025) put the cost of statistical phasing " +
   "at 2.6–4.6%."],
]));
children.push(bullet([
  ["European and African accuracy is a best case: ", { b: true }],
  ["those donors come from the same populations as their references. The Indigenous American references are " +
   "small and heterogeneous, which is what the panel comparison tests."],
]));
children.push(bullet([
  ["The two cohorts confound ancestry fraction with donor composition. ", { b: true }],
  ["Brazilian-like is low Indigenous American ancestry from HGDP donors; Mexican-like is high, from HGDP " +
   "plus Mexican Biobank donors. A 2 × 2 fill-in run is under way — the same models and donor sets with the " +
   "tracks swapped — after which fraction reads down the columns and donor composition across the rows."],
]));
children.push(bullet([
  ["A common-site RFMix against FLARE comparison is complete and will be folded into §3.5. ", { b: true }],
  ["Until then, do not quote the caller margins."],
]));
children.push(bullet([
  ["Confusion matrices are running, ", { b: true }],
  ["to settle which ancestry the lost Indigenous American calls are assigned to. Decomposing pooled counts " +
   "gives different answers in the two cohorts, and the published benchmark reports European predominating."],
]));
children.push(bullet([
  ["An HGDP + PEL arm has not been run. ", { b: true }],
  ["As built, the Peruvian panels replace the HGDP genomes rather than adding to them, reproducing the " +
   "published benchmark's design. Adding that arm would separate “Peruvians are a poor match” from " +
   "“replacing the matched populations is what hurts”."],
]));
children.push(bullet([
  ["Runtime is not measured, ", { b: true }],
  ["and it is the one argument that favours FLARE."],
]));

// --------------------------------------------------------- supplementary
children.push(h1("6. Supplementary material"));
children.push(bullet([["Table S1 — Indigenous American accuracy by reference panel, both callers, both " +
  "densities, five metrics (publication_table_panel)."]]));
children.push(bullet([["Table S2 — accuracy by ancestry, both callers, both densities " +
  "(publication_table_ancestry)."]]));
children.push(bullet([["Table S3 — TPR in the published convention with intervals, beside the published " +
  "ranges (publication_table_tpr)."]]));
children.push(bullet([["Table S4 — every panel comparison on the published unit, and the improvement " +
  "subset (honorato_mauer_panel_tests, honorato_mauer_improvement)."]]));
children.push(bullet([["Figure S1 — Figure 1 with F1 in place of balanced accuracy, showing the ranking is " +
  "not metric-dependent (fig_panel_f1)."]]));
children.push(p("", { after: 120 }));
children.push(p(
  "All tables, figures and the code that produces them are on branch claude/setup-shapeit5-conda-xlcdl: " +
  "results/tables/ for the data, slides/ for the figures, and slides/figure_captions.md for the full " +
  "captions and caveats. The pre-rerun tables are archived in results/archive_aug2026/."));

// ------------------------------------------------------------- document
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
