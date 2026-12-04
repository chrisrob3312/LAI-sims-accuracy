#!/usr/bin/env python3
"""
Our panels drawn in the published paper's house style: box plots, not bars.

Honorato-Mauer et al. 2025 figure 2A compares reference panels as box plots of
the per-haplotype true-positive rate, faceted by ancestry, with significance
stars. Three things about that design are worth borrowing:

  * it plots the DISTRIBUTION over haplotypes, not a bar at the mean. The
    spread is itself a finding -- her Indigenous American boxes are visibly
    wider than her African and European ones, which is the paper's central
    observation and would be invisible as bars.
  * facet strips carry the conditions, so the axes stay uncluttered.
  * significance is marked on the plot, not left to a caption.

This script draws our six panels that way. Facets are cohort (columns) by
marker density (rows); x is the reference panel in build order, with the two
panels from the published benchmark after a divider; y is the per-haplotype
value over the 60 haplotypes. A dashed line marks the HGDP baseline median so
movement against it is readable without doing arithmetic.

Where it departs from hers, and why:

  * colour encodes COHORT here (the deck's orange and teal), because ancestry
    is fixed -- every box is Indigenous American. Hers encodes ancestry
    because that is what her facets vary.
  * stars sit above each box rather than on pairwise brackets. Every one of
    our comparisons is against the same baseline, so five stacked brackets
    per facet would say the same thing five times.

Both metrics are drawn:

  fig_panel_boxplot_balacc   balanced accuracy, (recall + specificity) / 2
  fig_panel_boxplot_tpr      true-positive rate, directly comparable to her
                             figure 2A

Needs matplotlib and scipy; run off the cluster.
"""
from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt
import numpy as np

from honorato_mauer_convention import LONG, OUT, SETS, read_long
from balanced_accuracy_tests import read_long_balacc

REPO = Path(__file__).resolve().parent.parent
OUT_F = REPO / "slides" / "figures"; OUT_F.mkdir(parents=True, exist_ok=True)

NAVY, TEAL, ORANGE = "#0E2841", "#156082", "#E97132"
COHORT_COLOUR = {"Brazilian-like": ORANGE, "Mexican-like": TEAL}
STRIP_BG = "#D9DDE1"

OURS = ["NAT_HGDP", "NAT_HGDPMXB", "NAT_HGDPMXB_FULL", "NAT_HOMOG"]
THEIRS = ["NAT_PEL", "NAT_PEL_EAS"]
PANELS = OURS + THEIRS
SHORT = {"NAT_HGDP": "HGDP", "NAT_HGDPMXB": "+25\nMXB",
         "NAT_HGDPMXB_FULL": "+50\nMXB", "NAT_HOMOG": "Homog-\neneous",
         "NAT_PEL": "PEL\nonly", "NAT_PEL_EAS": "PEL\n+ EAS"}
BASELINE = "NAT_HGDP"
COHORTS = ["Brazilian-like", "Mexican-like"]
DENS = [("WGS", "Whole-genome sequence"), ("GSA_chip", "Genotyping array (GSA)")]


def significance(metric):
    """(cohort, density, panel) -> stars, against the HGDP panel."""
    fn = ("balanced_accuracy_panel_tests.tsv" if metric == "balacc"
          else "honorato_mauer_panel_tests.tsv")
    out = {}
    for r in csv.DictReader(open(OUT / fn), delimiter="\t"):
        if (r["method"] != "RFMix" or r["ancestry"] != "AMR"
                or r["group1"] != BASELINE):
            continue
        out[(r["cohort"], r["density"], r["group2"])] = r["p_adj_signif"]
    return out


def load(metric):
    """(cohort, density) -> {panel: [per-haplotype values]}, RFMix only."""
    reader = read_long_balacc if metric == "balacc" else read_long
    data = {}
    for method, density, cohort, name in SETS:
        if method != "RFMix":
            continue
        p = LONG / f"{name}.tsv"
        if not p.exists():
            print(f"note: {p.name} not staged -- skipped")
            continue
        d = reader(p)
        data[(cohort, density)] = {
            panel: sorted(d[(panel, "AMR")].values())
            for panel in PANELS if d.get((panel, "AMR"))}
    return data


def build(metric, ylabel, outstem, provenance):
    data = load(metric)
    if not data:
        return
    sig = significance(metric)
    x = np.arange(len(PANELS), dtype=float)
    x[len(OURS):] += 0.55            # gap before the comparator panels

    fig, axes = plt.subplots(len(DENS), len(COHORTS), figsize=(12.6, 9.0),
                             sharex=True)
    for i, (dkey, dlabel) in enumerate(DENS):
        # one y scale per density row: the array sits lower than WGS, and
        # forcing them onto one axis would flatten both
        vals = [v for (c, dd), pv in data.items() if dd == dkey
                for vv in pv.values() for v in vv]
        if not vals:
            continue
        lo, hi = np.percentile(vals, 0.5), max(vals)
        margin = (hi - lo) * 0.14
        for j, cohort in enumerate(COHORTS):
            ax = axes[i][j]
            pv = data.get((cohort, dkey), {})
            colour = COHORT_COLOUR[cohort]
            for k, panel in enumerate(PANELS):
                v = pv.get(panel)
                if not v:
                    ax.text(x[k], (lo + hi) / 2, "not\nrun", ha="center",
                            va="center", fontsize=8, style="italic",
                            color="#97A0A8")
                    continue
                bp = ax.boxplot(
                    [v], positions=[x[k]], widths=0.62, patch_artist=True,
                    medianprops=dict(color=NAVY, lw=1.6),
                    boxprops=dict(facecolor=colour, edgecolor=NAVY, lw=0.9),
                    whiskerprops=dict(color=NAVY, lw=0.9),
                    capprops=dict(color=NAVY, lw=0.9),
                    flierprops=dict(marker="o", markersize=2.6,
                                    markerfacecolor=NAVY,
                                    markeredgecolor="none", alpha=0.75))
                s = sig.get((cohort, dkey, panel))
                if s and s != "ns":
                    ax.text(x[k], hi + margin * 0.30, s, ha="center",
                            va="bottom", fontsize=8.5, color="#55606B")
                elif panel == BASELINE:
                    ax.text(x[k], hi + margin * 0.30, "ref", ha="center",
                            va="bottom", fontsize=8, style="italic",
                            color=NAVY)
                elif s == "ns":
                    ax.text(x[k], hi + margin * 0.30, "ns", ha="center",
                            va="bottom", fontsize=8, color="#97A0A8")

            base = pv.get(BASELINE)
            if base:
                ax.axhline(float(np.median(base)), color=NAVY, lw=0.9,
                           ls=(0, (4, 3)), alpha=0.55, zorder=0)
            ax.axvline((x[len(OURS) - 1] + x[len(OURS)]) / 2, color="#C9CED3",
                       lw=1.0, zorder=0)

            ax.set_ylim(lo - margin * 0.5, hi + margin)
            ax.set_xlim(x[0] - 0.75, x[-1] + 0.75)
            ax.set_xticks(x)
            ax.set_xticklabels([SHORT[p] for p in PANELS], fontsize=8.5,
                               color=NAVY, linespacing=1.3)
            ax.tick_params(axis="y", labelsize=8.5, colors="#55606B")
            ax.yaxis.grid(True, color="#EDEFF1", lw=0.8)
            ax.set_axisbelow(True)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            for sp in ("bottom", "left"):
                ax.spines[sp].set_color("#C9CED3")
            if j == 0:
                ax.set_ylabel(ylabel, fontsize=9.5, color=NAVY)

            # facet strips, ggplot style: cohort on top, density on the right
            if i == 0:
                ax.text(0.5, 1.055, cohort, transform=ax.transAxes,
                        ha="center", va="center", fontsize=10.5,
                        fontweight="bold", color=colour,
                        bbox=dict(facecolor=STRIP_BG, edgecolor="none",
                                  boxstyle="square,pad=0.42"))
            if j == len(COHORTS) - 1:
                ax.text(1.038, 0.5, dlabel, transform=ax.transAxes,
                        rotation=270, ha="center", va="center", fontsize=9.5,
                        color=NAVY,
                        bbox=dict(facecolor=STRIP_BG, edgecolor="none",
                                  boxstyle="square,pad=0.42"))

    fig.suptitle("Indigenous American accuracy by reference panel, over the "
                 "60 simulated haplotypes", fontsize=13.5, color=NAVY,
                 fontweight="bold", y=0.975)
    fig.text(0.5, 0.942,
             "panels left of the rule are ours, in build order; right of it, "
             "the published benchmark's",
             ha="center", va="center", fontsize=9.5, color="#55606B")
    fig.text(0.5, 0.018,
             "Box = median and interquartile range over 60 haplotypes; "
             "whiskers 1.5 × IQR; dots beyond. Dashed line = HGDP median. "
             "Stars: paired Wilcoxon against HGDP on the same haplotypes, "
             "Benjamini–Hochberg adjusted\n(* p<0.05, ** p<0.01, "
             "*** p<0.001, **** p<0.0001). RFMix only. Note that the spread "
             "across haplotypes is far wider than the shift between panels: "
             "the gains are consistent, not large.\n" + provenance,
             ha="center", va="bottom", fontsize=8.5, color="#55606B",
             style="italic", linespacing=1.6)
    fig.subplots_adjust(left=0.085, right=0.945, top=0.905, bottom=0.145,
                        hspace=0.16, wspace=0.14)
    for ext in ("png", "svg"):
        out = OUT_F / f"{outstem}.{ext}"
        fig.savefig(out, dpi=200)
        print(f"  wrote {out.relative_to(REPO)}")
    plt.close(fig)


def main():
    # Honorato-Mauer et al. report the true-positive rate and nothing else:
    # no balanced accuracy, no specificity, no F1. The layout is hers; the
    # balanced-accuracy variant's METRIC is not, and its footer says so, so
    # neither figure can be mistaken for a reproduction of her result.
    build("balacc", "balanced accuracy  (recall + specificity) / 2",
          "fig_panel_boxplot_balacc",
          "Layout after Honorato-Mauer et al. 2025 figure 2A. The METRIC is "
          "this study's: that paper reports the true-positive rate only, and "
          "does not use balanced accuracy.")
    build("tpr", "true-positive rate", "fig_panel_boxplot_tpr",
          "Layout and metric after Honorato-Mauer et al. 2025 figure 2A, "
          "which plots the true-positive rate; panels and cohorts are this "
          "study's.")


if __name__ == "__main__":
    main()
