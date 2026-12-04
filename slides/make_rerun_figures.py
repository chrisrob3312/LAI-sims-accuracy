#!/usr/bin/env python3
"""
Figures for the 3-way LAI accuracy rerun (Dec 2026).

Two questions the rerun added that slides/make_figures.py was not built for:
a second cohort scored on its own (Mexican-like, 50/45/5 at gen 16, rather
than the Brazilian proportions the August pilot gave it), and a second
caller (FLARE) on the same grid.

  fig_nat_f1_by_panel       Indigenous American F1 against the reference
                            panel, for both cohorts x both callers x both
                            densities. The reference-panel result.
  fig_ancestry_by_cohort    Recall, precision, F1 and balanced accuracy per
                            ancestry in each cohort. Shows which metrics move
                            with how much of the genome an ancestry is
                            (precision, F1) and which do not (recall,
                            balanced accuracy).

Each figure is written as PNG (for slides and for reading here) and as SVG
with its text left as text, so it opens in PowerPoint or Illustrator with
every label editable.

Reads results/accuracy_pilot*/accuracy_summary.tsv (eight sets). Writes
slides/figures/. Needs matplotlib, which the cluster's shapeit5 env lacks --
run this off the cluster, as with make_figures.py and make_metrics_table.py.
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
# keep SVG text as text so the figures stay editable in PowerPoint
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / "slides" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

# Spring TAC theme3, as CLAUDE.md fixes them
NAVY, TEAL, ORANGE, FOREST = "#0E2841", "#156082", "#E97132", "#196B24"
# Cohorts keep their fixed colours throughout the deck.
COHORT_COLOUR = {"Brazilian-like": ORANGE, "Mexican-like": TEAL}
# Metrics are coloured by whether they move with how much of the genome the
# ancestry is: blues do not, plums do. Deliberately NOT the cohort colours,
# so a reader never reads a bar's colour as a cohort.
METRICS = [("recall",    "Recall",     NAVY,      "prevalence-free"),
           ("bal_acc",   "Bal. acc.",  "#7FA9C4", "prevalence-free"),
           ("precision", "Precision",  "#A02B93", "moves with prevalence"),
           ("f1",        "F1",         "#C98FC0", "moves with prevalence")]

SETS = [("RFMix", "WGS", "Brazilian-like", "accuracy_pilot"),
        ("RFMix", "chip", "Brazilian-like", "accuracy_pilot_chip_gsa"),
        ("FLARE", "WGS", "Brazilian-like", "accuracy_pilot_flare"),
        ("FLARE", "chip", "Brazilian-like", "accuracy_pilot_flare_chip_gsa"),
        ("RFMix", "WGS", "Mexican-like", "accuracy_pilot_MexLike"),
        ("RFMix", "chip", "Mexican-like", "accuracy_pilot_chip_gsa_MexLike"),
        ("FLARE", "WGS", "Mexican-like", "accuracy_pilot_flare_MexLike"),
        ("FLARE", "chip", "Mexican-like", "accuracy_pilot_flare_chip_gsa_MexLike")]

# The Brazilian-only panel goes LAST so the Mexican-like line simply ends
# rather than jumping a gap in the middle.
PANELS = [("NAT_HGDP", "HGDP\n(31)"), ("NAT_PEL", "PEL\n(86)"),
          ("NAT_PEL_EAS", "PEL+EAS\n(587)"), ("NAT_HGDPMXB", "+25 MXB\n(56)"),
          ("NAT_HOMOG", "Homog.\n(88)"),
          ("NAT_HGDPMXB_FULL", "+50 MXB\n(81)\nBrasa only")]

HEADLINE_PANEL = "NAT_HOMOG"

D = {}
for method, dens, cohort, d in SETS:
    p = REPO / "results" / d / "accuracy_summary.tsv"
    if not p.exists():
        print(f"note: {d} not scored yet -- skipped")
        continue
    with open(p) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            D[(method, dens, cohort, r["panel"], r["ancestry"])] = r


def arm_total(method, dens, cohort, panel):
    """Scored calls in an arm = the three ancestries' truth counts summed.

    Not a constant: FLARE's min-mac=50 drops reference markers below a minor
    allele count of 50, so FLARE is scored on fewer sites than RFMix and on
    MORE sites as the reference panel grows. The figures say so, because it
    confounds any cross-caller or FLARE-across-panel reading.
    """
    rows = [D.get((method, dens, cohort, panel, a)) for a in ("NAT", "EUR", "AFR")]
    if any(r is None for r in rows):
        return None
    return sum(int(r["total_sites"]) for r in rows)


def derive(method, dens, cohort, panel, anc):
    """recall / precision / f1 as scored, plus the two prevalence-free metrics.

    Every scored call belongs to exactly one of three ancestries, so the
    one-vs-rest true negatives follow from the arm total:
    TN = N - TP - FP - FN, and specificity = TN / (TN + FP).
    """
    r = D.get((method, dens, cohort, panel, anc))
    n = arm_total(method, dens, cohort, panel)
    if r is None or not n:
        return None
    tp, fp, fn = int(r["tp"]), int(r["fp"]), int(r["fn"])
    recall = float(r["weighted_recall"])
    tn = n - tp - fp - fn
    spec = tn / (tn + fp) if tn + fp else None
    return {"recall": recall,
            "precision": float(r["weighted_precision"]),
            "f1": float(r["weighted_f1"]),
            "bal_acc": (None if spec is None else (recall + spec) / 2),
            "specificity": spec,
            "fpr": (None if spec is None else 1 - spec),
            "share": (tp + fn) / n,
            "n_scored": n}


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=9, colors="#333")
    ax.grid(axis="y", color="#DDD", linewidth=0.6)
    ax.set_axisbelow(True)


def fig_nat_f1_by_panel():
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.0), sharey=True)
    for col, method in enumerate(("RFMix", "FLARE")):
        for row, dens in enumerate(("WGS", "chip")):
            ax = axes[row][col]
            for cohort in ("Brazilian-like", "Mexican-like"):
                xk, ys = [], []
                for i, (key, _) in enumerate(PANELS):
                    v = derive(method, dens, cohort, key, "NAT")
                    if v:
                        xk.append(i); ys.append(v["f1"])
                ax.plot(xk, ys, "o-", color=COHORT_COLOUR[cohort], linewidth=2.2,
                        markersize=6.5, markeredgecolor="white",
                        markeredgewidth=0.8, zorder=3)
            # the baseline every panel is tested against
            ax.axvline(0, color="#999", linestyle=":", linewidth=1.2, zorder=1)
            ax.set_xticks(range(len(PANELS)))
            ax.set_xticklabels([lbl for _, lbl in PANELS], fontsize=8)
            ax.set_xlim(-0.45, len(PANELS) - 0.55)
            ax.set_title(f"{method}  ·  {'whole genome' if dens == 'WGS' else 'GSA array'}",
                         fontsize=11.5, color=NAVY, fontweight="bold")
            _style(ax)
            if col == 0:
                ax.set_ylabel("Indigenous American F1", fontsize=10.5, color="#333")
    axes[0][0].set_ylim(0.86, 0.978)

    key = [Line2D([], [], color=ORANGE, marker="o", linewidth=2.2, markersize=6.5,
                  label="Brazilian-like  (NAT/EUR/AFR 15/60/25, g=12)"),
           Line2D([], [], color=TEAL, marker="o", linewidth=2.2, markersize=6.5,
                  label="Mexican-like  (50/45/5, g=16)"),
           Line2D([], [], color="#999", linestyle=":", linewidth=1.2,
                  label="HGDP baseline")]
    fig.legend(handles=key, loc="upper center", ncol=3, frameon=False,
               fontsize=9.5, bbox_to_anchor=(0.5, 0.945), columnspacing=2.0,
               handlelength=2.2)

    fig.suptitle("Indigenous American accuracy against the reference panel used",
                 fontsize=14, color=NAVY, fontweight="bold", y=0.985)
    fig.text(0.5, 0.004,
             "Panel sizes in brackets are the Indigenous American component; every panel shares the same European "
             "(74 1KG IBS) and African (72 1KG YRI) reference.\n"
             "30 simulated individuals per cohort, all 22 autosomes. CAVEAT: the two callers are not scored on the "
             "same sites — FLARE's min-mac=50 drops reference markers below\n"
             "a minor-allele count of 50, so FLARE is scored on 15–23% of RFMix's calls at whole-genome density, "
             "and on more sites as the panel grows. Read each caller's shape, not the gap.",
             ha="center", fontsize=8.2, color="#555", style="italic")
    fig.tight_layout(rect=(0, 0.062, 1, 0.915))
    _save(fig, "fig_nat_f1_by_panel")


def fig_ancestry_by_cohort():
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 5.6), sharey=True)
    ancs = ("NAT", "EUR", "AFR")
    width = 0.19
    for ax, cohort in zip(axes, ("Brazilian-like", "Mexican-like")):
        ticklabels = []
        for g, anc in enumerate(ancs):
            v = derive("RFMix", "WGS", cohort, HEADLINE_PANEL, anc)
            if v is None:
                ticklabels.append(anc)
                continue
            ticklabels.append(f"{anc}\n{v['share']:.0%} of genome")
            for j, (mkey, mlabel, colour, _) in enumerate(METRICS):
                x = g + (j - 1.5) * width
                val = v[mkey]
                if val is None:
                    continue
                ax.bar(x, val, width=width, color=colour,
                       edgecolor="white", linewidth=0.6, zorder=3)
                ax.text(x, val + 0.004, f"{val:.3f}", ha="center", va="bottom",
                        rotation=90, fontsize=7.2, color="#333", zorder=4)
        ax.set_xticks(range(len(ancs)))
        ax.set_xticklabels(ticklabels, fontsize=9.5, color=NAVY)
        acc = derive("RFMix", "WGS", cohort, HEADLINE_PANEL, "NAT")
        sub = ""
        if acc:
            correct = sum(int(D[("RFMix", "WGS", cohort, HEADLINE_PANEL, a)]["tp"])
                          for a in ancs)
            sub = f"\nper-site accuracy over all ancestries: {correct / acc['n_scored']:.3f}"
        ax.set_title(f"{cohort} cohort{sub}", fontsize=12,
                     color=COHORT_COLOUR[cohort], fontweight="bold", pad=10)
        ax.set_ylim(0.80, 1.045)
        ax.set_yticks([0.80, 0.85, 0.90, 0.95, 1.00])
        _style(ax)
    axes[0].set_ylabel("score", fontsize=10.5, color="#333")

    # Call out the one cell the base rate drags down. The bars reach the axis
    # floor, so there is no free space inside the axes for a box -- the note
    # goes in the caption and the bar gets a marker instead.
    mex = derive("RFMix", "WGS", "Mexican-like", HEADLINE_PANEL, "AFR")
    bra = derive("RFMix", "WGS", "Brazilian-like", HEADLINE_PANEL, "AFR")
    if mex and mex["precision"] is not None:
        axes[1].plot([2 + 0.5 * width], [mex["precision"] + 0.064], marker="v",
                     markersize=8, color="#A02B93", zorder=5, clip_on=False)
    if mex and bra and mex["fpr"] is not None and bra["fpr"] is not None:
        fig.text(0.5, 0.056,
                 "▼  Only precision falls for AFR in the Mexican-like cohort. That run makes FEWER African "
                 f"errors per non-African call ({mex['fpr']:.2%}) than the Brazilian-like one ({bra['fpr']:.2%}),\n"
                 "but African ancestry is 5% of its genome instead of 25%, so a far larger share of the African "
                 "calls it does make are wrong. Recall and balanced accuracy are unaffected.",
                 ha="center", fontsize=9, color="#6B1F63")

    key = [Patch(facecolor=c, edgecolor="white",
                 label=f"{l}  —  {note}")
           for _, l, c, note in METRICS]
    fig.legend(handles=key, loc="upper center", ncol=2, frameon=False,
               fontsize=9.5, bbox_to_anchor=(0.5, 0.925), columnspacing=4.0)

    fig.suptitle("Which ancestry looks hardest depends on the metric, not only on the caller",
                 fontsize=13.5, color=NAVY, fontweight="bold", y=0.985)
    fig.text(0.5, 0.004,
             "RFMix v1.5.4, whole-genome density, homogeneous reference panel (88 Indigenous American genomes) · "
             "30 simulated individuals per cohort, all 22 autosomes.\n"
             "Recall = TP/(TP+FN); precision = TP/(TP+FP); specificity = TN/(TN+FP); balanced accuracy = "
             "(recall + specificity)/2. The y axis starts at 0.80 and every bar carries its value.",
             ha="center", fontsize=8.2, color="#555", style="italic")
    fig.tight_layout(rect=(0, 0.105, 1, 0.855))
    _save(fig, "fig_ancestry_by_cohort")


def _save(fig, stem):
    for ext in ("png", "svg"):
        out = OUT / f"{stem}.{ext}"
        fig.savefig(out, dpi=200)
        print(f"wrote {out}")
    plt.close(fig)


if __name__ == "__main__":
    if not D:
        raise SystemExit("no accuracy_summary.tsv found under results/ -- nothing to plot")
    fig_nat_f1_by_panel()
    fig_ancestry_by_cohort()
