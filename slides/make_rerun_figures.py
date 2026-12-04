#!/usr/bin/env python3
"""
Figures for the 3-way LAI accuracy rerun (Dec 2026).

  fig_panel_balacc.png      Indigenous American balanced accuracy against the
                            reference panel, comparing both callers and both
                            densities in one view, per cohort. The main
                            reference-panel figure.
  fig_panel_f1.png          the same with F1, as a supplement: F1 ranks the
                            panels the same way, so one of the two is enough
                            for a talk.
  fig_ancestry_by_cohort    balanced accuracy against F1 per ancestry. Where
                            the two bars diverge, that ancestry is a small
                            share of that cohort's genome -- F1 falls, the
                            prevalence-free metric does not.
  fig_aug_vs_rerun          the August 2026 pilot against this rerun, per
                            panel. Answers why the panel ranking moved.

Every figure is written as PNG and as SVG with its text left as text, so it
opens in PowerPoint or Illustrator with every label editable. Captions live in
slides/figure_captions.md, not on the figures.

Reads results/accuracy_pilot*/accuracy_summary.tsv (eight sets) and
results/archive_aug2026/ (the pre-rerun run, recovered from commit 26eee4e).
Needs matplotlib, which the cluster's shapeit5 env lacks -- run off the
cluster, as with make_figures.py and make_metrics_table.py.
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
# keep SVG text as text so the figures stay editable in PowerPoint
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / "slides" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

# Spring TAC theme3, as CLAUDE.md fixes them
NAVY, TEAL, ORANGE = "#0E2841", "#156082", "#E97132"


# Caller sets the hue, density the shade. Deliberately not the cohort colours,
# which stay teal/orange for cohort titles throughout the deck.
ARMS = [("RFMix", "WGS",  "RFMix · whole genome", "#0E2841"),
        ("RFMix", "chip", "RFMix · GSA array",    "#7FA9C4"),
        ("FLARE", "WGS",  "FLARE · whole genome", "#A02B93"),
        ("FLARE", "chip", "FLARE · GSA array",    "#D4A5CE")]

# The directory fixes the admixture MODEL, not the donor set: each row carries
# a `track` naming the Indigenous American donors, and one directory can hold
# both tracks (the August pilot did, and the 2 x 2 fill-in run will). A cell
# below is (model, track).
SETS = [("RFMix", "WGS", "Brasa", "accuracy_pilot"),
        ("RFMix", "chip", "Brasa", "accuracy_pilot_chip_gsa"),
        ("FLARE", "WGS", "Brasa", "accuracy_pilot_flare"),
        ("FLARE", "chip", "Brasa", "accuracy_pilot_flare_chip_gsa"),
        ("RFMix", "WGS", "MexLike", "accuracy_pilot_MexLike"),
        ("RFMix", "chip", "MexLike", "accuracy_pilot_chip_gsa_MexLike"),
        ("FLARE", "WGS", "MexLike", "accuracy_pilot_flare_MexLike"),
        ("FLARE", "chip", "MexLike", "accuracy_pilot_flare_chip_gsa_MexLike")]

MODEL_LABEL = {"Brasa": "Brazilian-like", "MexLike": "Mexican-like"}
MODEL_SHARE = {"Brasa": "15% AMR", "MexLike": "50% AMR"}
TRACK_LABEL = {"NAT": "HGDP donors", "NATMXB": "+ MXB donors"}
MODEL_ORDER = ["Brasa", "MexLike"]
TRACK_ORDER = ["NAT", "NATMXB"]
MODEL_COLOUR = {"Brasa": ORANGE, "MexLike": TEAL}


def cell_label(cell):
    model, track = cell
    return f"{MODEL_LABEL[model]} \u00b7 {TRACK_LABEL[track]}"

# Ordered by what is DONE to the baseline, not by size: keep HGDP and add to
# it, or replace it. That is the comparison the figure is making.
PANELS = [("NAT_HGDP", "HGDP\nn=31"),
          ("NAT_HGDPMXB", "+25 MXB\nn=56"),
          ("NAT_HGDPMXB_FULL", "+50 MXB\nn=81"),
          ("NAT_HOMOG", "Homog.\nn=88"),
          ("NAT_PEL", "PEL only\nn=86"),
          ("NAT_PEL_EAS", "PEL+EAS\nn=587")]
# Panels 0-3 keep the HGDP genomes and add to them; 4-5 replace them. A light
# rule between the two groups says so without another line of text.
SPLIT_AFTER = 3
# Filled from the data at import time; see CELLS above.
ANCS = ("NAT", "EUR", "AFR")
HEADLINE_PANEL = "NAT_HOMOG"

D = {}
for method, dens, model, d in SETS:
    p = REPO / "results" / d / "accuracy_summary.tsv"
    if not p.exists():
        print(f"note: {d} not scored yet -- skipped")
        continue
    with open(p) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            track = r.get("track", "")
            if track not in TRACK_LABEL:
                continue
            D[(method, dens, (model, track), r["panel"], r["ancestry"])] = r

CELLS = [c for c in ((m, t) for m in MODEL_ORDER for t in TRACK_ORDER)
         if any(k[2] == c for k in D)]
if D:
    print("cells present: " + ", ".join(cell_label(c) for c in CELLS))

# The pre-rerun run: one directory held both cohorts in its `track` column and
# both were simulated from Brasa.dat. See results/archive_aug2026/README.md.
AUG = {}
# The pilot ran BOTH tracks off Brasa.dat, so its cells are (Brasa, track).
AUG_TRACK = {"NAT": ("Brasa", "NAT"), "NATMXB": ("Brasa", "NATMXB")}
for dens, fn in (("WGS", "accuracy_pilot_accuracy_summary.tsv"),
                 ("chip", "accuracy_pilot_chip_gsa_accuracy_summary.tsv")):
    p = REPO / "results" / "archive_aug2026" / fn
    if not p.exists():
        continue
    with open(p) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            cohort = AUG_TRACK.get(r["track"])
            if cohort:
                AUG[(dens, cohort, r["panel"], r["ancestry"])] = r


def _metrics(rows_by_anc, r):
    """recall / precision / F1 as scored, plus the prevalence-free metrics.

    Every scored call belongs to exactly one of three ancestries, so the arm
    total N is the three ancestries' truth counts summed and the one-vs-rest
    true negatives follow: TN = N - TP - FP - FN.
    """
    if r is None or any(x is None for x in rows_by_anc):
        return None
    n = sum(int(x["total_sites"]) for x in rows_by_anc)
    if not n:
        return None
    tp, fp, fn = int(r["tp"]), int(r["fp"]), int(r["fn"])
    tn = n - tp - fp - fn
    recall = float(r["weighted_recall"])
    spec = tn / (tn + fp) if tn + fp else None
    return {"recall": recall,
            "precision": float(r["weighted_precision"]),
            "f1": float(r["weighted_f1"]),
            "specificity": spec,
            "fpr": None if spec is None else 1 - spec,
            "bal_acc": None if spec is None else (recall + spec) / 2,
            "accuracy": (tp + tn) / n,
            "share": (tp + fn) / n,
            "n_scored": n}


def derive(method, dens, cohort, panel, anc):
    rows = [D.get((method, dens, cohort, panel, a)) for a in ANCS]
    return _metrics(rows, D.get((method, dens, cohort, panel, anc)))


def derive_aug(dens, cohort, panel, anc):
    rows = [AUG.get((dens, cohort, panel, a)) for a in ANCS]
    return _metrics(rows, AUG.get((dens, cohort, panel, anc)))


def cell_axes(fig_w, fig_h):
    """Lay the cells out: a 2 x 2 grid once all four exist, a row otherwise.

    With the full 2 x 2 the rows are admixture models and the columns are
    donor sets, so ancestry fraction reads down and donor composition reads
    across -- the comparison the fill-in run was for. Four in a row would be
    2.7x the width and lose that.
    """
    models = [m for m in MODEL_ORDER if any(c[0] == m for c in CELLS)]
    tracks = [t for t in TRACK_ORDER if any(c[1] == t for c in CELLS)]
    full = len(CELLS) == len(models) * len(tracks) and len(CELLS) > 2
    if full:
        order = [(m, t) for m in models for t in tracks]
        fig, axes = plt.subplots(len(models), len(tracks),
                                 figsize=(fig_w / 2 * len(tracks),
                                          fig_h * len(models)),
                                 sharey=True, squeeze=False)
        return fig, [ax for row in axes for ax in row], order
    fig, axes = plt.subplots(1, len(CELLS),
                             figsize=(fig_w / 2 * len(CELLS), fig_h),
                             sharey=True, squeeze=False)
    return fig, list(axes[0]), list(CELLS)


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=9, colors="#333")
    ax.grid(axis="y", color="#DDD", linewidth=0.6)
    ax.set_axisbelow(True)


def _save(fig, stem):
    for ext in ("png", "svg"):
        out = OUT / f"{stem}.{ext}"
        fig.savefig(out, dpi=200)
        print(f"wrote {out}")
    plt.close(fig)


# --------------------------------------------------------------- panels
def fig_panel_bars(metric, metric_label, stem, title):
    """Indigenous American accuracy by reference panel.

    One subplot per cohort; within a subplot, one group per panel and one bar
    per caller x density. That puts the three comparisons the rerun was built
    to make -- panel, density, caller -- in a single view.
    """
    fig, flat_axes, cell_order = cell_axes(13.5, 5.4)
    axes = [flat_axes]          # keep the axes[0][0] references below working
    width = 0.19
    lo, hi = 1.0, 0.0
    for ax, cohort in zip(flat_axes, cell_order):
        for g, (panel, _) in enumerate(PANELS):
            drawn = False
            for j, (method, dens, _, colour) in enumerate(ARMS):
                v = derive(method, dens, cohort, panel, "NAT")
                if v is None or v[metric] is None:
                    continue
                lo, hi = min(lo, v[metric]), max(hi, v[metric])
                ax.bar(g + (j - 1.5) * width, v[metric], width=width,
                       color=colour, edgecolor="white", linewidth=0.6, zorder=3)
                drawn = True
            if not drawn:
                # Only a +MXB-donor cell is barred from the + 50 MXB panel:
                # its extra genomes are that cell's own donors. An empty
                # group anywhere else just means the combo was not run.
                why = ("not run\n(its MXB genomes\nare this cell's\ndonors)"
                       if panel == "NAT_HGDPMXB_FULL" and cohort[1] == "NATMXB"
                       else "not run")
                ax.text(g, 0.5, why,
                        transform=ax.get_xaxis_transform(), ha="center",
                        va="center", fontsize=8, color="#999", style="italic")
        ax.axvline(SPLIT_AFTER + 0.5, color="#CCC", linewidth=1, zorder=1)
        ax.set_xticks(range(len(PANELS)))
        ax.set_xticklabels([lbl for _, lbl in PANELS], fontsize=8.8)
        ax.set_title(cell_label(cohort), fontsize=12.5,
                     color=MODEL_COLOUR[cohort[0]], fontweight="bold", pad=8)
        _style(ax)
    # Bars on a cut axis: floor to a round number and label it, so the
    # truncation is visible rather than implied.
    import math
    bottom = math.floor((lo - (hi - lo) * 0.12) * 100) / 100
    top = min(1.0, hi + (hi - lo) * 0.12)
    axes[0][0].set_ylim(bottom, top)
    axes[0][0].set_yticks([bottom] + [t for t in axes[0][0].get_yticks()
                                   if bottom < t < top])
    axes[0][0].set_ylabel(f"Indigenous American {metric_label.lower()}",
                       fontsize=10.5, color="#333")

    fig.legend(handles=[Patch(facecolor=c, edgecolor="white", label=l)
                        for _, _, l, c in ARMS],
               loc="upper center", ncol=4, frameon=False, fontsize=10,
               bbox_to_anchor=(0.5, 0.925), columnspacing=2.4)
    fig.suptitle(title, fontsize=13.5, color=NAVY, fontweight="bold", y=0.985)
    fig.tight_layout(rect=(0, 0.01, 1, 0.855))
    _save(fig, stem)


# --------------------------------------------------------------- ancestry
def fig_ancestry_by_cohort():
    """Balanced accuracy against F1, per ancestry.

    The gap between the two bars IS the prevalence effect: F1 is dragged down
    by precision when an ancestry is a small share of the genome, balanced
    accuracy is not. No extra annotation needed -- the AFR pair in the
    Mexican-like cohort says it.
    """
    pair = [("bal_acc", "Balanced accuracy", "#0E2841"),
            ("f1", "F1", "#A02B93")]
    fig, axes = plt.subplots(1, len(CELLS), figsize=(10.5 / 2 * len(CELLS), 5.0),
                             sharey=True, squeeze=False)
    width = 0.3
    for ax, cohort in zip(axes[0], CELLS):
        for g, anc in enumerate(ANCS):
            v = derive("RFMix", "WGS", cohort, HEADLINE_PANEL, anc)
            if v is None:
                continue
            for j, (mkey, _, colour) in enumerate(pair):
                val = v[mkey]
                if val is None:
                    continue
                x = g + (j - 0.5) * width
                ax.bar(x, val, width=width, color=colour, edgecolor="white",
                       linewidth=0.6, zorder=3)
                ax.text(x, val + 0.003, f"{val:.3f}", ha="center", va="bottom",
                        fontsize=8, color="#333", zorder=4)
        ax.set_xticks(range(len(ANCS)))
        ax.set_xticklabels(ANCS, fontsize=11, color=NAVY)
        ax.set_title(cell_label(cohort), fontsize=12.5,
                     color=MODEL_COLOUR[cohort[0]], fontweight="bold", pad=8)
        ax.set_ylim(0.88, 1.01)
        ax.set_yticks([0.90, 0.95, 1.00])
        _style(ax)
    axes[0][0].set_ylabel("score", fontsize=10.5, color="#333")
    fig.legend(handles=[Patch(facecolor=c, edgecolor="white", label=l)
                        for _, l, c in pair],
               loc="upper center", ncol=2, frameon=False, fontsize=10.5,
               bbox_to_anchor=(0.5, 0.915), columnspacing=3.0)
    fig.suptitle("F1 falls for a rare ancestry; balanced accuracy does not",
                 fontsize=13.5, color=NAVY, fontweight="bold", y=0.985)
    fig.tight_layout(rect=(0, 0.01, 1, 0.845))
    _save(fig, "fig_ancestry_by_cohort")


# --------------------------------------------------- August against the rerun
def fig_aug_vs_rerun():
    """Why the panel ranking moved between the two runs.

    RFMix, whole genome, Indigenous American balanced accuracy. The August run
    gave BOTH cohorts the Brazilian model and differed only in donors, so only
    the panel ranking within a cohort is comparable -- not the levels.
    """
    if not AUG:
        print("note: no results/archive_aug2026 -- skipping fig_aug_vs_rerun")
        return
    series = [("Aug 2026 pilot", "#B9C6D1"), ("Dec 2026 rerun", "#0E2841")]
    fig, axes = plt.subplots(1, len(CELLS), figsize=(12.0 / 2 * len(CELLS), 5.2),
                             sharey=True, squeeze=False)
    width = 0.36
    for ax, cohort in zip(axes[0], CELLS):
        for g, (panel, _) in enumerate(PANELS):
            for j, (_, colour) in enumerate(series):
                v = (derive_aug("WGS", cohort, panel, "NAT") if j == 0
                     else derive("RFMix", "WGS", cohort, panel, "NAT"))
                if v is None or v["bal_acc"] is None:
                    continue
                ax.bar(g + (j - 0.5) * width, v["bal_acc"], width=width,
                       color=colour, edgecolor="white", linewidth=0.6, zorder=3)
        ax.axvline(SPLIT_AFTER + 0.5, color="#CCC", linewidth=1, zorder=1)
        ax.set_xticks(range(len(PANELS)))
        ax.set_xticklabels([lbl for _, lbl in PANELS], fontsize=8.8)
        # Only the Brazilian-like cohort ran the same admixture model in both
        # runs, so only its LEVELS are comparable; for the Mexican-like one
        # August used Brasa.dat and the rerun MexLike.dat.
        note = ("same admixture model in both runs"
                if cohort[0] == "Brasa"
                else "different model in Aug — compare shape, not level")
        ax.set_title(cell_label(cohort), fontsize=12.5,
                     color=MODEL_COLOUR[cohort[0]], fontweight="bold", pad=22)
        ax.text(0.5, 1.012, note, transform=ax.transAxes, ha="center",
                va="bottom", fontsize=8.8, color="#777", style="italic")
        ax.set_ylim(0.93, 0.98)
        _style(ax)
    axes[0][0].set_ylabel("Indigenous American balanced accuracy",
                       fontsize=10.5, color="#333")
    fig.legend(handles=[Patch(facecolor=c, edgecolor="white", label=l)
                        for l, c in series],
               loc="upper center", ncol=2, frameon=False, fontsize=10.5,
               bbox_to_anchor=(0.5, 0.915), columnspacing=3.0)
    fig.suptitle("Adding Mexican Biobank genomes hurt the Brazilian-like cohort "
                 "before the panel was rebuilt, and helps it now",
                 fontsize=13, color=NAVY, fontweight="bold", y=0.985)
    fig.tight_layout(rect=(0, 0.01, 1, 0.845))
    _save(fig, "fig_aug_vs_rerun")


if __name__ == "__main__":
    if not D:
        raise SystemExit("no accuracy_summary.tsv found under results/ -- nothing to plot")
    fig_panel_bars("bal_acc", "Balanced accuracy", "fig_panel_balacc",
                   "Indigenous American accuracy by reference panel, caller and marker density")
    fig_panel_bars("f1", "F1", "fig_panel_f1",
                   "Indigenous American F1 by reference panel, caller and marker density")
    fig_ancestry_by_cohort()
    fig_aug_vs_rerun()
