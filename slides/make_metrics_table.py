#!/usr/bin/env python3
"""
Publication-ready metrics tables for the 3-way LAI accuracy rerun.

Reads the eight results/accuracy_pilot*/accuracy_summary.tsv sets (two cohorts
x two callers x two densities) and writes tidy TSVs plus two rendered tables,
each as PNG and as SVG. The SVGs keep their text as text (svg.fonttype none),
so they open in PowerPoint or Illustrator with every label editable.

Metrics
-------
The scoring script gives per-ancestry TP / FP / FN against the simulated truth.
Because every scored call is assigned to exactly one of three ancestries,
sum(FP) == sum(FN) within an arm and the scored total N is the sum of each
ancestry's truth count. That makes the one-vs-rest true negatives available:

    TN = N - TP - FP - FN

from which, per ancestry:

    recall      = TP / (TP + FN)            prevalence-free
    precision   = TP / (TP + FP)            MOVES WITH PREVALENCE
    F1          = harmonic mean of the two  moves with prevalence
    specificity = TN / (TN + FP)            prevalence-free
    FPR         = FP / (TN + FP)            prevalence-free  (= 1 - specificity)
    bal. acc.   = (recall + specificity)/2  prevalence-free

and per arm:

    per-site accuracy = sum(TP) / N         the fraction of calls that are right

Why both are reported: African precision is 0.971 in the Brazilian-like cohort
and 0.877 in the Mexican-like one, yet the Mexican-like run makes FEWER African
errors per opportunity (FPR 0.76% against 0.99%). Precision falls because the
true African class is 5.2% of that genome instead of 24.8%. Balanced accuracy
and FPR do not move that way, so they are the fair cross-cohort comparison;
precision is still what a user of the calls actually experiences.

Confidence intervals come from accuracy_v2.R's block bootstrap and exist for
recall, precision and F1 only. Specificity, balanced accuracy, FPR and per-site
accuracy are point estimates -- they would need the bootstrap replicates, which
the summary file does not carry.

Outputs
-------
  results/tables/publication_table_full.tsv              every arm x ancestry, all metrics + CIs
  results/tables/publication_table_overall.tsv           per-site accuracy, one row per arm
  results/tables/publication_table_ancestry.tsv          the headline per-ancestry table
  results/tables/publication_table_amr.tsv               Indigenous American by panel
  results/tables/publication_table_method.tsv            RFMix against FLARE
  results/tables/publication_table_panel_vs_baseline.tsv paired Wilcoxon against HGDP
  slides/tables/publication_table_amr.{png,svg}          rendered, by panel
  slides/tables/publication_table_ancestry.{png,svg}     rendered, by ancestry

Needs matplotlib, which the cluster's shapeit5 env lacks -- run off the cluster.
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
# keep SVG text as text so the figures stay editable in PowerPoint
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt

REPO  = Path(__file__).resolve().parent.parent
OUT_T = REPO / "results/tables"; OUT_T.mkdir(parents=True, exist_ok=True)
OUT_P = REPO / "slides/tables";  OUT_P.mkdir(parents=True, exist_ok=True)

NAVY   = "#0E2841"
TEAL   = "#156082"    # Mexican-like cohort
ORANGE = "#E97132"    # Brazilian-like cohort


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


# EIGHT TABLE SETS SINCE THE 3-WAY RERUN.
#
# Until the rerun, one accuracy_pilot/ held both cohorts (as the `track`
# column) and there was no FLARE. Now each cohort is scored on its own -- Brasa
# runs the NAT track, MexLike the NATMXB track, each with its own GEN -- and
# each is scored for RFMix and for FLARE, at WGS and chip density.
#
# A missing set is skipped rather than fatal, so this runs while a cohort or a
# method is still finishing.
SETS = [
    # method, density, cohort label, results directory
    ("RFMix", "WGS",      "Brazilian-like", "accuracy_pilot"),
    ("RFMix", "GSA_chip", "Brazilian-like", "accuracy_pilot_chip_gsa"),
    ("FLARE", "WGS",      "Brazilian-like", "accuracy_pilot_flare"),
    ("FLARE", "GSA_chip", "Brazilian-like", "accuracy_pilot_flare_chip_gsa"),
    ("RFMix", "WGS",      "Mexican-like",   "accuracy_pilot_MexLike"),
    ("RFMix", "GSA_chip", "Mexican-like",   "accuracy_pilot_chip_gsa_MexLike"),
    ("FLARE", "WGS",      "Mexican-like",   "accuracy_pilot_flare_MexLike"),
    ("FLARE", "GSA_chip", "Mexican-like",   "accuracy_pilot_flare_chip_gsa_MexLike"),
]

PANEL_ORDER = [
    ("NAT_HGDP",         "HGDP + 1KG"),
    ("NAT_PEL",          "+ PEL (Peru)"),
    ("NAT_PEL_EAS",      "+ PEL + EAS"),
    ("NAT_HGDPMXB",      "+ 25 MXB"),
    ("NAT_HOMOG",        "Homog. Q≥0.94"),
    ("NAT_HGDPMXB_FULL", "+ 50 MXB"),
]
PANEL_LABEL = dict(PANEL_ORDER)
TRACK_LABEL = {"NAT": "Brazilian-like", "NATMXB": "Mexican-like"}
ANC_LABEL   = {"NAT": "Amerindigenous", "EUR": "European", "AFR": "African"}
ANC_SHORT   = {"NAT": "NAT", "EUR": "EUR", "AFR": "AFR"}
ANC_ORDER   = ["NAT", "EUR", "AFR"]


def read_set(d, fn="accuracy_summary.tsv"):
    p = REPO / "results" / d / fn
    return read_tsv(p) if p.exists() else []


ALL = []          # (method, density, cohort, row) for every scored combo
for _m, _d, _c, _dir in SETS:
    rows = read_set(_dir)
    if not rows:
        print(f"note: no {_dir}/accuracy_summary.tsv yet -- skipped")
        continue
    for _r in rows:
        ALL.append((_m, _d, _c, _r))


# ------------------------------------------------- derived, prevalence-free metrics
def arm_totals():
    """Scored total N and pooled TP per arm = (method, density, cohort, panel).

    N is the sum of the three ancestries' truth counts. Two invariants are
    checked rather than assumed, because the whole TN derivation rests on them:
    TP + FN == that ancestry's truth count, and sum(FP) == sum(FN) across the
    three ancestries (every call lands in exactly one class).
    """
    T = {}
    for m, d, c, r in ALL:
        tp, fp, fn = int(r["tp"]), int(r["fp"]), int(r["fn"])
        truth = int(r["total_sites"])
        if tp + fn != truth:
            print(f"WARNING: {m} {d} {c} {r['panel']} {r['ancestry']}: "
                  f"tp+fn={tp + fn} but total_sites={truth} -- "
                  "specificity and balanced accuracy left blank for this arm")
        k = (m, d, c, r["panel"])
        t = T.setdefault(k, {"n": 0, "tp": 0, "fp": 0, "fn": 0, "ok": True})
        t["n"] += truth; t["tp"] += tp; t["fp"] += fp; t["fn"] += fn
        if tp + fn != truth:
            t["ok"] = False
    for k, t in T.items():
        if t["fp"] != t["fn"]:
            print(f"WARNING: {k}: sum(fp)={t['fp']} != sum(fn)={t['fn']} -- "
                  "not a clean 3-class partition, prevalence-free metrics "
                  "left blank for this arm")
            t["ok"] = False
    return T


TOT = arm_totals()


def derive(method, density, cohort, r):
    """Per-ancestry metrics for one row, prevalence-free ones included.

    Returns a dict of floats; the prevalence-free entries are None when the
    arm failed the partition checks above.
    """
    tp, fp, fn = int(r["tp"]), int(r["fp"]), int(r["fn"])
    t = TOT[(method, density, cohort, r["panel"])]
    out = {
        "recall":    float(r["weighted_recall"]),
        "precision": float(r["weighted_precision"]),
        "f1":        float(r["weighted_f1"]),
        "share":     (tp + fn) / t["n"] if t["n"] else None,
        "overall_accuracy": t["tp"] / t["n"] if t["n"] else None,
        "specificity": None, "fpr": None, "bal_acc": None, "tn": None,
    }
    if t["ok"]:
        tn = t["n"] - tp - fp - fn
        out["tn"] = tn
        if tn + fp:
            out["specificity"] = tn / (tn + fp)
            out["fpr"] = fp / (tn + fp)
            out["bal_acc"] = (out["recall"] + out["specificity"]) / 2
    return out


def f4(v):
    return "" if v is None else f"{v:.4f}"


def f3(v):
    # Four decimals in the rendered tables: at three, Homog. 0.9440 and
    # +50 MXB 0.9439 both print "0.944" and only one is bolded as the best,
    # which reads as a mistake.
    return "—" if v is None else f"{v:.4f}"


# ---------------------------------------------------------------- full TSV
def write_full():
    fieldnames = ["method", "density", "cohort", "panel_key", "panel_label",
                  "ancestry", "n_haps", "n_truth_calls", "share_of_genome",
                  "tp", "fp", "fn", "tn",
                  "recall", "recall_lo", "recall_hi",
                  "precision", "precision_lo", "precision_hi",
                  "f1", "f1_lo", "f1_hi",
                  "specificity", "false_positive_rate", "balanced_accuracy",
                  "arm_per_site_accuracy"]
    n = 0
    with open(OUT_T / "publication_table_full.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for method, density, cohort, r in ALL:
            m = derive(method, density, cohort, r)
            w.writerow(dict(
                method=method, density=density,
                # The cohort is the SET's, not the track column's: each cohort
                # is scored on its own now, so every row of a set is that
                # cohort (its track is NAT for Brasa, NATMXB for MexLike).
                cohort=cohort,
                panel_key=r["panel"],
                panel_label=PANEL_LABEL.get(r["panel"], r["panel"]),
                ancestry=ANC_LABEL.get(r["ancestry"], r["ancestry"]),
                n_haps=r["n_haps_chr"],
                n_truth_calls=r["total_sites"],
                share_of_genome=f4(m["share"]),
                tp=r["tp"], fp=r["fp"], fn=r["fn"],
                tn=("" if m["tn"] is None else m["tn"]),
                recall=f4(m["recall"]),
                recall_lo=f4(float(r["recall_lo"]) if r.get("recall_lo") else None),
                recall_hi=f4(float(r["recall_hi"]) if r.get("recall_hi") else None),
                precision=f4(m["precision"]),
                precision_lo=f4(float(r["precision_lo"]) if r.get("precision_lo") else None),
                precision_hi=f4(float(r["precision_hi"]) if r.get("precision_hi") else None),
                f1=f4(m["f1"]),
                f1_lo=f4(float(r["f1_lo"]) if r.get("f1_lo") else None),
                f1_hi=f4(float(r["f1_hi"]) if r.get("f1_hi") else None),
                specificity=f4(m["specificity"]),
                false_positive_rate=f4(m["fpr"]),
                balanced_accuracy=f4(m["bal_acc"]),
                arm_per_site_accuracy=f4(m["overall_accuracy"]),
            )); n += 1
    print(f"wrote {OUT_T / 'publication_table_full.tsv'} ({n} rows)")


# ------------------------------------------------- per-arm per-site accuracy
def write_overall():
    """One row per arm: the fraction of all calls that are right.

    This is the number least affected by how much of the genome each ancestry
    is, because it is not conditioned on a class at all -- but it is still
    prevalence-WEIGHTED, so an arm is flattered by whichever ancestry happens
    to dominate its genome. Use balanced accuracy in the per-ancestry table for
    a comparison that is free of both effects.
    """
    fieldnames = ["method", "density", "cohort", "panel_key", "panel_label",
                  "n_calls_scored", "n_correct", "per_site_accuracy",
                  "mean_balanced_accuracy"]
    rows = []
    for (method, density, cohort, panel), t in TOT.items():
        bal = [derive(method, density, cohort, r)["bal_acc"]
               for m2, d2, c2, r in ALL
               if (m2, d2, c2, r["panel"]) == (method, density, cohort, panel)]
        bal = [b for b in bal if b is not None]
        rows.append(dict(
            method=method, density=density, cohort=cohort, panel_key=panel,
            panel_label=PANEL_LABEL.get(panel, panel),
            n_calls_scored=t["n"], n_correct=t["tp"],
            per_site_accuracy=f4(t["tp"] / t["n"] if t["n"] else None),
            mean_balanced_accuracy=f4(sum(bal) / len(bal) if bal else None),
        ))
    order = {k: i for i, (k, _) in enumerate(PANEL_ORDER)}
    rows.sort(key=lambda r: (r["cohort"], r["method"], r["density"],
                             order.get(r["panel_key"], 99)))
    with open(OUT_T / "publication_table_overall.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"wrote {OUT_T / 'publication_table_overall.tsv'} ({len(rows)} rows)")


# ------------------------------------------------- headline per-ancestry table
HEADLINE_PANEL = "NAT_HOMOG"      # the best-performing panel for RFMix
HEADLINE_METHOD = "RFMix"


def ancestry_rows(method=HEADLINE_METHOD, panel=HEADLINE_PANEL):
    """One row per (density, cohort, ancestry) for one method and panel."""
    idx = {(d, c, r["ancestry"]): (m, d, c, r)
           for m, d, c, r in ALL if m == method and r["panel"] == panel}
    out = []
    for density in ("WGS", "GSA_chip"):
        for cohort in ("Brazilian-like", "Mexican-like"):
            for anc in ANC_ORDER:
                hit = idx.get((density, cohort, anc))
                if hit is None:
                    continue
                m, d, c, r = hit
                vals = derive(m, d, c, r)
                out.append(dict(density=density, cohort=cohort,
                                ancestry=anc, panel=panel, **vals))
    return out


def write_ancestry_tsv(rows):
    fieldnames = ["density", "cohort", "ancestry", "panel", "share_of_genome",
                  "recall", "precision", "f1", "specificity",
                  "false_positive_rate", "balanced_accuracy",
                  "arm_per_site_accuracy"]
    with open(OUT_T / "publication_table_ancestry.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(dict(
                density=r["density"], cohort=r["cohort"],
                ancestry=ANC_LABEL[r["ancestry"]], panel=r["panel"],
                share_of_genome=f4(r["share"]),
                recall=f4(r["recall"]), precision=f4(r["precision"]),
                f1=f4(r["f1"]), specificity=f4(r["specificity"]),
                false_positive_rate=f4(r["fpr"]),
                balanced_accuracy=f4(r["bal_acc"]),
                arm_per_site_accuracy=f4(r["overall_accuracy"]),
            ))
    print(f"wrote {OUT_T / 'publication_table_ancestry.tsv'} ({len(rows)} rows)")


# -------------------------------------------------- method comparison (NAT only)
def write_method_tsv():
    """RFMix against FLARE on the Indigenous American track, the comparison the
    rerun added. One row per (cohort, density, panel)."""
    idx = {(m, d, c, r["panel"]): (m, d, c, r)
           for m, d, c, r in ALL if r["ancestry"] == "NAT"}
    fieldnames = ["cohort", "density", "panel_key", "panel_label",
                  "RFMix_recall", "RFMix_precision", "RFMix_f1", "RFMix_bal_acc",
                  "FLARE_recall", "FLARE_precision", "FLARE_f1", "FLARE_bal_acc",
                  "f1_difference_RFMix_minus_FLARE"]
    with open(OUT_T / "publication_table_method.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        n = 0
        for cohort in ("Brazilian-like", "Mexican-like"):
            for density in ("WGS", "GSA_chip"):
                for panel_key, panel_lbl in PANEL_ORDER:
                    a = idx.get(("RFMix", density, cohort, panel_key))
                    b = idx.get(("FLARE", density, cohort, panel_key))
                    if a is None and b is None:
                        continue
                    row = {k: "" for k in fieldnames}
                    row.update(cohort=cohort, density=density,
                               panel_key=panel_key, panel_label=panel_lbl)
                    for tag, hit in (("RFMix", a), ("FLARE", b)):
                        if hit is None:
                            continue
                        v = derive(*hit)
                        row[f"{tag}_recall"]    = f4(v["recall"])
                        row[f"{tag}_precision"] = f4(v["precision"])
                        row[f"{tag}_f1"]        = f4(v["f1"])
                        row[f"{tag}_bal_acc"]   = f4(v["bal_acc"])
                    if a is not None and b is not None:
                        row["f1_difference_RFMix_minus_FLARE"] = \
                            f"{derive(*a)['f1'] - derive(*b)['f1']:+.4f}"
                    w.writerow(row); n += 1
    print(f"wrote {OUT_T / 'publication_table_method.tsv'} ({n} rows)")


# -------------------------------------------------- panel vs baseline (Wilcoxon)
def write_baseline_tsv():
    """Each panel against NAT_HGDP, paired by (chromosome x haplotype) block:
    the mean difference in per-block recall, with Bonferroni-corrected p."""
    fieldnames = ["method", "density", "cohort", "panel_key", "panel_label",
                  "ancestry", "n_blocks", "baseline_mean", "panel_mean",
                  "difference", "wilcoxon_p", "bonferroni_p", "significance"]
    with open(OUT_T / "publication_table_panel_vs_baseline.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        n = 0
        for method, density, cohort, d in SETS:
            for r in read_set(d, "panel_vs_baseline.tsv"):
                w.writerow(dict(
                    method=method, density=density, cohort=cohort,
                    panel_key=r["panel"],
                    panel_label=PANEL_LABEL.get(r["panel"], r["panel"]),
                    ancestry=ANC_LABEL.get(r["ancestry"], r["ancestry"]),
                    n_blocks=r.get("n", ""),
                    baseline_mean=r.get("base_mean", ""),
                    panel_mean=r.get("alt_mean", ""),
                    difference=r.get("delta", ""),
                    wilcoxon_p=r.get("wilcox_p", ""),
                    bonferroni_p=r.get("bonferroni_p", ""),
                    significance=r.get("signif", ""),
                )); n += 1
    print(f"wrote {OUT_T / 'publication_table_panel_vs_baseline.tsv'} ({n} rows)")


# ---------------------------------------------------------------- AMR by panel
def build_amr_rows(method="RFMix"):
    """One row per (panel, cohort) with both densities side by side, AMR only."""
    idx = {(m, d, c, r["panel"]): (m, d, c, r)
           for m, d, c, r in ALL if r["ancestry"] == "NAT" and m == method}
    out = []
    for panel_key, panel_lbl in PANEL_ORDER:
        for cohort in ("Brazilian-like", "Mexican-like"):
            row = dict(panel=panel_lbl, cohort=cohort)
            for density, tag in (("WGS", "WGS"), ("GSA_chip", "chip")):
                hit = idx.get((method, density, cohort, panel_key))
                v = derive(*hit) if hit else None
                for metric in ("recall", "precision", "f1", "bal_acc"):
                    row[f"{tag}_{metric}"] = (v[metric] if v else None)
            out.append(row)
    return out


def write_amr_tsv(rows):
    metrics = ("recall", "precision", "f1", "bal_acc")
    fieldnames = (["panel", "cohort"] +
                  [f"{t}_{m}" for t in ("WGS", "chip") for m in metrics])
    with open(OUT_T / "publication_table_amr.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: (r[k] if k in ("panel", "cohort") else f4(r[k]))
                        for k in fieldnames})
    print(f"wrote {OUT_T / 'publication_table_amr.tsv'} ({len(rows)} rows)")


# ---------------------------------------------------------------- generic renderer
def render_table(stem, corner, banners, col_headers, col_w, bands, footer,
                 fig_w=13.0):
    """Draw a banded table and save it as PNG and SVG.

    corner      text for the top-left cell, spanning the label columns
    banners     [(first_col, last_col_exclusive, label, colour)] for the top row
    col_headers one string per column; the label columns come first
    col_w       column widths, summing to 1
    bands       [(band_label, [row,...])] where a row is
                {"cells": [str, ...], "bold": [bool, ...]}
    footer      italic caption under the table
    """
    HDR_BG = "#D6E6EE"
    BAND_BG = ["#F0F6FA", "#FFF3E9", "#F3F1F7"]   # one per band, cycled
    BOLD_C = "#B34A17"
    n_cols = len(col_headers)
    assert len(col_w) == n_cols, f"{len(col_w)} widths for {n_cols} columns"
    assert abs(sum(col_w) - 1.0) < 1e-6, f"col_w sums to {sum(col_w)}"
    col_x = [sum(col_w[:i]) for i in range(n_cols + 1)]

    HEAD1, HEAD2, BANDH = 1.35, 1.20, 1.15
    n_data = sum(len(rs) for _, rs in bands)
    heights = [HEAD1, HEAD2]
    for _, rs in bands:
        heights += [BANDH] + [1.0] * len(rs)
    unit = 1.0 / sum(heights)
    heights = [h * unit for h in heights]
    top = [1.0 - sum(heights[:i]) for i in range(len(heights) + 1)]

    def y(i):
        return top[i] - heights[i]

    fig_h = 0.40 * (n_data + 1.5 * len(bands) + 2.5) + 1.3
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=200)
    ax.set_xlim(0, 1); ax.set_ylim(-0.03, 1.02); ax.axis("off")

    # header row 1: corner + cohort banners
    h = heights[0]
    first_data_col = banners[0][0]
    ax.add_patch(plt.Rectangle((0, y(0)), col_x[first_data_col], h,
                               facecolor=NAVY, edgecolor="none"))
    ax.text(col_x[first_data_col] / 2, y(0) + h / 2, corner,
            ha="center", va="center", color="white", fontsize=11.5,
            fontweight="bold")
    for c0, c1, label, colour in banners:
        ax.add_patch(plt.Rectangle((col_x[c0], y(0)), col_x[c1] - col_x[c0], h,
                                   facecolor=colour, edgecolor="none"))
        ax.text((col_x[c0] + col_x[c1]) / 2, y(0) + h / 2, label,
                ha="center", va="center", color="white", fontsize=12.5,
                fontweight="bold")

    # header row 2: column names
    h = heights[1]
    for c in range(n_cols):
        ax.add_patch(plt.Rectangle((col_x[c], y(1)), col_w[c], h,
                                   facecolor=HDR_BG, edgecolor="white",
                                   linewidth=0.5))
        ax.text(col_x[c] + col_w[c] / 2, y(1) + h / 2, col_headers[c],
                ha="center", va="center", fontsize=10.5, fontweight="bold",
                color=NAVY)

    i = 2
    band_rule_y = []
    for b, (band_label, rs) in enumerate(bands):
        h = heights[i]
        ax.add_patch(plt.Rectangle((0, y(i)), 1.0, h,
                                   facecolor=NAVY, edgecolor="none"))
        ax.text(0.012, y(i) + h / 2, band_label, ha="left", va="center",
                color="white", fontsize=11, fontweight="bold")
        band_rule_y.append(y(i))
        i += 1
        bg = BAND_BG[b % len(BAND_BG)]
        for r in rs:
            hh = heights[i]
            ax.add_patch(plt.Rectangle((0, y(i)), 1.0, hh,
                                       facecolor=bg, edgecolor="none"))
            for c in range(n_cols):
                bold = r["bold"][c]
                ha = "left" if c < first_data_col else "center"
                xt = (col_x[c] + 0.008) if ha == "left" else col_x[c] + col_w[c] / 2
                ax.text(xt, y(i) + hh / 2, r["cells"][c], ha=ha, va="center",
                        fontsize=10.5 if bold else 10,
                        fontweight="bold" if bold else "normal",
                        color=BOLD_C if bold else "#111")
            i += 1

    for yy in band_rule_y:
        ax.plot([0, 1], [yy, yy], color=NAVY, lw=0.8)
    for c0, _, _, _ in banners[1:]:
        ax.plot([col_x[c0], col_x[c0]], [y(1), 0], color=NAVY, lw=0.8)

    ax.text(0, -0.03, footer, transform=ax.transAxes, ha="left", va="top",
            fontsize=9, color="#555", style="italic")

    for ext in ("png", "svg"):
        out = OUT_P / f"{stem}.{ext}"
        fig.savefig(out, bbox_inches="tight", pad_inches=0.15)
        print(f"wrote {out}")
    plt.close(fig)


# ---------------------------------------------------------------- rendered: by panel
def render_amr(rows):
    metrics = ("recall", "precision", "f1", "bal_acc")
    mlabels = ("Recall", "Prec.", "F1", "Bal. acc.")
    # best value per (density, cohort, metric)
    best = {}
    for tag in ("WGS", "chip"):
        for cohort in ("Brazilian-like", "Mexican-like"):
            for metric in metrics:
                vals = [r[f"{tag}_{metric}"] for r in rows
                        if r["cohort"] == cohort and r[f"{tag}_{metric}"] is not None]
                if vals:
                    best[(tag, cohort, metric)] = max(vals)

    def band(tag):
        out = []
        for _, panel_lbl in PANEL_ORDER:
            br = next((r for r in rows if r["cohort"] == "Brazilian-like"
                       and r["panel"] == panel_lbl), None)
            mx = next((r for r in rows if r["cohort"] == "Mexican-like"
                       and r["panel"] == panel_lbl), None)
            cells, bold = [panel_lbl], [False]
            empty = True
            for cohort, src in (("Brazilian-like", br), ("Mexican-like", mx)):
                for metric in metrics:
                    v = src[f"{tag}_{metric}"] if src else None
                    cells.append(f3(v))
                    bold.append(v is not None
                                and best.get((tag, cohort, metric)) == v)
                    if v is not None:
                        empty = False
            if not empty:
                out.append({"cells": cells, "bold": bold})
        return out

    render_table(
        "publication_table_amr",
        "Indigenous American\n(AMR / NAT) accuracy",
        [(1, 5, "Brazilian-like cohort  ·  15% NAT", ORANGE),
         (5, 9, "Mexican-like cohort  ·  50% NAT", TEAL)],
        ["Reference panel"] + list(mlabels) * 2,
        [0.20] + [0.10] * 8,
        [("  Whole-genome sequencing", band("WGS")),
         ("  Genotyping array (Illumina GSA, unimputed)", band("chip"))],
        "RFMix v1.5.4 · 30 simulated individuals per cohort · all 22 autosomes · "
        "pooled over sites and haplotypes · best value per density × cohort × metric in bold orange.\n"
        "Bal. acc. = (recall + specificity)/2, which unlike precision and F1 does not move with how much "
        "of the genome the ancestry is. Panel sizes: HGDP 31, PEL 86, PEL+EAS 587, +25 MXB 56, Homog. 88, +50 MXB 81.",
        fig_w=13.5)


# ---------------------------------------------------------------- rendered: by ancestry
def render_ancestry(rows):
    metrics = ("recall", "precision", "f1", "bal_acc")
    mlabels = ("Recall", "Prec.", "F1", "Bal. acc.")
    idx = {(r["density"], r["cohort"], r["ancestry"]): r for r in rows}

    def band(density):
        # Flag only a precision cell that is both the worst in its block and
        # genuinely low -- that is the base-rate case the footer explains. A
        # flat "< 0.95" rule also caught Mexican-like EUR at array density,
        # which is not that story.
        worst = {}
        for cohort in ("Brazilian-like", "Mexican-like"):
            vals = [idx[(density, cohort, a)]["precision"] for a in ANC_ORDER
                    if (density, cohort, a) in idx
                    and idx[(density, cohort, a)]["precision"] is not None]
            if vals and min(vals) < 0.95:
                worst[cohort] = min(vals)

        out = []
        for anc in ANC_ORDER:
            cells = [ANC_SHORT[anc]]
            bold = [False]
            empty = True
            for cohort in ("Brazilian-like", "Mexican-like"):
                r = idx.get((density, cohort, anc))
                cells.append(f"{r['share']:.1%}" if r else "—")
                bold.append(False)
                for metric in metrics:
                    v = r[metric] if r else None
                    cells.append(f3(v))
                    bold.append(metric == "precision" and v is not None
                                and worst.get(cohort) == v)
                    if v is not None:
                        empty = False
            if not empty:
                out.append({"cells": cells, "bold": bold})
        return out

    acc = {}
    for density in ("WGS", "GSA_chip"):
        for cohort in ("Brazilian-like", "Mexican-like"):
            r = idx.get((density, cohort, "NAT"))
            if r:
                acc[(density, cohort)] = r["overall_accuracy"]

    def band_label(density, pretty):
        bits = [f"{c.split('-')[0]} {acc[(density, c)]:.3f}"
                for c in ("Brazilian-like", "Mexican-like")
                if (density, c) in acc]
        return f"  {pretty}" + (f"   —   per-site accuracy: {', '.join(bits)}"
                                if bits else "")

    # Quote the error rates from THIS table's panel, not from the baseline one.
    def _fpr(cohort):
        r = idx.get(("WGS", cohort, "AFR"))
        return None if r is None else r["fpr"]

    fb, fm = _fpr("Brazilian-like"), _fpr("Mexican-like")
    rates = (f"({fm:.2%} against {fb:.2%}) " if fb is not None and fm is not None else "")

    render_table(
        "publication_table_ancestry",
        "Accuracy by\nancestry",
        [(1, 6, "Brazilian-like cohort", ORANGE),
         (6, 11, "Mexican-like cohort", TEAL)],
        ["Ancestry"] + (["% genome"] + list(mlabels)) * 2,
        [0.12] + [0.088] * 10,
        [(band_label("WGS", "Whole-genome sequencing"), band("WGS")),
         (band_label("GSA_chip", "Genotyping array (Illumina GSA, unimputed)"),
          band("GSA_chip"))],
        "RFMix v1.5.4 on the homogeneous reference panel (88 Indigenous American genomes) · "
        "30 simulated individuals per cohort · all 22 autosomes.\n"
        "The bold precision cells are the base-rate effect, not a worse caller: at whole-genome density the "
        f"Mexican-like run makes FEWER African errors per non-African call {rates}than the Brazilian-like one,\n"
        "but African ancestry is 5% of that genome instead of 25%, so a larger share of its African calls are wrong. "
        "Recall, specificity and balanced accuracy do not move with prevalence; precision and F1 do.",
        fig_w=14.5)


if __name__ == "__main__":
    if not ALL:
        raise SystemExit("no accuracy_summary.tsv found under results/ -- nothing to do")
    write_full()
    write_overall()
    write_method_tsv()
    write_baseline_tsv()
    anc = ancestry_rows()
    write_ancestry_tsv(anc)
    render_ancestry(anc)
    amr = build_amr_rows()
    write_amr_tsv(amr)
    render_amr(amr)
