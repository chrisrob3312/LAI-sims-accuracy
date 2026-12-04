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
    # method, density, admixture MODEL, results directory
    #
    # The directory fixes the admixture model, NOT the donor set. Each row
    # inside carries a `track` column naming the Indigenous American donors it
    # was simulated from, and a directory can hold more than one track: that is
    # how the August pilot was laid out, and it is how the 2 x 2 fill-in run
    # (Brasa + NATMXB, MexLike + NAT) comes back. A "cell" below is therefore
    # (model, track), never the directory alone.
    ("RFMix", "WGS",      "Brasa",   "accuracy_pilot"),
    ("RFMix", "GSA_chip", "Brasa",   "accuracy_pilot_chip_gsa"),
    ("FLARE", "WGS",      "Brasa",   "accuracy_pilot_flare"),
    ("FLARE", "GSA_chip", "Brasa",   "accuracy_pilot_flare_chip_gsa"),
    ("RFMix", "WGS",      "MexLike", "accuracy_pilot_MexLike"),
    ("RFMix", "GSA_chip", "MexLike", "accuracy_pilot_chip_gsa_MexLike"),
    ("FLARE", "WGS",      "MexLike", "accuracy_pilot_flare_MexLike"),
    ("FLARE", "GSA_chip", "MexLike", "accuracy_pilot_flare_chip_gsa_MexLike"),
]

# The 2 x 2 the rerun was designed to fill: admixture model down, Indigenous
# American donor set across. Until the fill-in run lands only the diagonal is
# populated, which is exactly why ancestry fraction and donor composition
# cannot be separated from the current data.
MODEL_LABEL = {"Brasa": "Brazilian-like", "MexLike": "Mexican-like"}
MODEL_SHARE = {"Brasa": "15% AMR", "MexLike": "50% AMR"}
TRACK_LABEL = {"NAT": "HGDP donors", "NATMXB": "+ MXB donors"}
MODEL_ORDER = ["Brasa", "MexLike"]
TRACK_ORDER = ["NAT", "NATMXB"]
MODEL_COLOUR = {"Brasa": ORANGE, "MexLike": TEAL}


def cell_label(cell, short=False):
    model, track = cell
    if short:
        return f"{MODEL_LABEL[model]} / {TRACK_LABEL[track]}"
    return f"{MODEL_LABEL[model]} ({MODEL_SHARE[model]}) · {TRACK_LABEL[track]}"

PANEL_ORDER = [
    ("NAT_HGDP",         "HGDP + 1KG"),
    ("NAT_PEL",          "+ PEL (Peru)"),
    ("NAT_PEL_EAS",      "+ PEL + EAS"),
    ("NAT_HGDPMXB",      "+ 25 MXB"),
    ("NAT_HOMOG",        "Homog. Q≥0.94"),
    ("NAT_HGDPMXB_FULL", "+ 50 MXB"),
]
PANEL_LABEL = dict(PANEL_ORDER)
ANC_LABEL   = {"NAT": "Amerindigenous", "EUR": "European", "AFR": "African"}
ANC_SHORT   = {"NAT": "NAT", "EUR": "EUR", "AFR": "AFR"}
ANC_ORDER   = ["NAT", "EUR", "AFR"]


def read_set(d, fn="accuracy_summary.tsv"):
    p = REPO / "results" / d / fn
    return read_tsv(p) if p.exists() else []


# (method, density, cell, row) for every scored combo, where cell is
# (model, track) read off the row -- NOT the directory. A directory holding
# two tracks produces two cells, which is what the 2 x 2 fill-in run gives.
ALL = []
_unknown = set()
for _m, _d, _model, _dir in SETS:
    rows = read_set(_dir)
    if not rows:
        print(f"note: no {_dir}/accuracy_summary.tsv yet -- skipped")
        continue
    for _r in rows:
        _track = _r.get("track", "")
        if _track not in TRACK_LABEL:
            _unknown.add((_dir, _track))
            continue
        ALL.append((_m, _d, (_model, _track), _r))
for _dir, _track in sorted(_unknown):
    print(f"WARNING: {_dir} has rows with track={_track!r}, which is not "
          f"NAT or NATMXB -- those rows are ignored")

# Every (model, track) combination actually present, in a stable order.
CELLS = [c for c in ((m, t) for m in MODEL_ORDER for t in TRACK_ORDER)
         if any(cell == c for _, _, cell, _ in ALL)]
if ALL:
    print("cells present: " + ", ".join(cell_label(c, short=True) for c in CELLS))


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
    def _f(key):
        v = r.get(key, "")
        return float(v) if v not in ("", "NA", None) else None

    out = {
        "recall":    float(r["weighted_recall"]),
        "precision": float(r["weighted_precision"]),
        "f1":        float(r["weighted_f1"]),
        # Honorato-Mauer et al. 2025 (AJHG, PMID 39753130) report ancestry-
        # specific accuracy as TRUE POSITIVE RATE MEANS. TPR is recall, but
        # a mean over strata is not the pooled value: pooling weights a
        # haplotype-chromosome by how many sites of that ancestry it carries,
        # a mean does not. Both are reported so our numbers can be put next
        # to hers without a unit mismatch.
        "tpr_mean":  _f("macro_mean_recall_hapchr"),
        "tpr_sd":    _f("macro_sd_recall_hapchr"),
        "n_strata":  _f("n_hapchr_strata"),
        # the block bootstrap's interval on the POOLED recall (B = 1,000)
        "recall_lo": _f("recall_lo"),
        "recall_hi": _f("recall_hi"),
        "share":     (tp + fn) / t["n"] if t["n"] else None,
        "overall_accuracy": t["tp"] / t["n"] if t["n"] else None,
        "specificity": None, "fpr": None, "bal_acc": None, "tn": None,
        "accuracy": None,
    }
    if t["ok"]:
        tn = t["n"] - tp - fp - fn
        out["tn"] = tn
        # One-vs-rest per-site accuracy: the share of ALL calls this ancestry
        # gets right, counting correct rejections. Useful as a per-ancestry
        # companion to the arm-wide number, but for a rare ancestry it is
        # dominated by true negatives and runs close to 1 whatever happens --
        # balanced accuracy is the prevalence-free summary to compare on.
        out["accuracy"] = (tp + tn) / t["n"] if t["n"] else None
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
    fieldnames = ["method", "density", "model", "donors", "cohort", "panel_key", "panel_label",
                  "ancestry", "n_haps", "n_truth_calls", "share_of_genome",
                  "tp", "fp", "fn", "tn",
                  "recall", "recall_lo", "recall_hi",
                  "precision", "precision_lo", "precision_hi",
                  "f1", "f1_lo", "f1_hi",
                  "specificity", "false_positive_rate", "balanced_accuracy",
                  "per_site_accuracy_one_vs_rest", "arm_per_site_accuracy"]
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
                model=MODEL_LABEL[cohort[0]],
                    donors=TRACK_LABEL[cohort[1]],
                    cohort=cell_label(cohort, short=True),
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
                per_site_accuracy_one_vs_rest=f4(m["accuracy"]),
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
    fieldnames = ["method", "density", "model", "donors", "cohort", "panel_key", "panel_label",
                  "n_calls_scored", "n_correct", "per_site_accuracy",
                  "mean_balanced_accuracy"]
    rows = []
    for (method, density, cohort, panel), t in TOT.items():
        bal = [derive(method, density, cohort, r)["bal_acc"]
               for m2, d2, c2, r in ALL
               if (m2, d2, c2, r["panel"]) == (method, density, cohort, panel)]
        bal = [b for b in bal if b is not None]
        rows.append(dict(
            method=method, density=density, model=MODEL_LABEL[cohort[0]],
                    donors=TRACK_LABEL[cohort[1]],
                    cohort=cell_label(cohort, short=True), panel_key=panel,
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

# The four arms, in the order the rendered tables band them.
ARMS = [("RFMix", "WGS",      "RFMix  ·  whole-genome sequencing"),
        ("RFMix", "GSA_chip", "RFMix  ·  genotyping array (Illumina GSA, unimputed)"),
        ("FLARE", "WGS",      "FLARE  ·  whole-genome sequencing"),
        ("FLARE", "GSA_chip", "FLARE  ·  genotyping array (Illumina GSA, unimputed)")]

# Reference panels grouped by what they do to the HGDP baseline: the first
# four keep those genomes and add to them, the last two replace them.
PANEL_RENDER = ["NAT_HGDP", "NAT_HGDPMXB", "NAT_HGDPMXB_FULL", "NAT_HOMOG",
                "NAT_PEL", "NAT_PEL_EAS"]
PANEL_SHORT = {"NAT_HGDP": "HGDP  (n=31)",
               "NAT_HGDPMXB": "+ 25 MXB  (n=56)",
               "NAT_HGDPMXB_FULL": "+ 50 MXB  (n=81)",
               "NAT_HOMOG": "Homogeneous Q≥0.94  (n=88)",
               "NAT_PEL": "PEL only  (n=86)",
               "NAT_PEL_EAS": "PEL + EAS only  (n=587)"}

METRICS = ("recall", "precision", "f1", "bal_acc", "accuracy")
MLABELS = ("Recall", "Prec.", "F1", "Bal. acc.", "Accuracy")


def ancestry_rows(panel=HEADLINE_PANEL):
    """One row per (method, density, cohort, ancestry) for one panel."""
    out = []
    for method, density, _ in ARMS:
        for cohort in CELLS:
            for anc in ANC_ORDER:
                hit = next(((m, d, c, r) for m, d, c, r in ALL
                            if m == method and d == density and c == cohort
                            and r["panel"] == panel and r["ancestry"] == anc),
                           None)
                if hit is None:
                    continue
                # `cohort` stays the (model, track) tuple here: the renderers
                # index rows by it. Only the TSV writers turn it into labels.
                out.append(dict(method=method, density=density, cohort=cohort,
                                ancestry=anc, panel=panel, **derive(*hit)))
    return out


def write_ancestry_tsv(rows):
    fieldnames = ["method", "density", "model", "donors", "cohort", "ancestry", "panel",
                  "share_of_genome", "recall", "precision", "f1",
                  "specificity", "false_positive_rate", "balanced_accuracy",
                  "per_site_accuracy_one_vs_rest", "arm_per_site_accuracy"]
    with open(OUT_T / "publication_table_ancestry.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(dict(
                method=r["method"], density=r["density"], model=MODEL_LABEL[r["cohort"][0]],
                donors=TRACK_LABEL[r["cohort"][1]],
                cohort=cell_label(r["cohort"], short=True),
                ancestry=ANC_LABEL[r["ancestry"]], panel=r["panel"],
                share_of_genome=f4(r["share"]),
                recall=f4(r["recall"]), precision=f4(r["precision"]),
                f1=f4(r["f1"]), specificity=f4(r["specificity"]),
                false_positive_rate=f4(r["fpr"]),
                balanced_accuracy=f4(r["bal_acc"]),
                per_site_accuracy_one_vs_rest=f4(r["accuracy"]),
                arm_per_site_accuracy=f4(r["overall_accuracy"]),
            ))
    print(f"wrote {OUT_T / 'publication_table_ancestry.tsv'} ({len(rows)} rows)")


# -------------------------------------------------- method comparison (NAT only)
def write_method_tsv():
    """RFMix against FLARE on the Indigenous American track, the comparison the
    rerun added. One row per (cohort, density, panel)."""
    idx = {(m, d, c, r["panel"]): (m, d, c, r)
           for m, d, c, r in ALL if r["ancestry"] == "NAT"}
    fieldnames = ["model", "donors", "cohort", "density", "panel_key", "panel_label",
                  "RFMix_recall", "RFMix_precision", "RFMix_f1", "RFMix_bal_acc",
                  "FLARE_recall", "FLARE_precision", "FLARE_f1", "FLARE_bal_acc",
                  "f1_difference_RFMix_minus_FLARE"]
    with open(OUT_T / "publication_table_method.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        n = 0
        for cohort in CELLS:
            for density in ("WGS", "GSA_chip"):
                for panel_key, panel_lbl in PANEL_ORDER:
                    a = idx.get(("RFMix", density, cohort, panel_key))
                    b = idx.get(("FLARE", density, cohort, panel_key))
                    if a is None and b is None:
                        continue
                    row = {k: "" for k in fieldnames}
                    row.update(model=MODEL_LABEL[cohort[0]],
                    donors=TRACK_LABEL[cohort[1]],
                    cohort=cell_label(cohort, short=True), density=density,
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
    fieldnames = ["method", "density", "model", "donors", "cohort", "panel_key", "panel_label",
                  "ancestry", "n_blocks", "baseline_mean", "panel_mean",
                  "difference", "wilcoxon_p", "bonferroni_p", "significance"]
    with open(OUT_T / "publication_table_panel_vs_baseline.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        n = 0
        # SETS carries the MODEL; the cell comes from each row's track, the
        # same rule the summary loader uses, so a directory holding two tracks
        # produces two sets of comparisons rather than one mislabelled set.
        for method, density, model, d in SETS:
            for r in read_set(d, "panel_vs_baseline.tsv"):
                track = r.get("track", "")
                if track not in TRACK_LABEL:
                    continue
                # accuracy_v2.R enumerates every track whose TRUTH files exist
                # and writes an n=0 / NA row when that track has no calls yet.
                # The 2 x 2 fill-in run creates NATMXB truth for Brasa before
                # its callers finish, so those placeholder rows appear in the
                # middle of the run. They are not comparisons; drop them.
                if r.get("n", "") in ("", "0", "NA") or r.get("delta", "") in ("", "NA"):
                    continue
                cohort = (model, track)
                w.writerow(dict(
                    method=method, density=density, model=MODEL_LABEL[model],
                    donors=TRACK_LABEL[track],
                    cohort=cell_label(cohort, short=True),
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



# ---------------------------------------------------------------- generic renderer
def render_table(stem, corner, banners, col_headers, col_w, bands, footer,
                 fig_w=13.0, row_h=1.0):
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
        heights += [BANDH] + [row_h] * len(rs)
    unit = 1.0 / sum(heights)
    heights = [h * unit for h in heights]
    top = [1.0 - sum(heights[:i]) for i in range(len(heights) + 1)]

    def y(i):
        return top[i] - heights[i]

    fig_h = 0.40 * (n_data * row_h + 1.5 * len(bands) + 2.5) + 1.3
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




# ----------------------------------------------- shared row builders
def _metric_cells(v, flag=None):
    """Five metric cells for one (arm, cohort) and their bold flags."""
    cells, bold = [], []
    for metric in METRICS:
        x = v[metric] if v else None
        cells.append(f3(x))
        bold.append(bool(flag and x is not None and flag(metric, x)))
    return cells, bold


def cell_groups():
    """How to split the cells across rendered tables.

    Five metric columns per cell is already wide at two cells. Once the 2 x 2
    fill-in run lands there are four, and 21 columns will not render legibly,
    so the tables split by admixture model: each one then shows that model's
    two donor sets side by side, which is the comparison the 2 x 2 exists to
    make. With two cells or fewer nothing changes.
    """
    if len(CELLS) <= 2:
        return [("", CELLS)]
    out = []
    for model in MODEL_ORDER:
        group = [c for c in CELLS if c[0] == model]
        if group:
            out.append((f"_{model.lower()}", group))
    return out


def _render_banded(stem, corner, row_label_header, row_keys, row_label,
                   lookup, best_by, footer, fig_w, col0=0.21, cells=None):
    """Four arm bands x the given rows, five metrics per cell.

    lookup(method, density, cell, row_key) -> metrics dict or None
    best_by(method, density, cell) -> {metric: value to bold} or None
    """
    cells_shown = CELLS if cells is None else cells
    bands = []
    for method, density, band_label in ARMS:
        best = {c: (best_by(method, density, c) or {}) for c in cells_shown}
        rows = []
        for key in row_keys:
            crow, bold = [row_label(key)], [False]
            empty = True
            for cohort in cells_shown:
                v = lookup(method, density, cohort, key)
                c, b = _metric_cells(
                    v, flag=lambda m, x, _c=cohort: best[_c].get(m) == x)
                crow += c; bold += b
                if v:
                    empty = False
            if not empty:
                rows.append({"cells": crow, "bold": bold})
        if rows:
            bands.append((f"  {band_label}", rows))
    if not bands:
        print(f"note: nothing to render for {stem}")
        return

    n_metrics = len(METRICS)
    n_cells = len(cells_shown)
    w = (1.0 - col0) / (n_cells * n_metrics)
    # One banner per cell, coloured by its admixture model. With the 2 x 2
    # split above, a table's banners are the two donor sets of one model, so
    # the banner says which donors rather than which cohort.
    banners = []
    one_model = len({c[0] for c in cells_shown}) == 1
    for i, c in enumerate(cells_shown):
        label = TRACK_LABEL[c[1]] if one_model else cell_label(c, short=True)
        banners.append((1 + i * n_metrics, 1 + (i + 1) * n_metrics,
                        label, MODEL_COLOUR[c[0]]))
    if one_model:
        # The corner is two lines high, so replace it rather than prepend --
        # the row-label header already says what the rows are.
        corner = f"{MODEL_LABEL[cells_shown[0][0]]}\ncohort"
    render_table(
        stem, corner, banners,
        [row_label_header] + list(MLABELS) * n_cells,
        [col0] + [w] * (n_cells * n_metrics),
        bands, footer, fig_w=fig_w + 2.0 * max(0, n_cells - 2))


_METRIC_NOTE = (
    "Recall = TP/(TP+FN) and specificity = TN/(TN+FP) do not move with how much of the genome an ancestry is; "
    "balanced accuracy is their mean. Precision = TP/(TP+FP) and F1 do move with it.\n"
    "Accuracy is the one-vs-rest per-site figure, (TP+TN)/N -- for an ancestry that is a small share of the "
    "genome it is dominated by correct rejections and sits near 1 whatever happens, so compare on balanced accuracy."
)


# ---------------------------------------------------- rendered: by ancestry
def render_ancestry(rows):
    idx = {(r["method"], r["density"], r["cohort"], r["ancestry"]): r
           for r in rows}

    def lookup(method, density, cohort, anc):
        return idx.get((method, density, cohort, anc))

    def best_by(method, density, cohort):
        # Nothing is "best" across ancestries -- they are different problems.
        return None

    acc = {}
    for method, density, _ in ARMS:
        for cohort in CELLS:
            r = idx.get((method, density, cohort, "NAT"))
            if r:
                acc[(method, density, cohort)] = r["overall_accuracy"]

    for suffix, group in cell_groups():
        _render_banded(
            "publication_table_ancestry" + suffix,
        "Accuracy by\nancestry",
        "Ancestry", ANC_ORDER, lambda a: ANC_SHORT[a],
        lookup, best_by,
        "All four arms on the homogeneous reference panel (88 Indigenous American genomes) · RFMix v1.5.4 and "
        "FLARE · 30 simulated individuals per cohort · all 22 autosomes.\n" + _METRIC_NOTE + "\n"
        "Genome shares: Brazilian-like NAT 14.9%, EUR 60.3%, AFR 24.8%; Mexican-like NAT 50.5%, EUR 44.3%, AFR 5.2%. "
        "RFMix and FLARE are NOT scored on the same sites (see the caption file).",
            fig_w=15.5, cells=group)


# -------------------------------------------------------- rendered: by panel
def render_panel(method_rows):
    idx = {(r["method"], r["density"], r["cohort"], r["panel_key"]): r
           for r in method_rows}

    def lookup(method, density, cohort, panel):
        return idx.get((method, density, cohort, panel))

    def best_by(method, density, cohort):
        out = {}
        for metric in METRICS:
            vals = [idx[(method, density, cohort, p)][metric]
                    for p in PANEL_RENDER
                    if (method, density, cohort, p) in idx
                    and idx[(method, density, cohort, p)][metric] is not None]
            if vals:
                out[metric] = max(vals)
        return out

    for suffix, group in cell_groups():
        _render_banded(
            "publication_table_panel" + suffix,
        "Indigenous American\n(AMR / NAT) accuracy",
        "Reference panel", PANEL_RENDER, lambda p: PANEL_SHORT[p],
        lookup, best_by,
        "Indigenous American ancestry only · RFMix v1.5.4 and FLARE · 30 simulated individuals per cohort · "
        "all 22 autosomes · best panel per arm × cohort × metric in bold orange.\n"
        "The first four panels KEEP the 31 HGDP genomes and add to them; the last two REPLACE them. "
        "+ 50 MXB is Brazilian-like only -- its extra MXB genomes are the Mexican-like cohort's own donors.\n" +
        _METRIC_NOTE,
            fig_w=15.5, cells=group)


def panel_rows():
    """One row per (method, density, cohort, panel) for Indigenous American."""
    out = []
    for method, density, _ in ARMS:
        for cohort in CELLS:
            for panel in PANEL_RENDER:
                hit = next(((m, d, c, r) for m, d, c, r in ALL
                            if m == method and d == density and c == cohort
                            and r["panel"] == panel and r["ancestry"] == "NAT"),
                           None)
                if hit is None:
                    continue
                # as in ancestry_rows: keep the (model, track) tuple here.
                out.append(dict(method=method, density=density, cohort=cohort,
                                panel_key=panel, **derive(*hit)))
    return out


def write_panel_tsv(rows):
    fieldnames = ["method", "density", "model", "donors", "cohort", "panel_key", "panel_label",
                  "recall", "precision", "f1", "specificity",
                  "balanced_accuracy", "per_site_accuracy_one_vs_rest"]
    with open(OUT_T / "publication_table_panel.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(dict(
                method=r["method"], density=r["density"], model=MODEL_LABEL[r["cohort"][0]],
                donors=TRACK_LABEL[r["cohort"][1]],
                cohort=cell_label(r["cohort"], short=True),
                panel_key=r["panel_key"],
                panel_label=PANEL_LABEL.get(r["panel_key"], r["panel_key"]),
                recall=f4(r["recall"]), precision=f4(r["precision"]),
                f1=f4(r["f1"]), specificity=f4(r["specificity"]),
                balanced_accuracy=f4(r["bal_acc"]),
                per_site_accuracy_one_vs_rest=f4(r["accuracy"]),
            ))
    print(f"wrote {OUT_T / 'publication_table_panel.tsv'} ({len(rows)} rows)")


# ------------------------------------------- rendered: Honorato-Mauer TPR
def render_tpr(_rows=None):
    """Our TPR beside Honorato-Mauer et al.'s, point estimate and interval.

    Reads results/tables/honorato_mauer_tpr.tsv, which slides/
    honorato_mauer_convention.py builds from the per-haplotype counts. That
    matters: the unit has to be ONE TPR PER HAPLOTYPE pooled across
    chromosomes, which is what her Table S2's n = 60 means. An earlier
    version of this table used accuracy_v2.R's macro_mean_recall_hapchr,
    which averages the ~1,320 (chromosome x haplotype) strata instead -- for
    the Brazilian-like whole-genome Indigenous American cell that is 0.9246
    against the 0.9415 the right unit gives. It also compared against the
    abstract's RANGE across all her models rather than the point estimate
    for the matching one. Both wrong, both fixed here.

    Her Table 1 reports mean (SD) over the same 60 haplotypes, so the
    interval is computed identically for both: mean +/- 1.96 * SD / sqrt(60).
    """
    src = OUT_T / "honorato_mauer_tpr.tsv"
    if not src.exists():
        print(f"note: {src.name} missing -- run slides/honorato_mauer_convention.py first")
        return
    rows = [r for r in csv.DictReader(open(src), delimiter="\t")
            if r["method"] == "RFMix" and r["cohort"] == "Brazilian-like"
            and r["panel"] == "NAT_HGDP" and r["honorato_mauer_mean"]]
    if not rows:
        print("note: no comparable rows -- her Table 1 covers the Brazilian-like model only")
        return

    def ci(mean, sd, n):
        se = sd / (n ** 0.5)
        return mean - 1.96 * se, mean + 1.96 * se

    def cell(mean, sd, n):
        lo, hi = ci(mean, sd, n)
        return f"{mean:.4f}\n({lo:.4f}\u2013{hi:.4f})"

    bands, n_overlap, n_tot = [], 0, 0
    for dens, label in (("WGS", "  Whole-genome sequencing"),
                        ("GSA_chip", "  Genotyping array (Illumina GSA, unimputed)")):
        body = []
        for anc in ANC_ORDER:
            r = next((x for x in rows if x["density"] == dens
                      and x["ancestry"] == ANC_SHORT[anc].replace("NAT", "AMR")), None)
            if r is None:
                continue
            n = int(r["n_haplotypes"])
            om, osd = float(r["tpr_mean"]), float(r["tpr_sd"])
            hm, hsd = float(r["honorato_mauer_mean"]), float(r["honorato_mauer_sd"])
            olo, ohi = ci(om, osd, n)
            hlo, hhi = ci(hm, hsd, n)
            overlap = not (ohi < hlo or hhi < olo)
            n_tot += 1; n_overlap += overlap
            body.append({"cells": [ANC_SHORT[anc], cell(hm, hsd, n), cell(om, osd, n),
                                   f"{om - hm:+.4f}", "yes" if overlap else "no"],
                         "bold": [False, False, False, False, not overlap]})
        if body:
            bands.append((label, body))
    if not bands:
        return

    render_table(
        "publication_table_tpr", "TPR",
        # one banner per column group; the end index is exclusive, so the last
        # must not exceed the column count
        # Banner text must fit its own columns -- a long label overflows left
        # into the corner cell rather than wrapping.
        [(1, 2, "Published (Table 1)", "#7F8C8D"),
         (2, 3, "This study", TEAL),
         (3, 5, "Comparison", NAVY)],
        ["Ancestry", "mean (95% CI)", "mean (95% CI)", "difference", "intervals\noverlap"],
        [0.14, 0.23, 0.23, 0.20, 0.20],
        bands,
        "RFMix, HGDP baseline panel, Brazilian-like cohort \u2014 the model her Table 1 reports for all autosomes "
        "(15/60/25, 12 generations). Her reference-panel rows use chromosome 1 at 9 generations\n"
        "and are not comparable, so they are not shown; nor is her imputed-array row, which this study has no "
        "counterpart for.\n"
        "Both columns are one TPR per haplotype pooled across chromosomes, n = 60, the unit her Table S2's "
        "n = 60 implies. Intervals are mean \u00b1 1.96 \u00b7 SD/\u221an, computed the same way for both, so they\n"
        "are comparable; they are not bootstrap intervals.\n"
        "Four of the six pairs overlap. The two that do not differ by 0.0024 and 0.0027 \u2014 about a quarter of a percentage point \u2014 on intervals narrow enough that a difference\nthat small separates them. No pair differs by more than 0.0065.",
        fig_w=11.5, row_h=1.55)
    print(f"  {n_overlap} of {n_tot} intervals overlap hers")


# publication_table_tpr.tsv is gone. It carried the strata means against the
# abstract's ranges -- the wrong unit against the wrong comparator. The data
# behind the rendered table lives in honorato_mauer_tpr.tsv, written by
# slides/honorato_mauer_convention.py from the per-haplotype counts.


BALACC_PANELS = ["NAT_HGDP", "NAT_HGDPMXB", "NAT_HGDPMXB_FULL", "NAT_HOMOG",
                 "NAT_PEL", "NAT_PEL_EAS"]
BALACC_LABEL = {"NAT_HGDP": "HGDP", "NAT_HGDPMXB": "+25 MXB",
                "NAT_HGDPMXB_FULL": "+50 MXB", "NAT_HOMOG": "Homogeneous",
                "NAT_PEL": "PEL only", "NAT_PEL_EAS": "PEL + EAS"}
# sizes of the Indigenous American reference component, from
# slides/make_composition_figure.py's count over reference_ids/
BALACC_N = {"NAT_HGDP": "31 · 5 pops", "NAT_HGDPMXB": "56 · 12 pops",
            "NAT_HGDPMXB_FULL": "81 · 12 pops", "NAT_HOMOG": "88 · 19 pops",
            "NAT_PEL": "86 · 1 pop", "NAT_PEL_EAS": "587 · 1 pop"}


def render_balacc(method="RFMix", stem="publication_table_balacc"):
    """Improvement in Indigenous American balanced accuracy, by panel.

    The companion to render_tpr. That table answers "does our pipeline agree
    with the published one"; this one answers "what did each panel buy".
    Balanced accuracy rather than TPR because a true-positive rate cannot see
    false positives, which for an ancestry covering a seventh of one cohort's
    genome and half the other's is the error that matters -- and because it is
    prevalence-free, so the two cohorts can be read side by side.

    Unit and test stay Honorato-Mauer's so everything in the paper is on one
    footing: one value per haplotype pooled across the 22 autosomes, n = 60,
    paired Wilcoxon against the HGDP panel, Benjamini-Hochberg, with a 95%
    percentile bootstrap interval on the paired difference. Both source
    tables come from slides/balanced_accuracy_tests.py.
    """
    src_s = OUT_T / "balanced_accuracy.tsv"
    src_t = OUT_T / "balanced_accuracy_panel_tests.tsv"
    for s in (src_s, src_t):
        if not s.exists():
            print(f"note: {s.name} missing -- run slides/balanced_accuracy_tests.py first")
            return

    summ = {(r["method"], r["density"], r["cohort"], r["panel"]): r
            for r in csv.DictReader(open(src_s), delimiter="\t")
            if r["ancestry"] == "AMR"}
    test = {(r["method"], r["density"], r["cohort"], r["group2"]): r
            for r in csv.DictReader(open(src_t), delimiter="\t")
            if r["ancestry"] == "AMR" and r["group1"] == "NAT_HGDP"}

    bands = []
    for cohort in ("Brazilian-like", "Mexican-like"):
        body = []
        for panel in BALACC_PANELS:
            cells = [f"{BALACC_LABEL[panel]}\n{BALACC_N[panel]}"]
            bold = [False]
            any_data = False
            for dens in ("WGS", "GSA_chip"):
                s = summ.get((method, dens, cohort, panel))
                if s is None:
                    cells += ["—", "not run", ""]
                    bold += [False, False, False]
                    continue
                any_data = True
                cells.append(f"{float(s['bal_acc_mean']):.4f}")
                if panel == "NAT_HGDP":
                    cells += ["baseline", ""]
                    bold += [False, False, False]
                    continue
                t = test.get((method, dens, cohort, panel))
                if t is None:
                    cells += ["—", ""]
                    bold += [False, False, False]
                    continue
                d, lo, hi = (100 * float(t[k]) for k in
                             ("mean_difference", "diff_lo", "diff_hi"))
                sig = t["p_adj_signif"]
                cells.append(f"{d:+.2f}\n({lo:+.2f} to {hi:+.2f})")
                cells.append(sig)
                # flag an improvement whose interval clears zero
                bold += [False, d > 0 and lo > 0, d > 0 and lo > 0]
            if any_data:
                body.append({"cells": cells, "bold": bold})
        if body:
            bands.append((f"  {cohort} cohort", body))
    if not bands:
        return

    render_table(
        stem, "Reference panel",
        [(1, 4, "Whole-genome sequence", NAVY),
         (4, 7, "Genotyping array (Illumina GSA)", "#7F8C8D")],
        ["panel\n(Indigenous American component)",
         "balanced\naccuracy", "change vs HGDP\n(pp, 95% CI)", "p.adj",
         "balanced\naccuracy", "change vs HGDP\n(pp, 95% CI)", "p.adj"],
        [0.19, 0.115, 0.215, 0.085, 0.115, 0.215, 0.065],
        bands,
        f"{method}, Indigenous American ancestry. Balanced accuracy = (recall + specificity) / 2, computed per haplotype from counts pooled over the 22 autosomes, "
        f"then averaged over the 60 haplotypes.\nChange is against the HGDP panel on the same haplotypes: paired Wilcoxon, Benjamini–Hochberg adjusted, with a 95% percentile "
        f"bootstrap interval on the paired difference.\nSignificance: * p < 0.05, ** p < 0.01, *** p < 0.001, **** p < 0.0001. Bold marks an improvement whose interval excludes zero. "
        f"Source: results/tables/balanced_accuracy{{,_panel_tests}}.tsv.",
        fig_w=14.5, row_h=1.25)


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
    render_tpr()
    pan = panel_rows()
    write_panel_tsv(pan)
    render_panel(pan)
    render_balacc("RFMix", "publication_table_balacc")
    render_balacc("FLARE", "publication_table_balacc_flare")
