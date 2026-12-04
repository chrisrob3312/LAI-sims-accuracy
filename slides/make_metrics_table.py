#!/usr/bin/env python3
"""
Produce publication-ready metrics tables + rendered PNG for the committee deck.

Outputs:
  results/tables/publication_table_full.tsv     — every panel×cohort×density×ancestry
  results/tables/publication_table_amr.tsv      — AMR-only summary
  slides/tables/publication_table_amr.png       — rendered PNG for slide use
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO   = Path(__file__).resolve().parent.parent
OUT_T  = REPO / "results/tables";  OUT_T.mkdir(parents=True, exist_ok=True)
OUT_P  = REPO / "slides/tables";   OUT_P.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- read
def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))

# EIGHT TABLE SETS SINCE THE 3-WAY RERUN (3 Dec).
#
# Until the rerun, one accuracy_pilot/ held both cohorts (as the `track`
# column) and there was no FLARE, so two directories were the whole story.
# Now each cohort is scored on its own -- Brasa runs the NAT track, MexLike
# the NATMXB track, each with its own GEN -- and each is scored for RFMix and
# for FLARE, at WGS and chip density: 2 x 2 x 2 directories.
#
# A missing set is skipped rather than fatal, so this runs while a cohort or
# a method is still finishing.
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

# The deck's table is RFMix, the method the pilot and the committee deck have
# always shown; FLARE goes in the TSVs beside it.
wgs  = [r for m, d, c, r in ALL if m == "RFMix" and d == "WGS"]
chip = [r for m, d, c, r in ALL if m == "RFMix" and d == "GSA_chip"]

# ---------------------------------------------------------------- panel ordering + friendly labels
PANEL_ORDER = [
    ("NAT_HGDP",         "HGDP + 1KG"),
    ("NAT_HGDPMXB",      "+ 25 MXB"),
    ("NAT_HGDPMXB_FULL", "+ 50 MXB"),
    ("NAT_HOMOG",        "Homog. Q≥0.94"),
    ("NAT_PEL",          "+ PEL (Peru)"),
    ("NAT_PEL_EAS",      "+ PEL + EAS"),
]
TRACK_LABEL = {"NAT": "Brazilian-like", "NATMXB": "Mexican-like"}
ANC_LABEL   = {"AFR": "African", "NAT": "Amerindigenous", "EUR": "European"}

# ---------------------------------------------------------------- full TSV (long tidy)
def write_full():
    fieldnames = ["method", "density", "cohort", "panel_key", "panel_label",
                  "ancestry", "n_haps", "n_sites",
                  "tp", "fp", "fn",
                  "recall", "recall_lo", "recall_hi", "precision", "f1"]
    with open(OUT_T / "publication_table_full.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for method, density, cohort, r in ALL:
            panel_lbl = dict(PANEL_ORDER).get(r["panel"], r["panel"])
            w.writerow(dict(
                method=method,
                density=density,
                # The cohort is the SET's, not the track column's: each cohort
                # is scored on its own now, so every row of a set is that
                # cohort (its track is NAT for Brasa, NATMXB for MexLike).
                cohort=cohort,
                panel_key=r["panel"],
                panel_label=panel_lbl,
                ancestry=ANC_LABEL.get(r["ancestry"], r["ancestry"]),
                n_haps=r["n_haps_chr"],
                n_sites=r["total_sites"],
                tp=r["tp"], fp=r["fp"], fn=r["fn"],
                recall=f"{float(r['weighted_recall']):.4f}",
                # the block-bootstrap 95% interval on the pooled recall
                recall_lo=f"{float(r['recall_lo']):.4f}" if r.get("recall_lo") else "",
                recall_hi=f"{float(r['recall_hi']):.4f}" if r.get("recall_hi") else "",
                precision=f"{float(r['weighted_precision']):.4f}",
                f1=f"{float(r['weighted_f1']):.4f}",
            ))
    print(f"wrote {OUT_T / 'publication_table_full.tsv'} ({len(ALL)} rows)")

# -------------------------------------------------- method comparison (NAT only)
def write_method_tsv():
    """RFMix against FLARE on the Indigenous American track, the comparison the
    rerun added. One row per (cohort, density, panel)."""
    idx = {(m, d, c, r["panel"]): r for m, d, c, r in ALL if r["ancestry"] == "NAT"}
    fieldnames = ["cohort", "density", "panel_key", "panel_label",
                  "RFMix_recall", "RFMix_f1", "FLARE_recall", "FLARE_f1",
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
                    row = dict(cohort=cohort, density=density,
                               panel_key=panel_key, panel_label=panel_lbl,
                               RFMix_recall="", RFMix_f1="",
                               FLARE_recall="", FLARE_f1="",
                               f1_difference_RFMix_minus_FLARE="")
                    if a is not None:
                        row["RFMix_recall"] = f"{float(a['weighted_recall']):.4f}"
                        row["RFMix_f1"] = f"{float(a['weighted_f1']):.4f}"
                    if b is not None:
                        row["FLARE_recall"] = f"{float(b['weighted_recall']):.4f}"
                        row["FLARE_f1"] = f"{float(b['weighted_f1']):.4f}"
                    if a is not None and b is not None:
                        row["f1_difference_RFMix_minus_FLARE"] = \
                            f"{float(a['weighted_f1']) - float(b['weighted_f1']):+.4f}"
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
        for method, density, cohort, d in SETS_ITER():
            for r in read_set(d, "panel_vs_baseline.tsv"):
                w.writerow(dict(
                    method=method, density=density, cohort=cohort,
                    panel_key=r["panel"],
                    panel_label=dict(PANEL_ORDER).get(r["panel"], r["panel"]),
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

def SETS_ITER():
    for m, d, c, dd in SETS:
        yield m, d, c, dd

# ---------------------------------------------------------------- AMR-focused compact TSV
def build_amr_rows():
    """Return list of dicts: one row per (panel, cohort, density) for AMR only."""
    def by_key(rows, panel_key, track):
        for r in rows:
            if r["panel"] == panel_key and r["track"] == track and r["ancestry"] == "NAT":
                return r
        return None
    out = []
    for panel_key, panel_lbl in PANEL_ORDER:
        for track_key, track_lbl in TRACK_LABEL.items():
            row = dict(panel=panel_lbl, cohort=track_lbl)
            for density, rows in [("WGS", wgs), ("chip", chip)]:
                r = by_key(rows, panel_key, track_key)
                if r is None:
                    row[f"{density}_recall"]    = None
                    row[f"{density}_precision"] = None
                    row[f"{density}_f1"]        = None
                else:
                    row[f"{density}_recall"]    = float(r["weighted_recall"])
                    row[f"{density}_precision"] = float(r["weighted_precision"])
                    row[f"{density}_f1"]        = float(r["weighted_f1"])
            out.append(row)
    return out

def write_amr_tsv(rows):
    fieldnames = ["panel", "cohort",
                  "WGS_recall", "WGS_precision", "WGS_f1",
                  "chip_recall", "chip_precision", "chip_f1"]
    with open(OUT_T / "publication_table_amr.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({
                k: ("" if r[k] is None else
                    (r[k] if k in ("panel", "cohort") else f"{r[k]:.4f}"))
                for k in fieldnames
            })
    print(f"wrote {OUT_T / 'publication_table_amr.tsv'}")

# ---------------------------------------------------------------- rendered PNG
def render_amr_png(rows):
    """
    Publication-style table.

    Layout:
      Columns:   Panel | Brazilian-like (Recall, Prec., F1) | Mexican-like (Recall, Prec., F1)
      Row-band 1: WGS density   — 6 panel rows
      Row-band 2: GSA chip      — 5-6 panel rows (missing panels shown as —)

    Winners bolded per (density band × cohort × metric).
    """
    NAVY   = "#0E2841"
    TEAL   = "#156082"    # Mexican-like
    ORANGE = "#E97132"    # Brazilian-like
    BAND_W = "#F0F6FA"    # WGS band background
    BAND_C = "#FFF3E9"    # chip band background
    HDR_BG = "#D6E6EE"
    BOLD_C = "#B34A17"    # deep orange for winner cells

    # regroup rows -> {(density, panel_label, cohort): (recall, prec, f1)}
    def cell(row, density, metric):
        return row.get(f"{density}_{metric}")

    # winners per (density × cohort × metric)
    winners = {}
    for density in ("WGS", "chip"):
        for cohort in ("Brazilian-like", "Mexican-like"):
            subset = [r for r in rows if r["cohort"] == cohort]
            for metric in ("recall", "precision", "f1"):
                vals = [cell(r, density, metric) for r in subset
                        if cell(r, density, metric) is not None]
                if vals:
                    winners[(density, cohort, metric)] = max(vals)

    # rows per density band: one row per panel, with 6 metric cols (Brasa | Mex)
    def band_rows(density):
        out = []
        for panel_key, panel_lbl in PANEL_ORDER:
            brasa = next((r for r in rows
                          if r["cohort"] == "Brazilian-like"
                          and r["panel"] == panel_lbl), None)
            mex   = next((r for r in rows
                          if r["cohort"] == "Mexican-like"
                          and r["panel"] == panel_lbl), None)
            out.append({
                "panel": panel_lbl,
                "brasa_recall":    (cell(brasa, density, "recall")    if brasa else None),
                "brasa_precision": (cell(brasa, density, "precision") if brasa else None),
                "brasa_f1":        (cell(brasa, density, "f1")        if brasa else None),
                "mex_recall":      (cell(mex,   density, "recall")    if mex   else None),
                "mex_precision":   (cell(mex,   density, "precision") if mex   else None),
                "mex_f1":          (cell(mex,   density, "f1")        if mex   else None),
            })
        return out

    wgs_rows  = band_rows("WGS")
    chip_rows = band_rows("chip")

    # only keep panels that have at least one non-None value in the band
    def prune(band): return [r for r in band if any(
        r[k] is not None for k in
        ("brasa_recall","brasa_precision","brasa_f1","mex_recall","mex_precision","mex_f1"))]
    wgs_rows, chip_rows = prune(wgs_rows), prune(chip_rows)

    col_headers = ["Panel",
                   "Recall", "Prec.", "F1",
                   "Recall", "Prec.", "F1"]
    n_cols = 7
    # column widths (must sum to 1)
    col_w = [0.22,  0.135, 0.125, 0.125,  0.135, 0.125, 0.135]
    assert abs(sum(col_w) - 1.0) < 1e-6, f"col_w sums to {sum(col_w)}"
    col_x = [sum(col_w[:i]) for i in range(n_cols + 1)]

    # layout: header row 1 (cohort banners, taller), header row 2 (col names,
    # taller), WGS band label, WGS rows, chip band label, chip rows.
    # Give the two top header rows extra height so the banner text has room.
    HEAD1_MULT = 1.35    # cohort banner row height multiplier
    HEAD2_MULT = 1.20    # column-label row height
    BAND_MULT  = 1.15    # density band label row height
    n_data     = len(wgs_rows) + len(chip_rows)
    # total "row units" (data rows are 1 unit each, headers/bands are bigger)
    total_units = HEAD1_MULT + HEAD2_MULT + BAND_MULT + len(wgs_rows) + BAND_MULT + len(chip_rows)
    unit = 1.0 / total_units
    # explicit per-row heights (from top to bottom)
    row_heights = ([HEAD1_MULT, HEAD2_MULT, BAND_MULT] +
                   [1.0] * len(wgs_rows) +
                   [BAND_MULT] +
                   [1.0] * len(chip_rows))
    row_heights = [h * unit for h in row_heights]
    # top edge of row i
    row_top = [1.0 - sum(row_heights[:i]) for i in range(len(row_heights) + 1)]
    def row_y(i):    return row_top[i] - row_heights[i]   # bottom edge of row i
    def row_h_of(i): return row_heights[i]

    # generous figure size + a hair of ylim padding so the tight-bbox crop
    # never clips the top cohort banner
    fig_h = 0.42 * (n_data + 3.5) + 1.4
    fig, ax = plt.subplots(figsize=(11.5, fig_h), dpi=200)
    ax.set_xlim(0, 1); ax.set_ylim(-0.02, 1.02); ax.axis("off")

    # -------- header row 1: cohort banners (taller)
    h0 = row_h_of(0)
    ax.add_patch(plt.Rectangle((0, row_y(0)), col_x[1], h0,
                               facecolor=NAVY, edgecolor="none"))
    ax.text(col_x[1]/2, row_y(0) + h0/2, "AMR LAI Accuracy",
            ha="center", va="center", color="white",
            fontsize=11.5, fontweight="bold")
    # Brasa banner
    ax.add_patch(plt.Rectangle((col_x[1], row_y(0)), col_x[4] - col_x[1], h0,
                               facecolor=ORANGE, edgecolor="none"))
    ax.text((col_x[1] + col_x[4])/2, row_y(0) + h0/2, "Brazilian-like cohort",
            ha="center", va="center", color="white",
            fontsize=12.5, fontweight="bold")
    # Mexican banner
    ax.add_patch(plt.Rectangle((col_x[4], row_y(0)), col_x[7] - col_x[4], h0,
                               facecolor=TEAL, edgecolor="none"))
    ax.text((col_x[4] + col_x[7])/2, row_y(0) + h0/2, "Mexican-like cohort",
            ha="center", va="center", color="white",
            fontsize=12.5, fontweight="bold")

    # -------- header row 2: metric names
    h1 = row_h_of(1)
    for c in range(n_cols):
        ax.add_patch(plt.Rectangle((col_x[c], row_y(1)), col_w[c], h1,
                                   facecolor=HDR_BG, edgecolor="white", linewidth=0.5))
        ax.text(col_x[c] + col_w[c]/2, row_y(1) + h1/2, col_headers[c],
                ha="center", va="center",
                fontsize=10.5, fontweight="bold", color=NAVY)

    # -------- helper to draw one data-row
    def draw_row(i, band_label, r, band_bg):
        y = row_y(i); h = row_h_of(i)
        ax.add_patch(plt.Rectangle((0, y), 1.0, h,
                                   facecolor=band_bg, edgecolor="none"))
        text_cells = [
            r["panel"],
            _fmt(r["brasa_recall"]),  _fmt(r["brasa_precision"]),  _fmt(r["brasa_f1"]),
            _fmt(r["mex_recall"]),    _fmt(r["mex_precision"]),    _fmt(r["mex_f1"]),
        ]
        cell_keys = [None,
                     ("brasa_recall","Brazilian-like","recall"),
                     ("brasa_precision","Brazilian-like","precision"),
                     ("brasa_f1","Brazilian-like","f1"),
                     ("mex_recall","Mexican-like","recall"),
                     ("mex_precision","Mexican-like","precision"),
                     ("mex_f1","Mexican-like","f1")]
        for c in range(n_cols):
            val = text_cells[c]
            key = cell_keys[c]
            bold = False; color = "#111"
            if key is not None:
                col_key, cohort, metric = key
                v = r[col_key]
                w = winners.get((band_label, cohort, metric))
                if v is not None and w is not None and v == w:
                    bold = True; color = BOLD_C
            ha = "left" if c == 0 else "center"
            xtext = (col_x[c] + 0.008) if ha == "left" else (col_x[c] + col_w[c]/2)
            ax.text(xtext, y + h/2, val,
                    ha=ha, va="center",
                    fontsize=10.5 if bold else 10,
                    fontweight=("bold" if bold else "normal"),
                    color=color)

    # -------- WGS band label row
    y = row_y(2); bh = row_h_of(2)
    ax.add_patch(plt.Rectangle((0, y), 1.0, bh,
                               facecolor=NAVY, edgecolor="none"))
    ax.text(0.01, y + bh/2, "  Whole Genome Sequencing",
            ha="left", va="center", color="white",
            fontsize=11, fontweight="bold")

    for i, r in enumerate(wgs_rows):
        draw_row(3 + i, "WGS", r, BAND_W)

    # -------- Chip band label row
    chip_hdr_i = 3 + len(wgs_rows)
    y = row_y(chip_hdr_i); bh = row_h_of(chip_hdr_i)
    ax.add_patch(plt.Rectangle((0, y), 1.0, bh,
                               facecolor=NAVY, edgecolor="none"))
    ax.text(0.01, y + bh/2, "  Genotyping chip (GSA — Unimputed)",
            ha="left", va="center", color="white",
            fontsize=11, fontweight="bold")

    for i, r in enumerate(chip_rows):
        draw_row(chip_hdr_i + 1 + i, "chip", r, BAND_C)

    # dividers
    ax.plot([0, 1], [row_y(2), row_y(2)], color=NAVY, lw=0.8)
    ax.plot([0, 1], [row_y(chip_hdr_i), row_y(chip_hdr_i)], color=NAVY, lw=0.8)
    # column vertical rule between cohorts
    ax.plot([col_x[4], col_x[4]], [row_y(1), 0], color=NAVY, lw=0.8)

    # footer
    ax.text(0, -0.02,
            "Weighted per-hap metrics · winner per density×cohort×metric bolded (orange) · "
            "chr1-8+20-22 for full-coverage WGS panels; chip pilot chr20-22.",
            transform=ax.transAxes, ha="left", va="top",
            fontsize=9, color="#555", style="italic")

    out = OUT_P / "publication_table_amr.png"
    fig.savefig(out, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    print(f"wrote {out}")

def _fmt(v):
    return "—" if v is None else f"{v:.3f}"

if __name__ == "__main__":
    write_full()
    write_method_tsv()
    write_baseline_tsv()
    amr = build_amr_rows()          # RFMix, both cohorts, both densities
    write_amr_tsv(amr)
    render_amr_png(amr)
