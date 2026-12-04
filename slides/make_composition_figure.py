#!/usr/bin/env python3
"""
The main claim, in one figure and one table: for local ancestry inference,
how well a reference panel REPRESENTS the target ancestry matters more than
how BIG it is -- and that holds whether the target ancestry is a seventh of
the genome or half of it.

Two things are plotted against Indigenous American balanced accuracy:

  left   the size of the panel's Indigenous American component
  right  the number of distinct Indigenous American populations in it

If size drove accuracy the left panel would trend and the right would not.
It is the other way round, and the cleanest single comparison is size-
controlled: the homogeneity-filtered panel (88 genomes, 18 populations) and
the Peruvian panel (86 genomes, 1 population) are the same size.

Panel composition is counted from the reference ID lists in reference_ids/
against three manifests (lai_ref_panel_samples, homog_panel_manifest,
sgdp_manifest). Eleven identifiers in the HGDP-derived lists and a handful
elsewhere appear in none of them; they are counted in n but not in the
population tally, and the shortfall is printed and carried into the caption
rather than being quietly dropped. It cannot change the comparison that
matters: the Peruvian panel has at most three populations however those few
resolve, against the homogeneous panel's eighteen.

Writes slides/figures/fig_composition_vs_size.{png,svg} and
results/tables/panel_composition.tsv. Needs matplotlib; run off the cluster.
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
REFS = REPO / "reference_ids"
OUT_F = REPO / "slides" / "figures"; OUT_F.mkdir(parents=True, exist_ok=True)
OUT_T = REPO / "results" / "tables"; OUT_T.mkdir(parents=True, exist_ok=True)

NAVY, TEAL, ORANGE = "#0E2841", "#156082", "#E97132"
COHORT_COLOUR = {"Brazilian-like": ORANGE, "Mexican-like": TEAL}

# panel -> the reference ID lists whose union is its Indigenous American part
PANEL_LISTS = {
    "NAT_HGDP": ["amr_rfmix.txt"],
    "NAT_HGDPMXB": ["amr_hgdpmxb_rfmix.txt"],
    "NAT_HGDPMXB_FULL": ["amr_rfmix.txt", "mxb_rfmix.txt", "mxb_simulation.txt"],
    "NAT_HOMOG": ["amr_homog_rfmix.txt"],
    "NAT_PEL": ["rerun_jessicaH_3way_lai_sim/pel_rfmix.txt"],
    "NAT_PEL_EAS": ["rerun_jessicaH_3way_lai_sim/pel_eas_rfmix.txt"],
}
SHORT = {"NAT_HGDP": "HGDP", "NAT_HGDPMXB": "+25 MXB",
         "NAT_HGDPMXB_FULL": "+50 MXB", "NAT_HOMOG": "Homogeneous",
         "NAT_PEL": "PEL only", "NAT_PEL_EAS": "PEL+EAS"}
ORDER = ["NAT_HGDP", "NAT_HGDPMXB", "NAT_HGDPMXB_FULL", "NAT_HOMOG",
         "NAT_PEL", "NAT_PEL_EAS"]

ARMS = [("WGS", "Brazilian-like", "accuracy_pilot"),
        ("WGS", "Mexican-like", "accuracy_pilot_MexLike"),
        ("array", "Brazilian-like", "accuracy_pilot_chip_gsa"),
        ("array", "Mexican-like", "accuracy_pilot_chip_gsa_MexLike")]


def population_map():
    """sample identifier -> (population, super-population).

    The super-population matters: the axis counts populations OF THE TARGET
    ANCESTRY. PEL + EAS spans six populations but only one of them is
    Indigenous American -- its other 501 genomes are East Asian, which is the
    whole point of including that panel. Counting all six would put it at the
    diverse end of a figure whose claim is that diversity helps.
    """
    m = {}
    for fn in ("lai_ref_panel_samples.tsv", "homog_panel_manifest.tsv"):
        f = REFS / fn
        if f.exists():
            for r in csv.DictReader(open(f), delimiter="\t"):
                m.setdefault(r["sample"], (r["pop"], r["super_pop"]))
    f = REFS / "sgdp_manifest.tsv"
    if f.exists():
        for r in csv.DictReader(open(f), delimiter="\t"):
            for key in (r.get("sample"), r.get("sgdp_id"), r.get("alias")):
                if key:
                    m.setdefault(key, (r["population"], r["super_pop"]))
    return m


def composition():
    """panel -> n, labelled population counts, unlabelled count."""
    pm = population_map()
    out = {}
    for panel, files in PANEL_LISTS.items():
        ids = sorted({ln.strip() for fn in files if (REFS / fn).exists()
                      for ln in open(REFS / fn) if ln.strip()})
        pops, other, unknown = {}, 0, 0
        for i in ids:
            q = pm.get(i)
            if q is None:
                unknown += 1
            elif q[1] == "AMR":
                pops[q[0]] = pops.get(q[0], 0) + 1
            else:
                other += 1          # in the panel, but not of the target ancestry
        out[panel] = {"n": len(ids), "pops": pops, "unknown": unknown,
                      "n_pops": len(pops), "n_amr": sum(pops.values()),
                      "n_other": other}
    return out


def baseline_significance():
    """panel -> {(density, cohort): (difference, stars)} against HGDP.

    From honorato_mauer_panel_tests.tsv, the Wilcoxon on the published unit
    (one TPR per haplotype, n = 60, Benjamini-Hochberg). Without this the
    figure shows six dots and leaves the reader to guess whether any of the
    gaps are real; 18 of the 19 comparisons are significant and exactly one
    is not, which is worth stating rather than implying.
    """
    f = REPO / "results" / "tables" / "honorato_mauer_panel_tests.tsv"
    if not f.exists():
        return {}
    DENS = {"WGS": "WGS", "GSA_chip": "array"}
    out = {}
    for r in csv.DictReader(open(f), delimiter="\t"):
        if (r["method"] != "RFMix" or r["ancestry"] != "AMR"
                or r["group1"] != "NAT_HGDP"):
            continue
        d = DENS.get(r["density"])
        if d:
            out.setdefault(r["group2"], {})[(d, r["cohort"])] = (
                float(r["mean_difference"]), r["p_adj_signif"])
    return out


def nat_balacc(resdir, panel):
    """Indigenous American balanced accuracy for one arm and panel."""
    f = REPO / "results" / resdir / "accuracy_summary.tsv"
    if not f.exists():
        return None
    rows = [r for r in csv.DictReader(open(f), delimiter="\t")
            if r["panel"] == panel]
    nat = next((r for r in rows if r["ancestry"] == "NAT"), None)
    if not nat:
        return None
    n = sum(int(r["total_sites"]) for r in rows)
    tp, fp, fn = int(nat["tp"]), int(nat["fp"]), int(nat["fn"])
    tn = n - tp - fp - fn
    recall = tp / (tp + fn)
    return (recall + tn / (tn + fp)) / 2


def main():
    comp = composition()
    print("panel composition, counted from reference_ids/ against three manifests")
    for p in ORDER:
        c = comp[p]
        print(f"  {SHORT[p]:14} n={c['n']:4}  AMR genomes={c['n_amr']:4}"
              f"  AMR populations={c['n_pops']:3}  non-AMR={c['n_other']:4}"
              f"  unlabelled={c['unknown']}")

    data = {}
    for dens, cohort, d in ARMS:
        for p in ORDER:
            v = nat_balacc(d, p)
            if v is not None:
                data[(dens, cohort, p)] = v
    if not data:
        raise SystemExit("no accuracy_summary.tsv found -- nothing to plot")

    # ------------------------------------------------------------- table
    fields = ["panel", "panel_label", "n_indigenous_american",
              "n_distinct_populations", "n_unlabelled", "populations"]
    for dens, cohort, _ in ARMS:
        fields.append(f"balacc_{cohort.split('-')[0].lower()}_{dens}")
    with open(OUT_T / "panel_composition.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for p in ORDER:
            c = comp[p]
            row = {"panel": p, "panel_label": SHORT[p],
                   "n_indigenous_american": c["n"],
                   "n_distinct_populations": c["n_pops"],
                   "n_unlabelled": c["unknown"],
                   "populations": "; ".join(
                       f"{k} {v}" for k, v in
                       sorted(c["pops"].items(), key=lambda x: -x[1]))}
            for dens, cohort, _ in ARMS:
                k = f"balacc_{cohort.split('-')[0].lower()}_{dens}"
                v = data.get((dens, cohort, p))
                row[k] = "" if v is None else f"{v:.4f}"
            w.writerow(row)
    print(f"\nwrote {OUT_T / 'panel_composition.tsv'}")

    # ------------------------------------------------------------ figure
    # Ordered by populations represented, fewest at the top. Two things then
    # read off the same picture: the accuracy dots descend in step with the
    # ordering, and the "genomes" column beside them does not. A scatter of
    # accuracy against size said the same thing but asked the reader to see a
    # null, which no scatter does well.
    # Ties on populations break by size DESCENDING, which puts the two
    # single-population panels in the order 587 then 86: the larger of the
    # two is the worse of the two, which is the sharpest form of the claim.
    order = sorted(ORDER, key=lambda p: (comp[p]["n_pops"], -comp[p]["n"]))
    sig = baseline_significance()
    ypos = {p: i for i, p in enumerate(order)}

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.0), sharex=False)
    lo = min(v for v in data.values()) - 0.0015
    hi = max(v for v in data.values()) + 0.0015
    for ax, cohort in zip(axes, ("Brazilian-like", "Mexican-like")):
        for p in order:
            y = ypos[p]
            pts = [(data.get((d, cohort, p)), d) for d in ("WGS", "array")]
            pts = [(v, d) for v, d in pts if v is not None]
            if not pts:
                ax.text(lo + (hi - lo) * 0.02, y, "not run", va="center",
                        fontsize=8.5, color="#AAA", style="italic")
                continue
            xs = [v for v, _ in pts]
            ax.plot([lo, max(xs)], [y, y], color="#E3E8EC", linewidth=1.4,
                    zorder=1, solid_capstyle="round")
            for v, d in pts:
                filled = (d == "WGS")
                ax.scatter([v], [y], s=85, zorder=3,
                           color=COHORT_COLOUR[cohort] if filled else "white",
                           edgecolor=COHORT_COLOUR[cohort], linewidth=1.8)
        # significance against the HGDP baseline, one marker per density,
        # in the same left-to-right order as the legend
        for p in order:
            if p == "NAT_HGDP":
                ax.text(1.015, ypos[p], "baseline", transform=ax.get_yaxis_transform(),
                        ha="left", va="center", fontsize=8, color="#999", style="italic")
                continue
            got = sig.get(p, {})
            parts = []
            for d in ("WGS", "array"):
                v = got.get((d, cohort))
                parts.append("\u2014" if v is None else v[1])
            txt = f"{parts[0]}  {parts[1]}"
            ax.text(1.015, ypos[p], txt, transform=ax.get_yaxis_transform(),
                    ha="left", va="center", fontsize=8.5,
                    color="#999" if "ns" in parts else "#333",
                    fontweight="normal" if "ns" in parts else "bold")
        ax.text(1.015, -1, "vs HGDP", transform=ax.get_yaxis_transform(),
                ha="left", va="center", fontsize=8.5, color="#777", style="italic")
        if ax is axes[0]:
            # a header row at y = -1, which carries no data and no dots
            ax.set_yticks([-1] + list(range(len(order))))
            ax.set_yticklabels(
                ["gen  pop  panel"] +
                [f"{comp[p]['n']:>4} {comp[p]['n_pops']:>4}  {SHORT[p]}" for p in order],
                fontsize=9.5, fontfamily="DejaVu Sans Mono")
            for lab, p_ in zip(ax.get_yticklabels()[1:], order):
                if p_ in ("NAT_PEL", "NAT_HOMOG"):
                    lab.set_color("#B34A17")
                    lab.set_fontweight("bold")
            ax.get_yticklabels()[0].set_color("#777")
            ax.get_yticklabels()[0].set_fontsize(8.5)
        else:
            ax.set_yticks(range(len(order)))
            ax.set_yticklabels([SHORT[p] for p in order], fontsize=10)
        ax.set_ylim(-1.5, len(order) - 0.3)
        ax.set_xlim(lo, hi)
        ax.invert_yaxis()
        ax.set_xlabel("Indigenous American balanced accuracy", fontsize=10, color="#333")
        ax.set_title(f"{cohort} cohort\n{'15' if cohort[0] == 'B' else '50'}% Indigenous American",
                     fontsize=11.5, color=COHORT_COLOUR[cohort], fontweight="bold", pad=10)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.grid(axis="x", color="#EEE", linewidth=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=9, colors="#333", length=0)

    key = [plt.Line2D([], [], marker="o", linestyle="none", markersize=9,
                      markerfacecolor="#555", markeredgecolor="#555", label="whole genome"),
           plt.Line2D([], [], marker="o", linestyle="none", markersize=9,
                      markerfacecolor="white", markeredgecolor="#555",
                      markeredgewidth=1.8, label="GSA array")]
    fig.legend(handles=key, loc="upper center", ncol=2, frameon=False,
               fontsize=9.5, bbox_to_anchor=(0.5, 0.945), columnspacing=2.4)
    fig.suptitle("Accuracy follows the number of populations a panel represents, not its size",
                 fontsize=13.5, color=NAVY, fontweight="bold", y=0.985)
    fig.text(0.5, 0.012,
             "RFMix. Panels ordered by Indigenous American populations represented, fewest at the top. Accuracy "
             "rises down the rows; the genome count beside it does not \u2014 the two panels with one\n"
             "population differ seven-fold in size and the larger is the worse of the two, and the two panels\n"
             "of the same size \u2014 86 genomes from one population, 88 from eighteen \u2014 sit at opposite "
             "ends (their genome counts are marked in orange).\n"
             "Significance is against the HGDP baseline on the published unit (one TPR per haplotype, n = 60, "
             "Wilcoxon with Benjamini-Hochberg), whole genome then array.\n"
             "18 of the 19 comparisons are significant; the exception is PEL only in the Mexican-like cohort "
             "at array density.\n"
             "Populations are counted for the TARGET ancestry only, so PEL + EAS sits at 1 \u2014 its other 501 "
             "genomes are East Asian. 11\u201315 identifiers per panel are in none of the\nrepository's manifests; "
             "they are counted in genomes but not in populations.",
             ha="center", fontsize=8, color="#555", style="italic")
    fig.tight_layout(rect=(0.005, 0.175, 0.95, 0.885))
    for ext in ("png", "svg"):
        out = OUT_F / f"fig_composition_vs_size.{ext}"
        fig.savefig(out, dpi=200)
        print(f"wrote {out}")
    plt.close(fig)


if __name__ == "__main__":
    main()
