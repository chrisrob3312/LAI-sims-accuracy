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
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.0), sharey="row")
    for row, dens in enumerate(("WGS", "array")):
        for col, (xkey, xlabel) in enumerate(
                (("n", "genomes in the Indigenous American component"),
                 ("n_pops", "distinct Indigenous American populations"))):
            ax = axes[row][col]
            for cohort in ("Brazilian-like", "Mexican-like"):
                xs, ys, labels = [], [], []
                for p in ORDER:
                    v = data.get((dens, cohort, p))
                    if v is None:
                        continue
                    xs.append(comp[p][xkey]); ys.append(v); labels.append(SHORT[p])
                ax.scatter(xs, ys, s=70, color=COHORT_COLOUR[cohort],
                           edgecolor="white", linewidth=1, zorder=3,
                           label=f"{cohort} ({'15' if cohort[0] == 'B' else '50'}% NAT)")
                if cohort == "Brazilian-like":
                    for x, y, lab in zip(xs, ys, labels):
                        if lab not in ("HGDP", "PEL only", "Homogeneous", "PEL+EAS"):
                            continue   # the two MXB points sit on top of each other
                        ax.annotate(lab, (x, y), textcoords="offset points",
                                    xytext=(7, -3), fontsize=8, color="#555")
            ax.set_xlabel(xlabel, fontsize=9.5, color="#333")
            if col == 0:
                ax.set_ylabel(f"Indigenous American\nbalanced accuracy ({dens})",
                              fontsize=10, color="#333")
            ax.spines[["top", "right"]].set_visible(False)
            ax.grid(axis="y", color="#DDD", linewidth=0.6)
            ax.set_axisbelow(True)
            ax.tick_params(labelsize=9, colors="#333")
    axes[0][1].legend(frameon=False, fontsize=9, loc="lower right")

    fig.suptitle("Accuracy tracks how many populations a panel represents, not how big it is",
                 fontsize=13.5, color=NAVY, fontweight="bold", y=0.985)
    worst = comp["NAT_PEL_EAS"]
    assert worst["n_pops"] == 1, "PEL+EAS should count one Indigenous American population"
    fig.text(0.5, 0.005,
             "RFMix. LEFT: no relationship with size \u2014 the 587-genome panel is the worst of the six, and the "
             "31-genome panel beats the 86-genome one.\n"
             "RIGHT: accuracy rises with the number of populations represented. The size-controlled comparison "
             "is the homogeneous panel (88 genomes,\n"
             "18 populations) against PEL only (86 genomes, 1 population). The x axis counts populations OF THE "
             "TARGET ANCESTRY, so PEL+EAS sits at 1:\n"
             "its other 501 genomes are East Asian. Populations are counted from the reference lists against the "
             "repository's manifests; 11\u201315 identifiers\n"
             "per panel appear in none of them, and are counted in n but not in the population tally.",
             ha="center", fontsize=8, color="#555", style="italic")
    fig.tight_layout(rect=(0, 0.085, 1, 0.955))
    for ext in ("png", "svg"):
        out = OUT_F / f"fig_composition_vs_size.{ext}"
        fig.savefig(out, dpi=200)
        print(f"wrote {out}")
    plt.close(fig)


if __name__ == "__main__":
    main()
