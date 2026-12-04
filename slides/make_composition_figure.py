#!/usr/bin/env python3
"""
The main claim in one figure: for local ancestry inference, what a reference
panel is MADE OF matters more than how big it is.

The figure is two columns sharing one row per panel, ordered by panel size:

  left (A)   what is in the panel -- the Indigenous American reference
             component as 100% of itself, split into its source populations,
             coloured by which dataset each came from. Hairlines between
             segments, so the number of distinct source populations is the
             number of divisions you can see.
  right (B)  what it buys you -- change in Indigenous American true-positive
             rate against the HGDP panel, per cohort, with BH-adjusted
             significance from the paired per-haplotype Wilcoxon.

Ordering the rows by size puts the two size-matched panels next to each
other, which is the comparison the claim rests on: 86 Peruvian genomes drawn
from one population against 88 genomes drawn from nineteen.

Four contrasts are readable off the figure. All are RFMix; FLARE is scored on
a panel-dependent marker set and is excluded here for that reason.

  breadth up, size up        HGDP -> +25 MXB -> +50 MXB -> Homogeneous
                             accuracy rises then saturates
  size up, breadth lost      HGDP (31) -> PEL only (86):  accuracy falls
  size up 6.8x, breadth flat PEL only (86) -> PEL+EAS (587): accuracy falls
  size held, breadth varies  PEL only (86) -> Homogeneous (88): rises,
                             significant in both cohorts at both densities

Honest caveat carried into the caption rather than the plot: the homogeneous
panel differs from the Peruvian panel on two axes at once, breadth (19 vs 1
population) and ancestry homogeneity (Q >= 0.95 supervised ADMIXTURE filter
vs none). The size-matched contrast bounds their combined effect, not
breadth alone. The HGDP-vs-PEL contrast is the less confounded one -- HGDP is
a third of PEL's size and still ahead -- and it points the same way.

An earlier version of this figure plotted accuracy against the overlap
between each panel's population mix and the simulated cohort's own donor
mix. That axis was dropped because it is circular: the Brazilian-like donors
ARE the HGDP panel samples, so "matches the test cohort" is near-1 for the
panel the donors came from and 0 for any panel that excludes them, and
within the HGDP family the metric runs backwards against accuracy. What is
plotted instead is descriptive composition, which needs no such assumption.

Composition is counted from the reference ID lists in reference_ids/ against
five manifests. Every sample in every panel resolves except nine East Asian
identifiers in the PEL+EAS list, which are counted in n and in the East Asian
block but not attributed to a named population; the shortfall is printed.

Writes slides/figures/fig_composition_vs_size{,_array}.{png,svg} and
results/tables/panel_composition.tsv. Needs matplotlib; run off the cluster.
"""
from pathlib import Path
import csv
import math
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

REPO = Path(__file__).resolve().parent.parent
REFS = REPO / "reference_ids"
OUT_F = REPO / "slides" / "figures"; OUT_F.mkdir(parents=True, exist_ok=True)
OUT_T = REPO / "results" / "tables"; OUT_T.mkdir(parents=True, exist_ok=True)

NAVY, TEAL, ORANGE = "#0E2841", "#156082", "#E97132"
COHORT_COLOUR = {"Brazilian-like": ORANGE, "Mexican-like": TEAL}

# Source-dataset colours. The three Indigenous American sources are tints of
# the deck's AMR plum, so the left panel reads as "all one ancestry, three
# provenances"; East Asian is grey because it is not the ancestry being
# inferred.
EAS_LABEL = "East Asian (not Indigenous American)"
SRC_COLOUR = {
    "HGDP": "#A02B93",
    "MXB": "#6B1F77",
    "1KG AMR": "#CE7FC6",
    EAS_LABEL: "#B8BCC2",
}
SRC_ORDER = ["HGDP", "MXB", "1KG AMR", EAS_LABEL]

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
BASELINE = "NAT_HGDP"

EAS_POPS = {"CHB", "JPT", "KHV", "CHS", "CDX"}
# 1KG admixed-American cohort labels. In the homogeneous panel these are
# individuals that passed the Q >= 0.95 Indigenous American filter, so they
# belong in the Indigenous American component; the filter, not the label, is
# what puts them there.
KG_AMR_POPS = {"PEL", "MXL", "CLM", "PUR"}


def population_map():
    """sample identifier -> population label, most specific manifest first."""
    pop = {}

    def put(key, val):
        if key and val and key not in pop:
            pop[key] = val.strip()

    for r in csv.DictReader(open(REFS / "1kg-hgdp_amr.tsv"), delimiter="\t"):
        put(r["sample_id"], r["pop"])
    for r in csv.DictReader(open(REFS / "MXB50genomes_popinfo.tsv"), delimiter="\t"):
        put(r["Sample_ID"], "MXB:" + (r["inferred_genetic_cluster"] or "unassigned"))
    for r in csv.DictReader(open(REFS / "homog_panel_manifest.tsv"), delimiter="\t"):
        put(r["sample"], r["pop"])
    for r in csv.DictReader(open(REFS / "lai_ref_panel_samples.tsv"), delimiter="\t"):
        put(r["sample"], r["pop"])
    for r in csv.DictReader(open(REFS / "sgdp_manifest.tsv"), delimiter="\t"):
        for k in (r.get("sample"), r.get("sgdp_id"), r.get("alias")):
            put(k, r["population"])
    return pop


def source_of(popname):
    if popname in EAS_POPS:
        return EAS_LABEL
    if popname.startswith("MXB:"):
        return "MXB"
    if popname in KG_AMR_POPS:
        return "1KG AMR"
    return "HGDP"


def _hill(segs):
    """Effective number of populations, exp(Shannon entropy)."""
    tot = sum(c for _, c, _ in segs)
    if not tot:
        return 0.0
    return math.exp(-sum((c / tot) * math.log(c / tot)
                         for _, c, _ in segs if c))


def composition(pop):
    """panel -> {n, segments, n_pops, n_indig, n_unlabelled, eff_pops}."""
    out = {}
    for panel, files in PANEL_LISTS.items():
        ids = sorted({ln.strip() for fn in files
                      for ln in open(REFS / fn) if ln.strip()})
        counts, unl = {}, 0
        for sid in ids:
            p = pop.get(sid)
            if p is None:
                unl += 1
                continue
            counts[p] = counts.get(p, 0) + 1
        segs = [(p, c, source_of(p)) for p, c in counts.items()]
        # The unlabelled identifiers in this repo are all 1KG East Asian
        # sample IDs from the PEL+EAS list. Bank them in the East Asian block
        # so the bar still sums to n, and report the count rather than
        # dropping them silently.
        if unl:
            segs.append(("unlabelled", unl, EAS_LABEL))
        segs.sort(key=lambda s: (SRC_ORDER.index(s[2]), -s[1], s[0]))
        indig = [s for s in segs if s[2] != EAS_LABEL]
        out[panel] = {"n": len(ids), "segments": segs,
                      "n_pops": len(indig),
                      "n_indig": sum(c for _, c, _ in indig),
                      "n_unlabelled": unl, "eff_pops": _hill(indig)}
    return out


def deltas(density):
    """(cohort, panel) -> (difference, stars) vs HGDP, RFMix, AMR."""
    path = OUT_T / "honorato_mauer_panel_tests.tsv"
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        if (r["method"] != "RFMix" or r["density"] != density
                or r["ancestry"] != "AMR" or r["group1"] != BASELINE):
            continue
        out[(r["cohort"], r["group2"])] = (float(r["mean_difference"]),
                                          r["p_adj_signif"])
    return out


def build(density, label, outstem, comp, order):
    d = deltas(density)
    cohorts = sorted({c for c, _ in d})
    rows = len(order)
    y = list(range(rows))[::-1]          # smallest panel at the top

    fig, (axA, axB) = plt.subplots(
        1, 2, figsize=(13.2, 0.95 * rows + 2.6),
        gridspec_kw={"width_ratios": [1.45, 1.0], "wspace": 0.06})

    # ---- A: composition, as a share of the panel's own samples ----------
    for yi, panel in zip(y, order):
        tot, left = comp[panel]["n"], 0.0
        for _, cnt, src in comp[panel]["segments"]:
            w = 100.0 * cnt / tot
            axA.barh(yi, w, left=left, height=0.62, color=SRC_COLOUR[src],
                     edgecolor="white", linewidth=0.9)
            left += w
    axA.set_xlim(0, 100)
    axA.set_xlabel("composition of the panel's Indigenous American reference "
                   "component\n(% of its samples; one segment per source "
                   "population)", fontsize=9.5, color=NAVY)
    axA.set_yticks(y)
    axA.set_yticklabels(
        [f"{SHORT[p]}\n$\\bf{{n={comp[p]['n']}}}$ · {comp[p]['n_pops']} "
         f"pop{'' if comp[p]['n_pops'] == 1 else 's'}" for p in order],
        fontsize=9.5, color=NAVY, linespacing=1.5)
    axA.set_title("A   What is in the panel", loc="left", fontsize=11,
                  color=NAVY, fontweight="bold", pad=10)
    axA.tick_params(axis="x", labelsize=8.5, colors="#55606B")
    for s in ("top", "right", "left"):
        axA.spines[s].set_visible(False)
    axA.spines["bottom"].set_color("#C9CED3")

    # ---- B: change against the HGDP baseline ----------------------------
    # Fix the x range before drawing, so the significance stars and the
    # bracket have reserved room instead of overflowing the axes -- text in
    # data coordinates is not clipped by default, and a star that runs past
    # the left spine lands in panel A.
    vals = [100.0 * v for v, _ in d.values()]
    span = max(vals + [0.0]) - min(vals + [0.0])
    x_lo = min(vals + [0.0]) - 0.16 * span
    x_hi = max(vals + [0.0]) + 0.46 * span      # right margin holds the bracket
    axB.set_xlim(x_lo, x_hi)
    star_pad = 0.018 * span

    bh = 0.62 / max(len(cohorts), 1)
    for yi, panel in zip(y, order):
        if panel == BASELINE:
            continue
        for k, coh in enumerate(cohorts):
            got = d.get((coh, panel))
            off = (k - (len(cohorts) - 1) / 2) * bh
            if got is None:
                # An arm that has not been run is marked, not left blank: a
                # blank row reads as zero.
                axB.text(star_pad, yi - off, "not run", va="center",
                         ha="left", fontsize=7.5, style="italic",
                         color="#97A0A8")
                continue
            val, stars = got
            axB.barh(yi - off, 100.0 * val, height=bh * 0.86,
                     color=COHORT_COLOUR[coh], edgecolor="none")
            if stars and stars != "ns":
                axB.text(100.0 * val + (star_pad if val >= 0 else -star_pad),
                         yi - off, stars, va="center",
                         ha="left" if val >= 0 else "right",
                         fontsize=8, color="#55606B")
    axB.axvline(0, color=NAVY, lw=1.3, zorder=3)
    axB.text(0, y[0] + 0.45, "HGDP panel", ha="center", va="bottom",
             fontsize=8.5, color=NAVY, style="italic")
    axB.set_yticks([])
    axB.set_xlabel("change in Indigenous American true-positive rate\n"
                   "(percentage points, against the HGDP panel)",
                   fontsize=9.5, color=NAVY)
    axB.set_title(f"B   What it buys you  ·  RFMix, {label}", loc="left",
                  fontsize=11, color=NAVY, fontweight="bold", pad=10)
    axB.tick_params(axis="x", labelsize=8.5, colors="#55606B")
    for s in ("top", "right", "left"):
        axB.spines[s].set_visible(False)
    axB.spines["bottom"].set_color("#C9CED3")
    axB.xaxis.grid(True, color="#EDEFF1", lw=0.8)
    axB.set_axisbelow(True)

    for ax in (axA, axB):
        ax.set_ylim(-0.8, rows - 0.2)

    # The one annotation the figure earns: the size-matched pair, which only
    # reads as a pair because the rows are ordered by n.
    i_pel, i_hom = order.index("NAT_PEL"), order.index("NAT_HOMOG")
    if abs(i_pel - i_hom) == 1:
        lo, hi = sorted((y[i_pel], y[i_hom]))
        xb = x_hi - 0.26 * span
        axB.plot([xb] * 2, [lo - 0.32, hi + 0.32], color=NAVY, lw=1.1)
        axB.text(xb + 0.035 * span, (lo + hi) / 2,
                 f"same size,\n{comp['NAT_PEL']['n_pops']} vs "
                 f"{comp['NAT_HOMOG']['n_pops']}\npopulations",
                 va="center", ha="left", fontsize=8.5, color=NAVY,
                 linespacing=1.45)

    handles = [Patch(facecolor=SRC_COLOUR[s], edgecolor="white", label=s)
               for s in SRC_ORDER]
    handles += [Patch(facecolor=COHORT_COLOUR[c], edgecolor="none", label=c)
                for c in cohorts]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
               fontsize=9, bbox_to_anchor=(0.5, 0.005), handlelength=1.5,
               columnspacing=1.9)

    fig.suptitle("Panel composition, not panel size, drives local ancestry "
                 "accuracy", fontsize=13.5, color=NAVY, fontweight="bold",
                 y=0.985)
    fig.subplots_adjust(left=0.135, right=0.875, top=0.835, bottom=0.185)
    for ext in ("png", "svg"):
        out = OUT_F / f"{outstem}.{ext}"
        fig.savefig(out, dpi=200)
        print(f"  wrote {out.relative_to(REPO)}")
    plt.close(fig)


def write_table(comp, order):
    path = OUT_T / "panel_composition.tsv"
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["panel", "label", "n_samples", "n_indigenous_american",
                    "n_east_asian", "n_populations", "effective_n_populations",
                    "n_unlabelled", "composition"])
        for p in order:
            c = comp[p]
            w.writerow([p, SHORT[p], c["n"], c["n_indig"],
                        c["n"] - c["n_indig"], c["n_pops"],
                        f"{c['eff_pops']:.2f}", c["n_unlabelled"],
                        "; ".join(f"{nm} {cnt}"
                                  for nm, cnt, _ in c["segments"])])
    print(f"  wrote {path.relative_to(REPO)}")


def main():
    comp = composition(population_map())
    order = sorted(PANEL_LISTS, key=lambda p: comp[p]["n"])

    print("panel composition, counted from reference_ids/:")
    for p in order:
        c = comp[p]
        print(f"  {SHORT[p]:12} n={c['n']:4d}  Indigenous American="
              f"{c['n_indig']:4d}  populations={c['n_pops']:3d}  "
              f"effective={c['eff_pops']:5.2f}  unlabelled={c['n_unlabelled']}")
    print(f"  unlabelled identifiers across all panels: "
          f"{sum(c['n_unlabelled'] for c in comp.values())} "
          f"(banked in the East Asian block)")

    write_table(comp, order)
    build("WGS", "whole-genome sequence", "fig_composition_vs_size",
          comp, order)
    build("GSA_chip", "GSA array", "fig_composition_vs_size_array",
          comp, order)


if __name__ == "__main__":
    main()
