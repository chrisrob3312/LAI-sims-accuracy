#!/usr/bin/env python3
"""
The main claim in one figure: what each panel we built bought, in both
cohorts, measured the way the published benchmark measures it.

The subject is OUR build sequence, in build order, not a ranking by size:

  HGDP (31) -> +25 MXB (56) -> +50 MXB (81) -> Homogeneous (88)

Those four occupy the upper block. The two panels from Honorato-Mauer et al.
2025 -- PEL only (86, one population) and PEL + EAS (587, of which 501 are
East Asian) -- sit in a lower block as the larger-but-narrower contrast.

Three columns, rows shared:

  composition      what the panel is made of: its Indigenous American
                   reference component as 100% of itself, split into source
                   populations and coloured by provenance. Hairlines separate
                   populations, so visible divisions = distinct sources.
  Brazilian-like   change in Indigenous American true-positive rate against
  Mexican-like     the HGDP panel, one subplot per cohort, two bars per row
                   (whole-genome and array), with a 95% bootstrap interval on
                   the paired difference and BH-adjusted significance.

The two blocks carry SEPARATE x scales, and say so on the axis. PEL + EAS
loses 1.7 pp on the array; on a shared scale that one bar sets the range and
squashes the four panels the figure is actually about into a sliver.

Measurement is Honorato-Mauer's, deliberately, so the numbers sit beside her
published ones: one true-positive rate per haplotype pooled across the 22
autosomes, n = 60 per arm, paired Wilcoxon, Benjamini-Hochberg. RFMix only --
FLARE's min-mac=50 admits more markers as the panel grows, so FLARE cannot be
compared across panels on a fixed denominator.

Two caveats belong in the caption, not the plot. The homogeneous panel
differs from the Peruvian panel on two axes at once, breadth (19 vs 1
population) and ancestry homogeneity (Q >= 0.95 supervised ADMIXTURE filter
vs none), so a contrast between them bounds their combined effect, not
breadth alone; HGDP vs PEL is the less confounded comparison -- HGDP is a
third of PEL's size and still ahead -- and points the same way. The
Mexican-like +50 MXB arm has not been run and is marked, not drawn as zero.

An earlier version plotted accuracy against the overlap between each panel's
population mix and the simulated cohort's donor mix. That axis was dropped as
circular: the Brazilian-like donors ARE the HGDP panel samples, so it scores
near 1 for the panel the donors came from and 0 for any panel excluding them,
and within the HGDP family it runs backwards against accuracy. What is
plotted is descriptive composition, which needs no such assumption.

Composition is counted from the reference ID lists in reference_ids/ against
five manifests. Every sample in every panel resolves except nine East Asian
identifiers in the PEL+EAS list, which are counted in n and in the East Asian
block but not attributed to a named population; the shortfall is printed.

Writes slides/figures/fig_composition_vs_size.{png,svg} and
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

# Source-dataset colours. These encode PROVENANCE, not ancestry: every
# non-grey segment is Indigenous American, drawn from one of three datasets.
# An earlier version used three tints of the deck's AMR plum, which was too
# subtle to read -- the three sources were hard to tell apart in the bar.
# They are now separated by hue instead. The three come from the deck, and
# deliberately from the ancestries this figure does NOT show (EUR forest, SAS
# cyan), so nothing collides with the cohort orange and teal used in the
# subplots beside them. East Asian is grey because it is the one block that
# is not the ancestry being inferred.
EAS_LABEL = "East Asian (not Indigenous American)"
SRC_COLOUR = {
    "HGDP": "#A02B93",
    "MXB": "#196B24",
    "1KG AMR": "#0F9ED5",
    EAS_LABEL: "#AEB6BD",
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

def deltas():
    """(cohort, density, panel) -> (difference, lo, hi, stars) vs HGDP.

    Honorato-Mauer's unit and test, which is the point of using it: one
    true-positive rate per haplotype pooled across the 22 autosomes, n = 60
    per arm, paired Wilcoxon with Benjamini-Hochberg adjustment. The interval
    is a percentile bootstrap on the paired differences, added by
    honorato_mauer_convention.py.
    """
    out = {}
    for r in csv.DictReader(open(OUT_T / "honorato_mauer_panel_tests.tsv"),
                            delimiter="\t"):
        if (r["method"] != "RFMix" or r["ancestry"] != "AMR"
                or r["group1"] != BASELINE):
            continue
        out[(r["cohort"], r["density"], r["group2"])] = (
            float(r["mean_difference"]), float(r["diff_lo"]),
            float(r["diff_hi"]), r["p_adj_signif"])
    return out


def _tint(hexcolour, frac):
    """Blend towards white; frac 0 keeps the colour, 1 is white."""
    r, g, b = (int(hexcolour[i:i + 2], 16) for i in (1, 3, 5))
    mix = lambda c: int(round(c + (255 - c) * frac))
    return f"#{mix(r):02X}{mix(g):02X}{mix(b):02X}"


COHORTS = ["Brazilian-like", "Mexican-like"]
DENS = [("WGS", "whole-genome sequence"), ("GSA_chip", "GSA array")]


def _xrange(d, panels):
    """x limits wide enough for the bars, their intervals and their stars."""
    vals = [x for (c, k, p), row in d.items() if p in panels
            for x in row[:3]] + [0.0]
    lo, hi = min(vals) * 100, max(vals) * 100
    span = max(hi - lo, 1e-9)
    return lo - 0.14 * span, hi + 0.22 * span, 0.022 * span


def _draw_block(axC, axes, d, comp, panels, show_x, star_everywhere=True):
    """One horizontal block: composition, then one subplot per cohort."""
    ys = list(range(len(panels)))[::-1]

    for yi, panel in zip(ys, panels):
        tot, left = comp[panel]["n"], 0.0
        for _, cnt, src in comp[panel]["segments"]:
            w = 100.0 * cnt / tot
            axC.barh(yi, w, left=left, height=0.6, color=SRC_COLOUR[src],
                     edgecolor="white", linewidth=0.9)
            left += w
    axC.set_xlim(0, 100)
    axC.set_yticks(ys)
    axC.set_yticklabels(
        [f"{SHORT[p]}\n$\\bf{{n={comp[p]['n']}}}$ · {comp[p]['n_pops']} "
         f"pop{'' if comp[p]['n_pops'] == 1 else 's'}" for p in panels],
        fontsize=9.5, color=NAVY, linespacing=1.5)

    x_lo, x_hi, pad = _xrange(d, panels)
    bh = 0.62 / len(DENS)
    for ax, coh in zip(axes, COHORTS):
        for yi, panel in zip(ys, panels):
            missing = [k for k, (dk, _) in enumerate(DENS)
                       if panel != BASELINE and d.get((coh, dk, panel)) is None]
            for k, (dkey, _) in enumerate(DENS):
                off = (k - (len(DENS) - 1) / 2) * bh
                yy = yi - off
                if panel == BASELINE:
                    continue
                got = d.get((coh, dkey, panel))
                if got is None:
                    # label the absence once per row, not once per density
                    if k == missing[0]:
                        ax.text(pad, yi, "not run", va="center", ha="left",
                                fontsize=8, style="italic", color="#97A0A8")
                    continue
                val, lo, hi, stars = got
                ax.barh(yy, 100 * val, height=bh * 0.84, zorder=2,
                        edgecolor="none",
                        color=_tint(COHORT_COLOUR[coh], 0.0 if k == 0 else 0.5))
                ax.plot([100 * lo, 100 * hi], [yy, yy], color=NAVY, lw=1.0,
                        zorder=3, solid_capstyle="butt", marker="|",
                        markersize=4.5, markeredgewidth=1.0)
                if stars and stars != "ns":
                    end = 100 * (hi if val >= 0 else lo)
                    ax.text(end + (pad if val >= 0 else -pad), yy, stars,
                            va="center", ha="left" if val >= 0 else "right",
                            fontsize=8, color="#55606B")
            if panel == BASELINE:
                ax.text(pad, yi, "baseline", va="center", ha="left",
                        fontsize=8.5, style="italic", color=NAVY)
        ax.axvline(0, color=NAVY, lw=1.3, zorder=4)
        ax.set_xlim(x_lo, x_hi)
        ax.set_yticks([])
        ax.xaxis.grid(True, color="#EDEFF1", lw=0.8)
        ax.set_axisbelow(True)

    for ax in (axC,) + tuple(axes):
        ax.set_ylim(-0.75, len(panels) - 0.25)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.spines["bottom"].set_color("#C9CED3")
        ax.tick_params(axis="x", labelsize=8.5, colors="#55606B",
                       labelbottom=show_x)
        if not show_x:
            ax.spines["bottom"].set_visible(False)


def build(comp, ours, theirs, outstem):
    d = deltas()
    fig = plt.figure(figsize=(15.0, 10.2))
    gs = fig.add_gridspec(
        2, 3, height_ratios=[len(ours), len(theirs)],
        width_ratios=[1.12, 1.0, 1.0], hspace=0.30, wspace=0.075,
        left=0.165, right=0.975, top=0.805, bottom=0.135)
    top = [fig.add_subplot(gs[0, j]) for j in range(3)]
    bot = [fig.add_subplot(gs[1, j]) for j in range(3)]

    _draw_block(top[0], top[1:], d, comp, ours, show_x=True)
    _draw_block(bot[0], bot[1:], d, comp, theirs, show_x=True)

    # cohort headings, once, over the top block
    for ax, coh in zip(top[1:], COHORTS):
        ax.set_title(coh, loc="left", fontsize=11.5,
                     color=COHORT_COLOUR[coh], fontweight="bold", pad=24)
        ax.annotate("", xy=(0.0, 1.075), xytext=(0.30, 1.075),
                    xycoords="axes fraction",
                    arrowprops=dict(arrowstyle="-", lw=3.0,
                                    color=COHORT_COLOUR[coh]))
    top[0].set_title("What is in the panel", loc="left", fontsize=11,
                     color=NAVY, fontweight="bold", pad=24)

    # block headings
    top[0].text(-0.40, 0.5, "OUR PANELS", transform=top[0].transAxes,
                rotation=90, va="center", ha="center", fontsize=9,
                color=NAVY, fontweight="bold")
    bot[0].text(-0.40, 0.5, "LARGER, SINGLE-\nPOPULATION PANELS",
                transform=bot[0].transAxes, rotation=90, va="center",
                ha="center", fontsize=9, color="#7C868F", linespacing=1.3)

    # axis labels, once per column, under the lower block
    bot[0].set_xlabel("composition of the panel's Indigenous American\n"
                      "reference component (% of its samples)",
                      fontsize=9.5, color=NAVY)
    for ax in bot[1:]:
        ax.set_xlabel("change in Indigenous American true-positive rate\n"
                      "(percentage points, vs the HGDP panel)",
                      fontsize=9.5, color=NAVY)
    for ax in top[1:]:
        ax.set_xlabel("note the scale: the block below is ~4x wider",
                      fontsize=8, color="#97A0A8", style="italic", labelpad=2)

    handles = [Patch(facecolor=SRC_COLOUR[s], edgecolor="white", label=s)
               for s in SRC_ORDER]
    handles += [Patch(facecolor=_tint(COHORT_COLOUR[c], 0.0 if k == 0 else 0.5),
                      edgecolor="none", label=f"{c}, {lab}")
                for c in COHORTS for k, (_, lab) in enumerate(DENS)]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False,
               fontsize=8.8, bbox_to_anchor=(0.5, 0.002), handlelength=1.5,
               columnspacing=1.6)

    fig.suptitle("The Indigenous American genomes we add improve inference in "
                 "both cohorts; a bigger single-population panel does not",
                 fontsize=13.5, color=NAVY, fontweight="bold", y=0.975)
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


# Rows run in the order the panels were BUILT, not by size: the figure is
# about what each addition bought. The two panels from the published
# benchmark follow, below a divider, as the larger-but-narrower contrast.
OURS = ["NAT_HGDP", "NAT_HGDPMXB", "NAT_HGDPMXB_FULL", "NAT_HOMOG"]
THEIRS = ["NAT_PEL", "NAT_PEL_EAS"]


def main():
    comp = composition(population_map())
    order = OURS + THEIRS

    print("panel composition, counted from reference_ids/:")
    for p in order:
        c = comp[p]
        print(f"  {SHORT[p]:12} n={c['n']:4d}  Indigenous American="
              f"{c['n_indig']:4d}  populations={c['n_pops']:3d}  "
              f"effective={c['eff_pops']:5.2f}  unlabelled={c['n_unlabelled']}")
    print(f"  unlabelled identifiers across all panels: "
          f"{sum(c['n_unlabelled'] for c in comp.values())} "
          f"(banked in the East Asian block)")

    write_table(comp, sorted(PANEL_LISTS, key=lambda p: comp[p]["n"]))
    build(comp, OURS, THEIRS, "fig_composition_vs_size")


if __name__ == "__main__":
    main()
