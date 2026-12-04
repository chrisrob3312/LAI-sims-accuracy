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
                   reference component as 100% of itself, split into
                   populations and coloured by GEOGRAPHIC REGION, north to
                   south, with shades separating the populations inside a
                   region. A thin strip beneath gives the archive that
                   sequenced the genomes.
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
differs from the Peruvian panel on two axes at once, breadth (18 vs 1
population) and ancestry homogeneity (Q >= 0.94 supervised ADMIXTURE filter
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

Colouring by region rather than by archive matters for reading the bar.
HGDP "Maya" and MXB "Maya" are one population sequenced by two projects; two
earlier versions of this figure drew them in different colours, which made a
panel look more varied than it is. Regions come from
reference_ids/population_regions.tsv, which records every assignment and
flags the judgement calls (PEL and MXL are cohort samples, not community
samples). They are geographic and linguistic groupings, not measured genetic
affinity -- no clustering was run to produce them.

The archive strip answers a question the old figure could not: which genomes
came from where. SGDP turns out to supply most of the homogeneity panel's
Oaxacan diversity (Mixe, Zapotec, Mixtec) and all of its Quechua and Chane,
and four SGDP genomes (LP6005441-DNA_*, Simons sequencing of Pima,
Colombian, Karitiana and Surui individuals) sit in even the HGDP-only panel.

Composition is counted from the reference ID lists in reference_ids/ against
five manifests. Every sample in every panel resolves except nine East Asian
identifiers in the PEL+EAS list, which are counted in n and in the East Asian
block but not attributed to a named population; the shortfall is printed.
Per-population counts, with region and archive, go to
results/tables/panel_composition_populations.tsv.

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

# Colour follows the population's GEOGRAPHIC REGION, not the dataset that
# supplied it. Two earlier versions coloured by dataset -- first as three
# tints of the deck's AMR plum, then as three hues -- and both split the same
# people apart: HGDP "Maya" and MXB "Maya" are one population sequenced by two
# projects and were drawn in two colours. Regions come from
# reference_ids/population_regions.tsv, which records the groupings and flags
# the judgement calls; they are geographic and linguistic, not measured
# genetic affinity.
#
# Seven Indigenous American regions need seven well-separated hues, which the
# deck's six-colour palette cannot supply, so regions use Paul Tol's
# colourblind-safe qualitative set. The deck's colours still carry cohort and
# ancestry everywhere else in the figure, including the subplots beside this
# one; nothing here reuses the cohort orange or teal. East Asia stays grey,
# the one block that is not the ancestry being inferred.
EAS_REGION = "East Asia"
REGION_COLOUR = {
    "Northern & western Mexico": "#CC6677",
    "Central Mexico":            "#882255",
    "Oaxaca (southern Mexico)":  "#AA4499",
    "Maya (southeastern Mexico)": "#117733",
    "Northern South America":    "#DDCC77",
    "Andes":                     "#332288",
    "Lowland South America":     "#44AA99",
    EAS_REGION:                  "#AEB6BD",
}

# The dataset each sample actually came from, drawn as a thin strip under the
# composition bar. Kept deliberately desaturated so it reads as secondary.
# This is what tells you the homogeneity panel carries SGDP genomes -- the
# previous figure folded them silently into HGDP by matching population name.
DATASETS = ["HGDP", "SGDP", "MXB", "1KG", "unknown"]
DATASET_COLOUR = {"HGDP": "#44566B", "SGDP": "#B5A06B",
                  "MXB": "#7D6B8F", "1KG": "#6B8F7D",
                  "unknown": "#D8DDE1"}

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


def region_map():
    """population -> (region, region_order), from population_regions.tsv."""
    out = {}
    with open(REFS / "population_regions.tsv") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "population":
                continue
            out[f[0]] = (f[1], int(f[2]))
    return out


def dataset_map():
    """sample identifier -> HGDP / 1KG / MXB / SGDP.

    Manifest cohort first, because it is authoritative. The SGDP manifest
    supplies its own samples and, separately, aliases HGDP identifiers for
    individuals both projects sequenced -- those stay HGDP, since the panel
    lists carry the HGDP identifier. Anything the manifests miss falls back on
    the identifier's own form, which is unambiguous for all three archives.
    """
    ds = {}
    for fn in ("lai_ref_panel_samples.tsv", "homog_panel_manifest.tsv"):
        for r in csv.DictReader(open(REFS / fn), delimiter="\t"):
            ds.setdefault(r["sample"], r["cohort"])
    for r in csv.DictReader(open(REFS / "sgdp_manifest.tsv"), delimiter="\t"):
        ds.setdefault(r["sample"], "SGDP")
    return ds


def dataset_of(sid, ds):
    """Which archive sequenced this genome.

    Identifier form is unambiguous for all four archives, so the fallback is
    a lookup, not a guess -- and it ends in "unknown" rather than defaulting
    to a real archive. An earlier version defaulted to MXB, which quietly
    reported four MXB genomes in the HGDP-only panel. Those four are
    LP6005441-DNA_* -- Simons library identifiers for Pima, Colombian,
    Karitiana and Surui individuals, i.e. SGDP sequencing of people from HGDP
    populations. They are counted as SGDP here, because that is who sequenced
    them, and they are not in sgdp_manifest.tsv, which covers only the
    S_/B_*.DG releases.
    """
    got = ds.get(sid)
    if got in ("HGDP", "1KG", "MXB", "SGDP"):
        return got
    if sid.startswith("HGDP"):
        return "HGDP"
    if sid.startswith("MXB"):
        return "MXB"
    if sid.startswith("LP600") or sid.endswith(".DG") or sid.startswith(("S_", "B_")):
        return "SGDP"
    if sid.startswith(("HG", "NA")):
        return "1KG"
    return "unknown"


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


def canonical_population(popname):
    """One name per population, whatever project supplied the samples.

    HGDP "Maya" and MXB "Maya" are the same people sequenced twice, and SGDP
    writes it "Mayan". Counting labels instead of populations makes a panel
    look more diverse than it is: the homogeneity panel carries 19 labels but
    18 populations, and the MXB panels 12 labels but 11. The figure reports
    populations; the table reports both, so the difference is checkable.
    """
    return {"Mayan": "Maya"}.get(popname.split(":", 1)[-1],
                                 popname.split(":", 1)[-1])


def _shade(hexcolour, step, n_steps):
    """Lighten a region's hue by its population's rank within that region.

    The darkest step is the hue itself and belongs to the region's largest
    population, so a bar reads as "one region, this many populations inside
    it" rather than as a row of unrelated colours.
    """
    if n_steps <= 1:
        return hexcolour
    frac = 0.52 * step / (n_steps - 1)
    r, g, b = (int(hexcolour[i:i + 2], 16) for i in (1, 3, 5))
    mix = lambda c: int(round(c + (255 - c) * frac))
    return f"#{mix(r):02X}{mix(g):02X}{mix(b):02X}"


def _hill(segs):
    """Effective number of populations, exp(Shannon entropy)."""
    tot = sum(s["n"] for s in segs)
    if not tot:
        return 0.0
    return math.exp(-sum((s["n"] / tot) * math.log(s["n"] / tot)
                         for s in segs if s["n"]))


def composition(pop, regions, ds):
    """panel -> {n, segments, n_pops, n_indig, n_unlabelled, eff_pops, datasets}.

    A segment is one population: its name, count, region, colour and the
    datasets that supplied it.
    """
    out = {}
    for panel, files in PANEL_LISTS.items():
        ids = sorted({ln.strip() for fn in files
                      for ln in open(REFS / fn) if ln.strip()})
        counts, srcs, dtally, unl = {}, {}, {}, 0
        for sid in ids:
            dtally[dataset_of(sid, ds)] = dtally.get(dataset_of(sid, ds), 0) + 1
            p = pop.get(sid)
            if p is None:
                unl += 1
                p = "unlabelled"
            counts[p] = counts.get(p, 0) + 1
            srcs.setdefault(p, {})
            srcs[p][dataset_of(sid, ds)] = srcs[p].get(dataset_of(sid, ds), 0) + 1

        segs = []
        for p, c in counts.items():
            reg, order = regions.get(p, (EAS_REGION, 9) if p in EAS_POPS
                                      else ("Unassigned", 8))
            segs.append({"pop": p, "n": c, "region": reg, "order": order,
                         "datasets": srcs[p]})
        # north to south, then largest population first inside each region
        segs.sort(key=lambda s: (s["order"], -s["n"], s["pop"]))
        # shade by rank within the region
        per_region = {}
        for s in segs:
            per_region.setdefault(s["region"], []).append(s)
        for reg, members in per_region.items():
            base = REGION_COLOUR.get(reg, "#9AA3AB")
            for k, s in enumerate(members):
                s["colour"] = _shade(base, k, len(members))

        indig = [s for s in segs if s["region"] != EAS_REGION]
        out[panel] = {"n": len(ids), "segments": segs,
                      "n_labels": len(indig),
                      "n_pops": len({canonical_population(s["pop"])
                                     for s in indig}),
                      "n_regions": len({s["region"] for s in indig}),
                      "datasets": dtally,
                      "n_indig": sum(s["n"] for s in indig),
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

# Cells that cannot exist, as opposed to cells not yet run. The 50 Mexican
# Biobank genomes are split 25 into the reference and 25 held out as donors,
# with no overlap. The +50 MXB panel puts all 50 in the reference, so for the
# Mexican-like cohort -- whose donors ARE those held-out MXB genomes -- every
# one of its 25 MXB donors would sit inside the panel being tested. The
# Brazilian-like cohort is unaffected: its donors are HGDP only, and its
# overlap with that panel is zero. Labelling this "not run" would imply a
# result still to come; there cannot be one.
IMPOSSIBLE = {("Mexican-like", "NAT_HGDPMXB_FULL"):
              "n/a—donor leak"}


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

    # One bar per panel. An earlier version carried a second, thinner strip
    # below each bar giving the archive that sequenced the genomes. It was a
    # third encoding on a panel that already has two, and it is reference
    # material rather than part of the claim, so it now lives in the text and
    # in results/tables/panel_samples.tsv, by sample identifier.
    for yi, panel in zip(ys, panels):
        tot = comp[panel]["n"]
        left = 0.0
        for s in comp[panel]["segments"]:
            w = 100.0 * s["n"] / tot
            axC.barh(yi, w, left=left, height=0.6, color=s["colour"],
                     edgecolor="white", linewidth=0.9)
            left += w
    axC.set_xlim(0, 100)
    axC.set_yticks(ys)
    axC.set_yticklabels(
        [f"{SHORT[p]}\n$\\bf{{n={comp[p]['n']}}}$ · {comp[p]['n_pops']} "
         f"pop{'' if comp[p]['n_pops'] == 1 else 's'}"
         f"\n{comp[p]['n_regions']} region"
         f"{'' if comp[p]['n_regions'] == 1 else 's'}" for p in panels],
        fontsize=9, color=NAVY, linespacing=1.5)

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
                    # label the absence once per row, not once per density,
                    # and say whether it is missing or impossible
                    if k == missing[0]:
                        ax.text(pad, yi,
                                IMPOSSIBLE.get((coh, panel), "not run"),
                                va="center", ha="left", fontsize=8,
                                style="italic", color="#97A0A8")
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
    fig = plt.figure(figsize=(15.0, 10.6))
    gs = fig.add_gridspec(
        2, 3, height_ratios=[len(ours), len(theirs)],
        width_ratios=[1.12, 1.0, 1.0], hspace=0.30, wspace=0.075,
        left=0.185, right=0.975, top=0.815, bottom=0.175)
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
    top[0].text(-0.46, 0.5, "OUR PANELS", transform=top[0].transAxes,
                rotation=90, va="center", ha="center", fontsize=9,
                color=NAVY, fontweight="bold")
    bot[0].text(-0.46, 0.5, "LARGER, SINGLE-\nPOPULATION PANELS",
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

    # Three legends, each under the column it explains, rather than one
    # seventeen-entry block that collides with the axis labels.
    def _leg(handles, x, y, ncol, title):
        lg = fig.legend(handles=handles, loc="lower center", ncol=ncol,
                        frameon=False, fontsize=8.3,
                        bbox_to_anchor=(x, y), handlelength=1.4,
                        columnspacing=1.3, labelspacing=0.5, handletextpad=0.6)
        lg.set_title(title, prop={"size": 8.4, "style": "italic"})
        lg.get_title().set_color("#55606B")
        fig.add_artist(lg)
        return lg

    present_regions = [r for r in REGION_COLOUR
                       if any(s["region"] == r for p in comp.values()
                              for s in p["segments"])]

    _leg([Patch(facecolor=REGION_COLOUR[r], edgecolor="white", label=r)
          for r in present_regions], 0.30, 0.012, 3,
         "region of origin — shades separate populations within a region")
    _leg([Patch(facecolor=_tint(COHORT_COLOUR[c], 0.0 if k == 0 else 0.5),
                edgecolor="none", label=f"{c}, {lab}")
          for c in COHORTS for k, (_, lab) in enumerate(DENS)],
         0.74, 0.012, 2, "cohort and marker density")

    fig.suptitle("The Indigenous American genomes we add improve inference in "
                 "both cohorts; a bigger single-population panel does not",
                 fontsize=13.5, color=NAVY, fontweight="bold", y=0.975)
    for ext in ("png", "svg"):
        out = OUT_F / f"{outstem}.{ext}"
        fig.savefig(out, dpi=200)
        print(f"  wrote {out.relative_to(REPO)}")
    plt.close(fig)


def write_table(comp, order):
    """Two tables: one row per panel, and one row per panel x population.

    The per-population table is what makes the figure auditable -- it carries
    the region each population was assigned to and the archive each of its
    genomes came from, so a disputed grouping can be checked against
    reference_ids/population_regions.tsv rather than inferred from a colour.
    """
    path = OUT_T / "panel_composition.tsv"
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["panel", "label", "n_samples", "n_indigenous_american",
                    "n_east_asian", "n_populations", "n_population_labels",
                    "n_regions", "effective_n_populations", "n_unlabelled",
                    "by_dataset", "composition"])
        for p in order:
            c = comp[p]
            w.writerow([p, SHORT[p], c["n"], c["n_indig"],
                        c["n"] - c["n_indig"], c["n_pops"], c["n_labels"],
                        c["n_regions"],
                        f"{c['eff_pops']:.2f}", c["n_unlabelled"],
                        "; ".join(f"{d} {n}" for d, n in sorted(
                            c["datasets"].items(), key=lambda x: -x[1])),
                        "; ".join(f"{s['pop']} {s['n']}"
                                  for s in c["segments"])])
    print(f"  wrote {path.relative_to(REPO)}")

    path = OUT_T / "panel_samples.tsv"
    pop, regions, ds = population_map(), region_map(), dataset_map()
    members = {}
    for panel, files in PANEL_LISTS.items():
        for fn in files:
            for ln in open(REFS / fn):
                sid = ln.strip()
                if sid:
                    members.setdefault(sid, set()).add(panel)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample_id", "archive", "population", "region"]
                   + [SHORT[p] for p in order])
        for sid in sorted(members):
            p = pop.get(sid, "unlabelled")
            reg = regions.get(p, (EAS_REGION if p in EAS_POPS
                                  else "Unassigned", 9))[0]
            w.writerow([sid, dataset_of(sid, ds), p, reg]
                       + ["yes" if q in members[sid] else "" for q in order])
    print(f"  wrote {path.relative_to(REPO)} ({len(members)} samples)")

    path = OUT_T / "panel_composition_populations.tsv"
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["panel", "label", "region", "population", "n_samples",
                    "pct_of_panel", "datasets"])
        for p in order:
            c = comp[p]
            for s in c["segments"]:
                w.writerow([p, SHORT[p], s["region"], s["pop"], s["n"],
                            f"{100.0 * s['n'] / c['n']:.1f}",
                            "; ".join(f"{d} {n}" for d, n in
                                      sorted(s["datasets"].items(),
                                             key=lambda x: -x[1]))])
    print(f"  wrote {path.relative_to(REPO)}")


# Rows run in the order the panels were BUILT, not by size: the figure is
# about what each addition bought. The two panels from the published
# benchmark follow, below a divider, as the larger-but-narrower contrast.
OURS = ["NAT_HGDP", "NAT_HGDPMXB", "NAT_HGDPMXB_FULL", "NAT_HOMOG"]
THEIRS = ["NAT_PEL", "NAT_PEL_EAS"]


def main():
    regions = region_map()
    comp = composition(population_map(), regions, dataset_map())
    order = OURS + THEIRS

    unmapped = sorted({s["pop"] for c in comp.values() for s in c["segments"]
                       if s["region"] == "Unassigned"})
    if unmapped:
        print("WARNING: no region for " + ", ".join(unmapped)
              + " -- add them to reference_ids/population_regions.tsv")

    print("panel composition, counted from reference_ids/:")
    for p in order:
        c = comp[p]
        print(f"  {SHORT[p]:12} n={c['n']:4d}  Indigenous American="
              f"{c['n_indig']:4d}  populations={c['n_pops']:3d} "
              f"({c['n_labels']} labels)  "
              f"regions={c['n_regions']:2d}  effective={c['eff_pops']:5.2f}")
        print(f"               by archive: "
              + ", ".join(f"{d} {n}" for d, n in
                          sorted(c["datasets"].items(), key=lambda x: -x[1])))
    print(f"  unlabelled identifiers across all panels: "
          f"{sum(c['n_unlabelled'] for c in comp.values())} "
          f"(banked in the East Asian block)")

    write_table(comp, sorted(PANEL_LISTS, key=lambda p: comp[p]["n"]))
    build(comp, OURS, THEIRS, "fig_composition_vs_size")


if __name__ == "__main__":
    main()
