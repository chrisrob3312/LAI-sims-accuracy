#!/usr/bin/env python3
"""
Where the wrong calls go: directed error modes, per panel and cohort.

The pooled accuracy tables say HOW MANY calls are wrong. They cannot say what
the wrong calls were instead, because a false positive for one ancestry is a
false negative for another and the pooled counts do not record which. This
reads the counted truth-by-call pairs from results/tables/confusion/ and
answers it directly.

The finding, and it is the same in both cohorts, both callers and both
densities: an Indigenous American miscall is a EUROPEAN call, about seven
times more often than an African one, and every panel effect -- improvement
or damage -- is almost entirely an Indigenous-American-to-European exchange
with the African rate nearly flat. That agrees with Honorato-Mauer et al.
2025, who report miscalls most often calling European at true Indigenous
American sites, and it overturns an earlier reading of ours that had inferred
the opposite from pooled counts for the Brazilian-like cohort.

Writes results/tables/confusion_summary.tsv (one row per cohort, caller,
density, panel and true ancestry) and slides/figures/fig_error_modes.{png,svg}.

Coverage is carried through rather than assumed: each row reports how many of
the 22 chromosomes contributed, so a partial arm cannot be read as a whole
one. Needs matplotlib; run off the cluster.
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

REPO = Path(__file__).resolve().parent.parent
SRC = REPO / "results" / "tables" / "confusion"
OUT_F = REPO / "slides" / "figures"; OUT_F.mkdir(parents=True, exist_ok=True)
OUT_T = REPO / "results" / "tables"

NAVY, TEAL, ORANGE = "#0E2841", "#156082", "#E97132"
COHORT_COLOUR = {"Brazilian-like": ORANGE, "Mexican-like": TEAL}
# the two destinations a true Indigenous American site can be miscalled as
DEST_COLOUR = {"EUR": "#156082", "AFR": "#E97132"}

FILES = {
    ("Brazilian-like", "RFMix", "WGS"):      "confusion_Brasa_NAT_rfmix_wgs.tsv",
    ("Brazilian-like", "RFMix", "array"):    "confusion_Brasa_NAT_rfmix_chip.tsv",
    ("Brazilian-like", "FLARE", "WGS"):      "confusion_Brasa_NAT_flare_wgs.tsv",
    ("Brazilian-like", "FLARE", "array"):    "confusion_Brasa_NAT_flare_chip.tsv",
    ("Mexican-like",   "RFMix", "WGS"):      "confusion_MexLike_NATMXB_rfmix_wgs.tsv",
    ("Mexican-like",   "RFMix", "array"):    "confusion_MexLike_NATMXB_rfmix_chip.tsv",
    ("Mexican-like",   "FLARE", "WGS"):      "confusion_MexLike_NATMXB_flare_wgs.tsv",
    ("Mexican-like",   "FLARE", "array"):    "confusion_MexLike_NATMXB_flare_chip.tsv",
}
PANELS = ["NAT_HGDP", "NAT_HGDPMXB", "NAT_HGDPMXB_FULL", "NAT_HOMOG",
          "NAT_PEL", "NAT_PEL_EAS"]
SHORT = {"NAT_HGDP": "HGDP", "NAT_HGDPMXB": "+25\nMXB",
         "NAT_HGDPMXB_FULL": "+50\nMXB", "NAT_HOMOG": "Homog-\neneous",
         "NAT_PEL": "PEL\nonly", "NAT_PEL_EAS": "PEL\n+EAS"}
ANCS = ["NAT", "EUR", "AFR"]
PRETTY = {"NAT": "Indigenous American", "EUR": "European", "AFR": "African"}


def load():
    """(cohort, caller, density) -> {(panel, true): {called: n, '_chr': set}}."""
    out = {}
    for key, fn in FILES.items():
        p = SRC / fn
        if not p.exists():
            print(f"note: {fn} missing -- skipped")
            continue
        d = {}
        for r in csv.DictReader(open(p), delimiter="\t"):
            k = (r["panel"], r["true_ancestry"])
            cell = d.setdefault(k, {"_chr": set()})
            cell[r["called_ancestry"]] = cell.get(r["called_ancestry"], 0) + int(r["n"])
            cell["_chr"].add(r["chr"])
        out[key] = d
    return out


def write_table(data):
    path = OUT_T / "confusion_summary.tsv"
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["cohort", "caller", "density", "panel", "true_ancestry",
                    "n_chromosomes", "n_true_sites", "pct_correct",
                    "pct_to_NAT", "pct_to_EUR", "pct_to_AFR"])
        for (coh, caller, dens), d in data.items():
            for panel in PANELS:
                for anc in ANCS:
                    cell = d.get((panel, anc))
                    if not cell:
                        continue
                    tot = sum(v for k, v in cell.items() if k != "_chr")
                    if not tot:
                        continue
                    pct = {a: 100.0 * cell.get(a, 0) / tot for a in ANCS}
                    w.writerow([coh, caller, dens, panel, anc,
                                len(cell["_chr"]), tot, f"{pct[anc]:.4f}",
                                f"{pct['NAT']:.4f}", f"{pct['EUR']:.4f}",
                                f"{pct['AFR']:.4f}"])
    print(f"  wrote {path.relative_to(REPO)}")


def build(data, caller="RFMix", outstem="fig_error_modes"):
    cohorts = ["Brazilian-like", "Mexican-like"]
    dens = [("WGS", "Whole-genome sequence"), ("array", "Genotyping array (GSA)")]
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.4), sharex=True)

    hi = 0.0
    for i, (dkey, _) in enumerate(dens):
        for coh in cohorts:
            d = data.get((coh, caller, dkey), {})
            for panel in PANELS:
                c = d.get((panel, "NAT"))
                if not c:
                    continue
                tot = sum(v for k, v in c.items() if k != "_chr")
                hi = max(hi, 100.0 * (c.get("EUR", 0) + c.get("AFR", 0)) / tot)

    for i, (dkey, dlabel) in enumerate(dens):
        for j, coh in enumerate(cohorts):
            ax = axes[i][j]
            d = data.get((coh, caller, dkey), {})
            for x, panel in enumerate(PANELS):
                c = d.get((panel, "NAT"))
                if not c:
                    ax.text(x, hi * 0.5, "n/a", ha="center", va="center",
                            fontsize=8, style="italic", color="#97A0A8")
                    continue
                tot = sum(v for k, v in c.items() if k != "_chr")
                eur = 100.0 * c.get("EUR", 0) / tot
                afr = 100.0 * c.get("AFR", 0) / tot
                ax.bar(x, eur, width=0.62, color=DEST_COLOUR["EUR"],
                       edgecolor="white", linewidth=0.8, zorder=2)
                ax.bar(x, afr, width=0.62, bottom=eur,
                       color=DEST_COLOUR["AFR"], edgecolor="white",
                       linewidth=0.8, zorder=2)
                ax.text(x, eur + afr + hi * 0.035, f"{eur + afr:.1f}",
                        ha="center", va="bottom", fontsize=7.8, color=NAVY)
                if len(c["_chr"]) < 22:
                    ax.text(x, hi * 0.06, f"{len(c['_chr'])}/22", ha="center",
                            va="bottom", fontsize=7, style="italic",
                            color="#B0472B")
            ax.set_xticks(range(len(PANELS)))
            ax.set_xticklabels([SHORT[p] for p in PANELS], fontsize=8.5,
                               color=NAVY, linespacing=1.3)
            ax.set_ylim(0, hi * 1.22)
            ax.tick_params(axis="y", labelsize=8.5, colors="#55606B")
            ax.yaxis.grid(True, color="#EDEFF1", lw=0.8)
            ax.set_axisbelow(True)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
            for s in ("bottom", "left"):
                ax.spines[s].set_color("#C9CED3")
            if j == 0:
                ax.set_ylabel("% of true Indigenous American sites\ncalled "
                              "as something else", fontsize=9.5, color=NAVY)
            if i == 0:
                ax.set_title(coh, loc="center", fontsize=11,
                             color=COHORT_COLOUR[coh], fontweight="bold",
                             pad=16)
            if j == 1:
                ax.text(1.035, 0.5, dlabel, transform=ax.transAxes,
                        rotation=270, ha="center", va="center", fontsize=9.5,
                        color=NAVY,
                        bbox=dict(facecolor="#D9DDE1", edgecolor="none",
                                  boxstyle="square,pad=0.42"))

    handles = [Patch(facecolor=DEST_COLOUR["EUR"], edgecolor="white",
                     label="miscalled European"),
               Patch(facecolor=DEST_COLOUR["AFR"], edgecolor="white",
                     label="miscalled African")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False,
               fontsize=9.5, bbox_to_anchor=(0.5, 0.055), handlelength=1.5,
               columnspacing=2.0)
    fig.suptitle("An Indigenous American miscall is a European call, "
                 "whatever the panel", fontsize=13.5, color=NAVY,
                 fontweight="bold", y=0.975)
    fig.text(0.5, 0.012,
             f"{caller}, counted from truth-by-call pairs over the 60 "
             "haplotypes and 22 autosomes. Numbers above the bars are the "
             "total miscall rate. A red n/22 marks an arm scored on fewer "
             "than 22 chromosomes.",
             ha="center", va="bottom", fontsize=8.3, color="#55606B",
             style="italic")
    fig.subplots_adjust(left=0.095, right=0.945, top=0.875, bottom=0.145,
                        hspace=0.16, wspace=0.13)
    for ext in ("png", "svg"):
        out = OUT_F / f"{outstem}.{ext}"
        fig.savefig(out, dpi=200)
        print(f"  wrote {out.relative_to(REPO)}")
    plt.close(fig)


def main():
    data = load()
    if not data:
        raise SystemExit(f"no confusion tables under {SRC}")
    write_table(data)
    build(data, "RFMix", "fig_error_modes")
    build(data, "FLARE", "fig_error_modes_flare")

    print("\nTrue Indigenous American sites, where they get called "
          "(RFMix, % of true NAT sites):\n")
    print(f"{'cohort':16}{'density':9}{'panel':20}{'correct':>9}"
          f"{'->EUR':>8}{'->AFR':>8}{'EUR/AFR':>9}{'chr':>6}")
    for (coh, caller, dens), d in data.items():
        if caller != "RFMix":
            continue
        for panel in PANELS:
            c = d.get((panel, "NAT"))
            if not c:
                continue
            tot = sum(v for k, v in c.items() if k != "_chr")
            nat = 100.0 * c.get("NAT", 0) / tot
            eur = 100.0 * c.get("EUR", 0) / tot
            afr = 100.0 * c.get("AFR", 0) / tot
            print(f"{coh:16}{dens:9}{panel:20}{nat:9.2f}{eur:8.2f}{afr:8.2f}"
                  f"{eur / afr:9.1f}{len(c['_chr']):>6}")


if __name__ == "__main__":
    main()
