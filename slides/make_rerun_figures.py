#!/usr/bin/env python3
"""
Figures for the 3-way LAI accuracy rerun (Dec 2026).

Two questions the rerun added that slides/make_figures.py was not built for:
a second cohort scored on its own (Mexican-like, 50/45/5 at gen 16, rather
than the Brazilian proportions the August pilot gave it), and a second
caller (FLARE) on the same grid.

  fig_nat_f1_by_panel.png   Indigenous American F1 against the reference
                            panel, for both cohorts x both callers x both
                            densities. The reference-panel result.
  fig_ancestry_by_cohort.png  F1 per ancestry, showing why the hardest
                            ancestry differs between the cohorts: NAT is
                            15% of the Brazilian-like genome and 50% of the
                            Mexican-like one, AFR 25% and 5%.

Reads results/accuracy_pilot*/accuracy_summary.tsv (eight sets). Writes
slides/figures/. Needs matplotlib, which the cluster's shapeit5 env lacks --
run this off the cluster, as with make_figures.py and make_metrics_table.py.
"""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / "slides" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

# Spring TAC theme3, as CLAUDE.md fixes them
NAVY, TEAL, ORANGE, FOREST = "#0E2841", "#156082", "#E97132", "#196B24"
COHORT_COLOUR = {"Brazilian-like": ORANGE, "Mexican-like": TEAL}
ANC_COLOUR = {"NAT": "#A02B93", "EUR": FOREST, "AFR": NAVY}

SETS = [("RFMix", "WGS", "Brazilian-like", "accuracy_pilot"),
        ("RFMix", "chip", "Brazilian-like", "accuracy_pilot_chip_gsa"),
        ("FLARE", "WGS", "Brazilian-like", "accuracy_pilot_flare"),
        ("FLARE", "chip", "Brazilian-like", "accuracy_pilot_flare_chip_gsa"),
        ("RFMix", "WGS", "Mexican-like", "accuracy_pilot_MexLike"),
        ("RFMix", "chip", "Mexican-like", "accuracy_pilot_chip_gsa_MexLike"),
        ("FLARE", "WGS", "Mexican-like", "accuracy_pilot_flare_MexLike"),
        ("FLARE", "chip", "Mexican-like", "accuracy_pilot_flare_chip_gsa_MexLike")]

PANELS = [("NAT_HGDP", "HGDP\n(31)"), ("NAT_PEL", "PEL\n(86)"),
          ("NAT_PEL_EAS", "PEL+EAS\n(587)"), ("NAT_HGDPMXB", "+25 MXB\n(56)"),
          ("NAT_HGDPMXB_FULL", "+50 MXB\n(81)"), ("NAT_HOMOG", "Homog.\n(88)")]

D = {}
for method, dens, cohort, d in SETS:
    p = REPO / "results" / d / "accuracy_summary.tsv"
    if not p.exists():
        print(f"note: {d} not scored yet -- skipped")
        continue
    with open(p) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            D[(method, dens, cohort, r["panel"], r["ancestry"])] = r


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=9, colors="#333")
    ax.grid(axis="y", color="#DDD", linewidth=0.6)
    ax.set_axisbelow(True)


def fig_nat_f1_by_panel():
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.2), sharey=True)
    for col, method in enumerate(("RFMix", "FLARE")):
        for row, dens in enumerate(("WGS", "chip")):
            ax = axes[row][col]
            xs = range(len(PANELS))
            for cohort in ("Brazilian-like", "Mexican-like"):
                ys, xk = [], []
                for i, (key, _) in enumerate(PANELS):
                    r = D.get((method, dens, cohort, key, "NAT"))
                    if r:
                        xk.append(i); ys.append(float(r["weighted_f1"]))
                ax.plot(xk, ys, "o-", color=COHORT_COLOUR[cohort], linewidth=2,
                        markersize=6, label=cohort)
            # the baseline every panel is tested against
            ax.axvline(0, color="#BBB", linestyle=":", linewidth=1)
            ax.set_xticks(list(xs))
            ax.set_xticklabels([lbl for _, lbl in PANELS], fontsize=8)
            ax.set_title(f"{method} · {'whole genome' if dens == 'WGS' else 'GSA array'}",
                         fontsize=11, color=NAVY, fontweight="bold")
            _style(ax)
            if col == 0:
                ax.set_ylabel("Indigenous American F1", fontsize=10, color="#333")
    axes[0][0].legend(frameon=False, fontsize=9, loc="lower left")
    axes[0][0].set_ylim(0.85, 1.0)
    fig.suptitle("Indigenous American accuracy against the reference panel used",
                 fontsize=13, color=NAVY, fontweight="bold", y=0.98)
    fig.text(0.5, 0.005,
             "Panel sizes are the Indigenous American component; every panel shares the same "
             "European (74 IBS) and African (72 YRI) reference.\n"
             "Dotted line marks the HGDP baseline each panel is compared with. "
             "30 simulated individuals per cohort, 22 chromosomes.",
             ha="center", fontsize=8, color="#555", style="italic")
    fig.tight_layout(rect=(0, 0.045, 1, 0.95))
    out = OUT / "fig_nat_f1_by_panel.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"wrote {out}")


def fig_ancestry_by_cohort():
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
    # the simulated proportions, which are what make the two panels differ
    share = {"Brazilian-like": {"NAT": 0.15, "EUR": 0.60, "AFR": 0.25},
             "Mexican-like": {"NAT": 0.50, "EUR": 0.45, "AFR": 0.05}}
    for ax, cohort in zip(axes, ("Brazilian-like", "Mexican-like")):
        width = 0.2
        for j, anc in enumerate(("NAT", "EUR", "AFR")):
            vals, labels = [], []
            for method in ("RFMix", "FLARE"):
                for dens in ("WGS", "chip"):
                    r = D.get((method, dens, cohort, "NAT_HOMOG", anc))
                    vals.append(float(r["weighted_f1"]) if r else 0.0)
                    labels.append(f"{method}\n{dens}")
            ax.bar([x + (j - 1) * width for x in range(len(vals))], vals,
                   width=width, color=ANC_COLOUR[anc],
                   label=f"{anc} ({share[cohort][anc]:.0%} of genome)")
        ax.set_xticks(range(4))
        ax.set_xticklabels(labels, fontsize=8)
        ax.set_title(cohort, fontsize=11, color=COHORT_COLOUR[cohort],
                     fontweight="bold")
        ax.set_ylim(0.80, 1.0)
        _style(ax)
        ax.legend(frameon=False, fontsize=8, loc="lower left")
    axes[0].set_ylabel("F1", fontsize=10, color="#333")
    fig.suptitle("Which ancestry is hardest depends on how much of the genome it is",
                 fontsize=12.5, color=NAVY, fontweight="bold")
    fig.text(0.5, 0.005,
             "Homogeneous reference panel (88 Indigenous American genomes). African precision "
             "falls in the Mexican-like cohort because AFR is 5% of that genome:\n"
             "the same per-site error rate lands in a far smaller class.",
             ha="center", fontsize=8, color="#555", style="italic")
    fig.tight_layout(rect=(0, 0.06, 1, 0.94))
    out = OUT / "fig_ancestry_by_cohort.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"wrote {out}")


if __name__ == "__main__":
    if not D:
        raise SystemExit("no accuracy_summary.tsv found under results/ -- nothing to plot")
    fig_nat_f1_by_panel()
    fig_ancestry_by_cohort()
