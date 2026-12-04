#!/usr/bin/env python3
"""
Re-score the rerun in the exact convention Honorato-Mauer et al. 2025 use, so
our 3-way model can be set beside hers like for like.

Her unit of analysis, read off her Table S2: n1 = n2 = 60 per group, which is
30 simulated individuals x 2 haplotypes. So a TPR value is ONE HAPLOTYPE,
pooled across the chromosomes in that run, and the mean (SD) in her Table 1 is
over those 60 haplotypes. Her between-model tests are Wilcoxon on those 60
values with an adjusted p.

That is not the unit accuracy_v2.R reports. Its weighted_recall pools every
site in the arm, and its macro_mean_recall_hapchr averages over the ~1,320
(chromosome x haplotype) strata. Averaging each haplotype across all 22
autosomes FIRST collapses most of the between-chromosome variance: her SD for
the all-autosome 3-way WGS run is 0.025 for AMR, ours over strata is 0.171.
The two are not comparable, which is why this script exists.

Input: results/accuracy_long/<set>.tsv -- accuracy_v2.R's accuracy_long.tsv
(one row per track, panel, chr, hap, ancestry), staged from the cluster. They
are small, roughly 24k rows each. See the module docstring of
slides/make_metrics_table.py for the eight set names.

Outputs
    results/tables/honorato_mauer_tpr.tsv        mean (SD) per haplotype, n=60
    results/tables/honorato_mauer_panel_tests.tsv  pairwise Wilcoxon per arm

Needs numpy and scipy, so run off the cluster.
"""
from pathlib import Path
import csv
import itertools
import sys

import numpy as np
from scipy import stats

REPO = Path(__file__).resolve().parent.parent
LONG = REPO / "results" / "accuracy_long"
OUT = REPO / "results" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

# The eight arms, named as slides/make_metrics_table.py names them.
SETS = [
    ("RFMix", "WGS",      "Brazilian-like", "accuracy_pilot"),
    ("RFMix", "GSA_chip", "Brazilian-like", "accuracy_pilot_chip_gsa"),
    ("FLARE", "WGS",      "Brazilian-like", "accuracy_pilot_flare"),
    ("FLARE", "GSA_chip", "Brazilian-like", "accuracy_pilot_flare_chip_gsa"),
    ("RFMix", "WGS",      "Mexican-like",   "accuracy_pilot_MexLike"),
    ("RFMix", "GSA_chip", "Mexican-like",   "accuracy_pilot_chip_gsa_MexLike"),
    ("FLARE", "WGS",      "Mexican-like",   "accuracy_pilot_flare_MexLike"),
    ("FLARE", "GSA_chip", "Mexican-like",   "accuracy_pilot_flare_chip_gsa_MexLike"),
]

PANEL_ORDER = ["NAT_HGDP", "NAT_HGDPMXB", "NAT_HGDPMXB_FULL", "NAT_HOMOG",
               "NAT_PEL", "NAT_PEL_EAS"]
ANCS = ["AMR", "EUR", "AFR"]
# accuracy_v2.R labels the Indigenous American class NAT in the long table.
ANC_FROM_LONG = {"NAT": "AMR", "AMR": "AMR", "EUR": "EUR", "AFR": "AFR"}

# Honorato-Mauer et al. 2025, Am J Hum Genet 112(2):224-234, PMID 39753130,
# doi:10.1016/j.ajhg.2024.12.005, Table 1. Only the rows whose model matches
# ours are listed: the average 3-way cohort, 15/60/25, 12 generations, all
# autosomes. Her reference-panel rows are chr1 at 9 generations and so are NOT
# directly comparable to our all-autosome, 12-generation panel comparison.
HM_TABLE1 = {
    ("WGS",      "AMR"): (0.935, 0.025), ("WGS",      "EUR"): (0.983, 0.005),
    ("WGS",      "AFR"): (0.989, 0.004),
    ("GSA_chip", "AMR"): (0.938, 0.029), ("GSA_chip", "EUR"): (0.977, 0.008),
    ("GSA_chip", "AFR"): (0.982, 0.004),
}
HM_NOTE = ("Honorato-Mauer et al. 2025 Table 1, average 3-way model "
           "(15/60/25, 12 generations, all autosomes). Comparable to the "
           "Brazilian-like cohort only.")


def read_long(path):
    """per-haplotype pooled TPR: {(panel, ancestry): {hap: tpr}}."""
    acc = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            anc = ANC_FROM_LONG.get(r["ancestry"])
            if anc is None:
                continue
            key = (r["panel"], anc)
            hap = int(r["hap"])
            tp, fn = int(r["n_correct"]), int(r["n_fn"])
            d = acc.setdefault(key, {})
            prev = d.get(hap, (0, 0))
            d[hap] = (prev[0] + tp, prev[1] + fn)
    out = {}
    for key, haps in acc.items():
        out[key] = {h: (tp / (tp + fn)) for h, (tp, fn) in haps.items()
                    if tp + fn > 0}
    return out


def bh(pvals):
    """Benjamini-Hochberg, matching rstatix's default p.adj in her Table S2."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(n)
    adj[order] = np.clip(ranked, 0, 1)
    return adj


def diff_ci(xa, xb, n_boot=10000, seed=20261204):
    """95% percentile bootstrap CI on the paired mean difference xb - xa.

    The test is a paired Wilcoxon, so the interval is resampled rather than
    assumed normal. Haplotypes are resampled as pairs, which is the unit the
    test treats as exchangeable. Returned on the same scale as
    mean_difference, so a figure can draw one against the other.
    """
    d = np.asarray(xb) - np.asarray(xa)
    if d.size == 0 or np.allclose(d, d[0]):
        return float(d.mean()), float(d.mean())
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, d.size, size=(n_boot, d.size))
    means = d[idx].mean(axis=1)
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def stars(p):
    return ("****" if p <= 1e-4 else "***" if p <= 1e-3
            else "**" if p <= 1e-2 else "*" if p <= 5e-2 else "ns")


def main():
    if not LONG.is_dir():
        sys.exit(f"no {LONG} -- stage the cluster's accuracy_long.tsv files there first")

    data = {}
    for method, density, cohort, name in SETS:
        p = LONG / f"{name}.tsv"
        if not p.exists():
            print(f"note: {p.name} not staged -- skipped")
            continue
        data[(method, density, cohort)] = read_long(p)
    if not data:
        sys.exit(f"no accuracy_long files found in {LONG}")

    # ---------------------------------------------------------- Table 1 form
    rows = []
    for (method, density, cohort), d in data.items():
        for panel in PANEL_ORDER:
            for anc in ANCS:
                v = d.get((panel, anc))
                if not v:
                    continue
                x = np.array(list(v.values()), dtype=float)
                hm = HM_TABLE1.get((density, anc)) if cohort == "Brazilian-like" else None
                rows.append(dict(
                    method=method, density=density, cohort=cohort, panel=panel,
                    ancestry=anc, n_haplotypes=len(x),
                    tpr_mean=f"{x.mean():.4f}", tpr_sd=f"{x.std(ddof=1):.4f}",
                    tpr_min=f"{x.min():.4f}", tpr_max=f"{x.max():.4f}",
                    honorato_mauer_mean=("" if hm is None else f"{hm[0]:.3f}"),
                    honorato_mauer_sd=("" if hm is None else f"{hm[1]:.3f}"),
                ))
    with open(OUT / "honorato_mauer_tpr.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"wrote {OUT / 'honorato_mauer_tpr.tsv'} ({len(rows)} rows)")

    # ------------------------------------------- Table S2 form: panel tests
    # Her Table S2 tests panels against each other within an ancestry. We run
    # the same test on the same unit, so the only difference left is coverage:
    # her reference-panel rows are chromosome 1 at 9 generations, ours are all
    # 22 autosomes at 12 or 16.
    test_rows = []
    for (method, density, cohort), d in data.items():
        for anc in ANCS:
            present = [p for p in PANEL_ORDER if d.get((p, anc))]
            pairs, raw = [], []
            for a, b in itertools.combinations(present, 2):
                va, vb = d[(a, anc)], d[(b, anc)]
                haps = sorted(set(va) & set(vb))
                if len(haps) < 10:
                    continue
                xa = np.array([va[h] for h in haps])
                xb = np.array([vb[h] for h in haps])
                if np.allclose(xa, xb):
                    pairs.append((a, b, len(haps), np.nan, 1.0, xa, xb))
                    raw.append(1.0)
                    continue
                res = stats.wilcoxon(xa, xb)
                pairs.append((a, b, len(haps), res.statistic, res.pvalue, xa, xb))
                raw.append(res.pvalue)
            if not pairs:
                continue
            adj = bh(raw)
            for (a, b, n, stat, p, xa, xb), pa in zip(pairs, adj):
                lo, hi = diff_ci(xa, xb)
                test_rows.append(dict(
                    method=method, density=density, cohort=cohort,
                    ancestry=anc, group1=a, group2=b, n1=n, n2=n,
                    mean1=f"{xa.mean():.4f}", mean2=f"{xb.mean():.4f}",
                    mean_difference=f"{xb.mean() - xa.mean():+.4f}",
                    diff_lo=f"{lo:+.4f}", diff_hi=f"{hi:+.4f}",
                    statistic=("" if np.isnan(stat) else f"{stat:g}"),
                    p=f"{p:.3g}", p_adj=f"{pa:.3g}", p_adj_signif=stars(pa)))
    with open(OUT / "honorato_mauer_panel_tests.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(test_rows[0]), delimiter="\t")
        w.writeheader()
        for r in test_rows:
            w.writerow(r)
    print(f"wrote {OUT / 'honorato_mauer_panel_tests.tsv'} ({len(test_rows)} rows)")

    # ------------------------------------------------------------- read-out
    print(f"\n{HM_NOTE}\n")
    print(f"{'cohort':15}{'arm':15}{'panel':18}{'anc':5}"
          f"{'TPR mean (SD), n=60':>24}{'  Honorato-Mauer':>18}")
    for r in rows:
        if r["panel"] != "NAT_HGDP":
            continue
        hm = (f"  {r['honorato_mauer_mean']} ({r['honorato_mauer_sd']})"
              if r["honorato_mauer_mean"] else "  —")
        print(f"{r['cohort']:15}{r['method'] + ' ' + r['density']:15}"
              f"{r['panel']:18}{r['ancestry']:5}"
              f"{r['tpr_mean'] + ' (' + r['tpr_sd'] + ')':>24}{hm:>18}")

    # The comparison Christina's Mexican Biobank claim rests on, isolated:
    # does a panel that ADDS to the HGDP baseline beat it, on the published
    # unit and test? Written out on its own so it can be cited directly.
    IMPROVE = [("NAT_HGDP", "NAT_HGDPMXB"), ("NAT_HGDP", "NAT_HGDPMXB_FULL"),
               ("NAT_HGDP", "NAT_HOMOG")]
    imp = [r for r in test_rows if r["ancestry"] == "AMR"
           and (r["group1"], r["group2"]) in IMPROVE]
    if imp:
        with open(OUT / "honorato_mauer_improvement.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(imp[0]), delimiter="\t")
            w.writeheader()
            for r in imp:
                w.writerow(r)
        gain = sum(1 for r in imp
                   if r["p_adj_signif"] != "ns" and float(r["mean_difference"]) > 0)
        rf = [r for r in imp if r["method"] == "RFMix"]
        rf_gain = sum(1 for r in rf
                      if r["p_adj_signif"] != "ns" and float(r["mean_difference"]) > 0)
        print(f"\nwrote {OUT / 'honorato_mauer_improvement.tsv'} ({len(imp)} rows)")
        print(f"  significant improvements over HGDP: {gain} of {len(imp)} overall, "
              f"{rf_gain} of {len(rf)} for RFMix")

    print("\nPanel comparisons that survive her test on her unit "
          "(AMR, RFMix, BH-adjusted):")
    any_sig = False
    for r in test_rows:
        if (r["ancestry"] == "AMR" and r["method"] == "RFMix"
                and r["p_adj_signif"] != "ns"):
            any_sig = True
            print(f"  {r['cohort']:15}{r['density']:10}"
                  f"{r['group1']:18}vs {r['group2']:18}"
                  f"{r['mean_difference']:>9}  p.adj {r['p_adj']:>9} "
                  f"{r['p_adj_signif']}")
    if not any_sig:
        print("  none -- which would reproduce her null result on the reference panel")


if __name__ == "__main__":
    main()
