#!/usr/bin/env python3
"""
Panel improvement in BALANCED ACCURACY, tested on the published unit.

The companion to honorato_mauer_convention.py. That script reproduces her
measurement exactly -- a true-positive rate per haplotype -- so our numbers
can be set beside her Table 1. This one keeps her *unit and test* but swaps
the *metric* for balanced accuracy, which is what we would report if we were
not matching a published convention.

Why balanced accuracy as well as TPR. A true-positive rate says how much of
an ancestry you recovered; it says nothing about how much of everything else
you wrongly called that ancestry. For Indigenous American tracts, which are a
seventh of the Brazilian-like genome and about half the Mexican-like one,
false positives are the error that matters and TPR cannot see them. Balanced
accuracy, (recall + specificity) / 2, is the cheapest summary that does, and
it is prevalence-free, so the two cohorts are comparable despite carrying
very different amounts of the ancestry.

How it is computed. For each haplotype, counts are pooled across the 22
autosomes, then for the ancestry in question

    TP = n_correct     FP = n_fp     FN = n_fn
    N  = all sites on that haplotype, summed over all three ancestries
    TN = N - TP - FP - FN

    recall = TP / (TP + FN)      specificity = TN / (TN + FP)
    balanced accuracy = (recall + specificity) / 2

The three classes partition every site, so sum(FP) == sum(FN) across
ancestries and TN follows without further assumption.

The test is hers: one value per haplotype, n = 60 per arm, paired Wilcoxon
across panels, Benjamini-Hochberg across the comparisons within an arm and
ancestry, plus a 95% percentile bootstrap interval on the paired difference.

Writes results/tables/balanced_accuracy.tsv (per panel, like her Table 1 form)
and results/tables/balanced_accuracy_panel_tests.tsv (per pair, like her Table
S2 form). Run off the cluster.
"""
from pathlib import Path
import csv
import itertools
import sys

import numpy as np
from scipy import stats

from honorato_mauer_convention import (
    LONG, OUT, SETS, PANEL_ORDER, ANCS, ANC_FROM_LONG, bh, diff_ci, stars)

BASELINE = "NAT_HGDP"


def read_long_balacc(path):
    """{(panel, ancestry): {hap: balanced_accuracy}}, pooled over chromosomes.

    Two passes over the rows: the first totals every site on each
    (panel, haplotype) across all ancestries, which is the N that the second
    needs to turn TP/FP/FN into TN.
    """
    per_anc, totals = {}, {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            anc = ANC_FROM_LONG.get(r["ancestry"])
            if anc is None:
                continue
            panel, hap = r["panel"], int(r["hap"])
            totals[(panel, hap)] = totals.get((panel, hap), 0) + int(r["n_sites"])
            k = (panel, anc, hap)
            tp, fp, fn = int(r["n_correct"]), int(r["n_fp"]), int(r["n_fn"])
            prev = per_anc.get(k, (0, 0, 0))
            per_anc[k] = (prev[0] + tp, prev[1] + fp, prev[2] + fn)

    out = {}
    for (panel, anc, hap), (tp, fp, fn) in per_anc.items():
        n = totals[(panel, hap)]
        tn = n - tp - fp - fn
        if tp + fn <= 0 or tn + fp <= 0 or tn < 0:
            continue
        bal = 0.5 * (tp / (tp + fn) + tn / (tn + fp))
        out.setdefault((panel, anc), {})[hap] = bal
    return out


def main():
    if not LONG.is_dir():
        sys.exit(f"no {LONG} -- stage the cluster's accuracy_long.tsv files first")

    data = {}
    for method, density, cohort, name in SETS:
        p = LONG / f"{name}.tsv"
        if not p.exists():
            print(f"note: {p.name} not staged -- skipped")
            continue
        data[(method, density, cohort)] = read_long_balacc(p)
    if not data:
        sys.exit(f"no accuracy_long files found in {LONG}")

    # ------------------------------------------------- per-panel summary
    rows = []
    for (method, density, cohort), d in data.items():
        for panel in PANEL_ORDER:
            for anc in ANCS:
                v = d.get((panel, anc))
                if not v:
                    continue
                x = np.array(list(v.values()), dtype=float)
                rows.append(dict(
                    method=method, density=density, cohort=cohort,
                    panel=panel, ancestry=anc, n_haplotypes=len(x),
                    bal_acc_mean=f"{x.mean():.4f}",
                    bal_acc_sd=f"{x.std(ddof=1):.4f}",
                    bal_acc_min=f"{x.min():.4f}", bal_acc_max=f"{x.max():.4f}"))
    with open(OUT / "balanced_accuracy.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"wrote {OUT / 'balanced_accuracy.tsv'} ({len(rows)} rows)")

    # --------------------------------------------- paired panel comparisons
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
            for (a, b, n, stat, p, xa, xb), pa in zip(pairs, bh(raw)):
                lo, hi = diff_ci(xa, xb)
                test_rows.append(dict(
                    method=method, density=density, cohort=cohort,
                    ancestry=anc, group1=a, group2=b, n1=n, n2=n,
                    mean1=f"{xa.mean():.4f}", mean2=f"{xb.mean():.4f}",
                    mean_difference=f"{xb.mean() - xa.mean():+.4f}",
                    diff_lo=f"{lo:+.4f}", diff_hi=f"{hi:+.4f}",
                    statistic=("" if np.isnan(stat) else f"{stat:g}"),
                    p=f"{p:.3g}", p_adj=f"{pa:.3g}", p_adj_signif=stars(pa)))
    with open(OUT / "balanced_accuracy_panel_tests.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(test_rows[0]), delimiter="\t")
        w.writeheader()
        for r in test_rows:
            w.writerow(r)
    print(f"wrote {OUT / 'balanced_accuracy_panel_tests.tsv'} "
          f"({len(test_rows)} rows)")

    # ----------------------------------------------------------- read-out
    print("\nIndigenous American balanced accuracy, change against the HGDP "
          "panel (percentage points, 95% bootstrap interval):\n")
    print(f"{'method':7}{'density':10}{'cohort':16}{'panel':20}"
          f"{'delta':>8}{'95% interval':>20}{'p.adj':>11}  ")
    for r in test_rows:
        if (r["ancestry"] != "AMR" or r["group1"] != BASELINE):
            continue
        d, lo, hi = (100 * float(r[k])
                     for k in ("mean_difference", "diff_lo", "diff_hi"))
        print(f"{r['method']:7}{r['density']:10}{r['cohort']:16}"
              f"{r['group2']:20}{d:+8.2f}{f'[{lo:+.2f}, {hi:+.2f}]':>20}"
              f"{float(r['p_adj']):11.2e}  {r['p_adj_signif']}")


if __name__ == "__main__":
    main()
