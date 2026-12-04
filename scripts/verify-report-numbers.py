#!/usr/bin/env python3
"""
Recompute every headline number in the report from the raw tables and check
it against what the report claims.

The point is to make the write-up auditable without taking anyone's word for
it, including mine. Each check recomputes its number from the RAWEST source
in the repository -- usually results/accuracy_long/*.tsv, which is one row per
(track, panel, chromosome, haplotype, ancestry) with raw counts -- rather than
re-reading the derived tables that produced the claim. So this is an
independent path to the same answer, not a restatement of it, and it also
cross-checks accuracy_v2.R's own aggregation.

Every check prints: the claim, the file it was recomputed from, the value, and
PASS or FAIL. Exit status is the number of failures.

    python3 scripts/verify-report-numbers.py

Needs nothing but the standard library and the repository.
"""
from pathlib import Path
import csv
import sys

REPO = Path(__file__).resolve().parent.parent
LONG = REPO / "results" / "accuracy_long"
PILOT = REPO / "results"
AUG = REPO / "results" / "archive_aug2026"

ARMS = {  # (method, density, model) -> staged long-table name
    ("RFMix", "WGS", "Brasa"): "accuracy_pilot",
    ("RFMix", "chip", "Brasa"): "accuracy_pilot_chip_gsa",
    ("FLARE", "WGS", "Brasa"): "accuracy_pilot_flare",
    ("FLARE", "chip", "Brasa"): "accuracy_pilot_flare_chip_gsa",
    ("RFMix", "WGS", "MexLike"): "accuracy_pilot_MexLike",
    ("RFMix", "chip", "MexLike"): "accuracy_pilot_chip_gsa_MexLike",
    ("FLARE", "WGS", "MexLike"): "accuracy_pilot_flare_MexLike",
    ("FLARE", "chip", "MexLike"): "accuracy_pilot_flare_chip_gsa_MexLike",
}

results = []


def check(claim, source, got, want, tol=5e-4, fmt="{:.4f}"):
    ok = (got is not None and abs(got - want) <= tol)
    results.append(ok)
    shown = "none" if got is None else fmt.format(got)
    print(f"  [{'PASS' if ok else 'FAIL'}] {claim}")
    print(f"         recomputed {shown}, report says {fmt.format(want)}   <- {source}")


def check_int(claim, source, got, want):
    ok = (got == want)
    results.append(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {claim}")
    print(f"         recomputed {got}, report says {want}   <- {source}")


def load_long(name):
    p = LONG / f"{name}.tsv"
    if not p.exists():
        return None
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def pooled(rows, panel, anc):
    """TP, FP, FN summed over every chromosome and haplotype."""
    tp = fp = fn = 0
    for r in rows:
        if r["panel"] == panel and r["ancestry"] == anc:
            tp += int(r["n_correct"]); fp += int(r["n_fp"]); fn += int(r["n_fn"])
    return tp, fp, fn


def arm_total(rows, panel):
    """Scored calls in the arm = the three ancestries' truth counts summed."""
    return sum(int(r["n_correct"]) + int(r["n_fn"])
               for r in rows if r["panel"] == panel)


def metrics(rows, panel, anc):
    tp, fp, fn = pooled(rows, panel, anc)
    n = arm_total(rows, panel)
    if not n or not (tp + fn) or not (tp + fp):
        return None
    tn = n - tp - fp - fn
    recall = tp / (tp + fn)
    prec = tp / (tp + fp)
    spec = tn / (tn + fp)
    return {"recall": recall, "precision": prec,
            "f1": 2 * recall * prec / (recall + prec),
            "bal_acc": (recall + spec) / 2,
            "fpr": fp / (tn + fp),
            "share": (tp + fn) / n, "n": n}


def per_hap_tpr(rows, panel, anc):
    """One TPR per haplotype pooled across chromosomes -- the published unit."""
    acc = {}
    for r in rows:
        if r["panel"] == panel and r["ancestry"] == anc:
            h = int(r["hap"])
            tp, fn = acc.get(h, (0, 0))
            acc[h] = (tp + int(r["n_correct"]), fn + int(r["n_fn"]))
    vals = [tp / (tp + fn) for tp, fn in acc.values() if tp + fn]
    if not vals:
        return None, 0
    m = sum(vals) / len(vals)
    sd = (sum((v - m) ** 2 for v in vals) / (len(vals) - 1)) ** 0.5
    return (m, sd), len(vals)


print(__doc__.strip().split("\n\n")[0])
print(f"\nrepository: {REPO}")
print(f"raw source: {LONG}/*.tsv  (one row per track, panel, chr, hap, ancestry)\n")

brasa = load_long("accuracy_pilot")
mex = load_long("accuracy_pilot_MexLike")
if brasa is None or mex is None:
    sys.exit("staged long tables missing -- see results/accuracy_long/README.md")

# ---------------------------------------------- 3.1 and 3.6 headline values
print("REPORT 3.6 / Table S2 -- RFMix, whole genome, homogeneous panel")
for rows, model, want in ((brasa, "Brazilian-like",
                           {"recall": 0.9440, "precision": 0.9813,
                            "f1": 0.9623, "bal_acc": 0.9704}),
                          (mex, "Mexican-like",
                           {"recall": 0.9551, "precision": 0.9867,
                            "f1": 0.9706, "bal_acc": 0.9710})):
    m = metrics(rows, "NAT_HOMOG", "NAT")
    src = f"accuracy_long/{'accuracy_pilot' if model.startswith('Braz') else 'accuracy_pilot_MexLike'}.tsv"
    for k, v in want.items():
        check(f"{model}, Indigenous American {k}", src, m[k], v)

print("\nREPORT 3.6 -- African precision is a base-rate effect, not a worse caller")
# The HOMOGENEOUS panel, matching Figure 2's caption. Getting this wrong is
# easy and was caught here: on NAT_HGDP the same four numbers are 0.9706,
# 0.8769, 0.99% and 0.76%, close enough that a loose tolerance accepts the
# wrong panel for one of them. Tolerances below are tight for that reason.
mb = metrics(brasa, "NAT_HOMOG", "AFR")
mm = metrics(mex, "NAT_HOMOG", "AFR")
check("Brazilian-like AFR precision", "accuracy_long/accuracy_pilot.tsv", mb["precision"], 0.9699)
check("Mexican-like AFR precision", "accuracy_long/accuracy_pilot_MexLike.tsv", mm["precision"], 0.8738)
check("Brazilian-like AFR false-positive rate", "same", mb["fpr"] * 100, 1.02, tol=0.005, fmt="{:.2f}%")
check("Mexican-like AFR false-positive rate", "same", mm["fpr"] * 100, 0.78, tol=0.005, fmt="{:.2f}%")
check("Brazilian-like AFR balanced accuracy", "same", mb["bal_acc"], 0.9896)
check("Mexican-like AFR balanced accuracy", "same", mm["bal_acc"], 0.9874)

print("\nREPORT 2 -- measured genome shares")
for rows, model, want in ((brasa, "Brazilian-like", (0.149, 0.603, 0.248)),
                          (mex, "Mexican-like", (0.505, 0.443, 0.052))):
    src = "accuracy_long/" + ("accuracy_pilot" if model.startswith("Braz") else "accuracy_pilot_MexLike") + ".tsv"
    for anc, w in zip(("NAT", "EUR", "AFR"), want):
        check(f"{model} {anc} share of scored calls", src,
              metrics(rows, "NAT_HOMOG", anc)["share"], w, tol=1e-3, fmt="{:.3f}")

print("\nREPORT 3.5 -- RFMix is scored on 1,402,127,100 calls per WGS arm")
check_int("Brazilian-like RFMix WGS scored calls", "accuracy_long/accuracy_pilot.tsv",
          arm_total(brasa, "NAT_HOMOG"), 1402127100)
check_int("Mexican-like RFMix WGS scored calls", "accuracy_long/accuracy_pilot_MexLike.tsv",
          arm_total(mex, "NAT_HOMOG"), 1402127100)

# ------------------------------------------------------- 3.2 panel ranking
print("\nREPORT 3.2 -- panel ranking across all 8 arms")
homog_beats_pel = pel_eas_last = adds_best = 0
n_arms = 0
for (meth, dens, model), name in ARMS.items():
    rows = load_long(name)
    if rows is None:
        continue
    n_arms += 1
    present = [p for p in ("NAT_HGDP", "NAT_HGDPMXB", "NAT_HGDPMXB_FULL",
                           "NAT_HOMOG", "NAT_PEL", "NAT_PEL_EAS")
               if metrics(rows, p, "NAT")]
    ba = {p: metrics(rows, p, "NAT")["bal_acc"] for p in present}
    order = sorted(ba, key=lambda p: -ba[p])
    if ba.get("NAT_HOMOG", 0) > ba.get("NAT_PEL", 1):
        homog_beats_pel += 1
    if order[-1] == "NAT_PEL_EAS":
        pel_eas_last += 1
    if order[0] in ("NAT_HOMOG", "NAT_HGDPMXB", "NAT_HGDPMXB_FULL"):
        adds_best += 1
check_int(f"homogeneous beats PEL-only (of {n_arms} arms)",
          "all eight accuracy_long tables", homog_beats_pel, 8)
check_int(f"PEL + EAS is last (of {n_arms} arms)", "same", pel_eas_last, 7)
check_int(f"an adds-to-HGDP panel is best (of {n_arms} arms)", "same", adds_best, 7)

# ----------------------------------------------------------- 3.5 RFMix > FLARE
print("\nREPORT 3.5 -- RFMix beats FLARE in all 22 comparisons")
wins_f1 = wins_ba = total = 0
for dens in ("WGS", "chip"):
    for model in ("Brasa", "MexLike"):
        r = load_long(ARMS[("RFMix", dens, model)])
        f = load_long(ARMS[("FLARE", dens, model)])
        if r is None or f is None:
            continue
        for panel in ("NAT_HGDP", "NAT_HGDPMXB", "NAT_HGDPMXB_FULL",
                      "NAT_HOMOG", "NAT_PEL", "NAT_PEL_EAS"):
            mr, mf = metrics(r, panel, "NAT"), metrics(f, panel, "NAT")
            if not mr or not mf:
                continue
            total += 1
            wins_f1 += mr["f1"] > mf["f1"]
            wins_ba += mr["bal_acc"] > mf["bal_acc"]
check_int(f"RFMix higher F1 (of {total})", "all eight accuracy_long tables", wins_f1, 22)
check_int(f"RFMix higher balanced accuracy (of {total})", "same", wins_ba, 22)

# ------------------------------------------- 3.1 published-convention TPR
print("\nREPORT 3.1 -- TPR on the published unit (one per haplotype, n = 60)")
for dens, want in (("WGS", {"NAT": 0.9415, "EUR": 0.9854, "AFR": 0.9876}),
                   ("chip", {"NAT": 0.9323, "EUR": 0.9755, "AFR": 0.9793})):
    rows = load_long(ARMS[("RFMix", dens, "Brasa")])
    for anc, w in want.items():
        (m, _sd), n = per_hap_tpr(rows, "NAT_HGDP", anc)
        check(f"Brazilian-like {dens} {anc} TPR mean (n={n})",
              f"accuracy_long/{ARMS[('RFMix', dens, 'Brasa')]}.tsv", m, w)

# --------------------------------------------------- 3.3 improvement signs
print("\nREPORT 3.3 -- MXB and homogeneous gains over HGDP, RFMix (signs and sizes)")
for dens, model, panel, want in (
        ("WGS", "Brasa", "NAT_HGDPMXB", 0.0017), ("WGS", "Brasa", "NAT_HGDPMXB_FULL", 0.0021),
        ("WGS", "Brasa", "NAT_HOMOG", 0.0023), ("chip", "Brasa", "NAT_HGDPMXB", 0.0032),
        ("chip", "Brasa", "NAT_HGDPMXB_FULL", 0.0044), ("chip", "Brasa", "NAT_HOMOG", 0.0034),
        ("WGS", "MexLike", "NAT_HGDPMXB", 0.0018), ("WGS", "MexLike", "NAT_HOMOG", 0.0019),
        ("chip", "MexLike", "NAT_HGDPMXB", 0.0029), ("chip", "MexLike", "NAT_HOMOG", 0.0039)):
    rows = load_long(ARMS[("RFMix", dens, model)])
    (base, _), _ = per_hap_tpr(rows, "NAT_HGDP", "NAT")
    (alt, _), _ = per_hap_tpr(rows, panel, "NAT")
    check(f"{model} {dens} {panel} minus HGDP",
          f"accuracy_long/{ARMS[('RFMix', dens, model)]}.tsv", alt - base, want, tol=1e-4)

# ------------------------------------------------------------- summary
n_fail = results.count(False)
print(f"\n{'=' * 68}")
print(f"{len(results) - n_fail} of {len(results)} checks pass"
      + ("" if not n_fail else f"  --  {n_fail} FAILED"))
print("=" * 68)
sys.exit(min(n_fail, 125))
