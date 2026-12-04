#!/usr/bin/env python3
"""
rfmix-quick-check.py -- is RFMix producing sensible calls, before finalize runs?

For every (cohort, density, panel) of the 3-way rerun this scores ONE finished
chromosome against the simulation's truth, the same way accuracy_v2.R does
(the .classes 0 columns of the .Lat3, in order, against the .hanc haplotypes,
joined on physical position), and checks the files it reads:

  - the .Lat3 is newer than the truth (.hanc) of its chromosome. The RFMix
    arms reuse any .done/.Lat3 they find whatever its age, so an older one is
    a leftover from an earlier run, not a result of this one;
  - .classes: as many admixed (0) haplotypes as truth haplotypes, and the
    three reference classes 1 2 3 (finalize refuses a 2-class .classes);
  - every .Lat3 row has 2 + one column per .classes entry, codes 0/1/2, and
    its positions are truth positions.

Per combo it prints the confusion matrix (rows = truth, columns = call) and
per-ancestry truth share, called share, recall and precision. One chromosome
is noisy -- it is a sanity check, not the result. The August pilot, pooled
over 22 chromosomes, had recall about 0.98 for EUR and AFR and 0.92-0.95 for
NAT at WGS density, and every per-chromosome recall was >= 0.86 except where
a whole ancestry was never called (recall 0: a 2-class .classes). A recall
below 0.70 for an ancestry holding >= 1% of the truth is reported as a
problem; near-random calls (the genetic-map bug fixed in 5305ecf) give about
0.33 for every ancestry.

Paths are 3b's and finalize's: truth in 02_simulations/<cohort>/gen<G>/
(<track>.<cohort><chr>.hanc, 1kg_hgdp.chr<chr>.snp column 4 = position),
calls in 03_rfmix/<cohort>/gen<G>/ (WGS, main and HOMOG arms) and
03_rfmix/chip_<chip>/<cohort>/gen<G>/ (GSA chip).

  python3 -I scripts/rfmix-quick-check.py                 # highest-numbered finished chr per combo
  python3 -I scripts/rfmix-quick-check.py --chr 21        # that chromosome where it is finished
  python3 -I scripts/rfmix-quick-check.py --cohorts Brasa:12:NAT --densities wgs
"""
import argparse
import collections
import os
import sys
import time

PANELS = ["NAT_HGDP", "NAT_PEL", "NAT_PEL_EAS", "NAT_HGDPMXB", "NAT_HGDPMXB_FULL", "NAT_HOMOG"]
NAMES = {"0": "NAT", "1": "EUR", "2": "AFR"}


def score(sim, wd, track, pop, panel, gen, chrom):
    prefix = os.path.join(wd, f"{track}.{panel}.gen{gen}_chr{chrom}")
    hanc_f = os.path.join(sim, f"{track}.{pop}{chrom}.hanc")
    snp_f = os.path.join(sim, f"1kg_hgdp.chr{chrom}.snp")
    t0 = time.time()
    problems = []
    if os.path.getmtime(prefix + ".Lat3") < os.path.getmtime(hanc_f):
        problems.append(f"STALE: {os.path.basename(prefix)}.Lat3 is older than {os.path.basename(hanc_f)} "
                        "-- a leftover from an earlier run, not this one")

    with open(snp_f) as fh:
        pos = [int(l.split()[3]) for l in fh if l.strip()]
    with open(hanc_f) as fh:
        hanc = [l.rstrip("\n") for l in fh if l.strip()]
    wrong_len = sum(1 for s in hanc if len(s) != len(pos))
    idx = {p: i for i, p in enumerate(pos) if p > 0}
    with open(prefix + ".classes") as fh:
        cls = fh.read().split()
    adm = [2 + i for i, c in enumerate(cls) if c == "0"]
    ref_classes = sorted(set(cls) - {"0"})
    print(f"  truth: {len(hanc)} haplotypes x {len(pos)} sites ({len(pos) - len(idx)} at position 0, never scored); "
          f".classes: {len(cls)} haplotypes, {len(adm)} admixed, reference classes {' '.join(ref_classes) or 'none'}")
    if wrong_len:
        problems.append(f"{wrong_len} truth haplotypes are not {len(pos)} sites long")
    if len(adm) != len(hanc):
        problems.append(f".classes has {len(adm)} admixed haplotypes, truth has {len(hanc)}")
    if ref_classes != ["1", "2", "3"]:
        problems.append(f"reference classes are {ref_classes}, not 1 2 3")
    if wrong_len or len(adm) != len(hanc):
        return problems

    conf = collections.Counter()
    n = notruth = width = 0
    with open(prefix + ".Lat3") as fh:
        for line in fh:
            f = line.split()
            if len(f) != 2 + len(cls):
                width += 1
                continue
            i = idx.get(int(f[0]))
            if i is None:
                notruth += 1
                continue
            n += 1
            conf.update(zip((s[i] for s in hanc), (f[j] for j in adm)))
    other = sum(v for (a, b), v in conf.items() if a not in NAMES or b not in NAMES)
    print(f"  .Lat3: {n} sites scored, {notruth} not at a truth position, {width} of the wrong width; "
          f"{other} haplotype-sites with a code outside 0/1/2; {time.time() - t0:.0f} s")
    if width:
        problems.append(f"{width} .Lat3 rows do not have {2 + len(cls)} columns")
    if other:
        problems.append(f"{other} haplotype-sites with a code outside 0/1/2")
    if n == 0:
        problems.append("no .Lat3 position matched a truth position")
        return problems

    tot = sum(v for (a, b), v in conf.items() if a in NAMES and b in NAMES)
    print("    confusion, rows truth / columns call:        NAT          EUR          AFR")
    for a in "012":
        print(f"      {NAMES[a]} " + " ".join(f"{conf[(a, b)]:12d}" for b in "012"))
    for a in "012":
        tp = conf[(a, a)]
        t_n = sum(conf[(a, b)] for b in "012")
        c_n = sum(conf[(b, a)] for b in "012")
        rec = f"{tp / t_n:.3f}" if t_n else "  -  "
        pre = f"{tp / c_n:.3f}" if c_n else "  -  "
        print(f"      {NAMES[a]}: truth share {t_n / tot:.3f}  called share {c_n / tot:.3f}  "
              f"recall {rec}  precision {pre}")
        # August, per chromosome: every recall >= 0.86, except chromosomes
        # where a whole ancestry was never called (recall 0) -- the 2-class
        # .classes failure. Below 0.70 is broken, not noisy.
        if t_n >= 0.01 * tot and tp / t_n < 0.70:
            problems.append(f"{NAMES[a]} recall {tp / t_n:.3f} on chr{chrom} "
                            f"(called share {c_n / tot:.3f}; August's per-chromosome recalls were >= 0.86 when not broken)")
    return problems


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--project-root", default="/storage/atkinson/home/magyar/Projects/01_REDIAL_Projects/01_LAI_Accuracy_MXBiobank")
    ap.add_argument("--cohorts", default="Brasa:12:NAT MexLike:16:NATMXB")
    ap.add_argument("--densities", default="wgs chip")
    ap.add_argument("--chip-name", default="gsa_jessica")
    ap.add_argument("--chr", type=int, default=0, help="score this chromosome (default: the highest-numbered finished one)")
    a = ap.parse_args()

    flagged = []
    for c in a.cohorts.split():
        pop, gen, track = c.split(":")
        sim = os.path.join(a.project_root, "02_simulations", pop, f"gen{gen}")
        for dens in a.densities.split():
            wd = os.path.join(a.project_root, "03_rfmix", pop, f"gen{gen}") if dens == "wgs" else \
                os.path.join(a.project_root, "03_rfmix", f"chip_{a.chip_name}", pop, f"gen{gen}")
            for panel in PANELS:
                if track == "NATMXB" and panel == "NAT_HGDPMXB_FULL":
                    continue        # its MXB donors would be in the reference; never run
                label = f"{pop} {dens} {panel}"
                done = [k for k in range(1, 23)
                        if os.path.exists(os.path.join(wd, f"{track}.{panel}.gen{gen}_chr{k}.done"))]
                stale = [k for k in done
                         if os.path.exists(os.path.join(sim, f"{track}.{pop}{k}.hanc"))
                         and os.path.exists(os.path.join(wd, f"{track}.{panel}.gen{gen}_chr{k}.Lat3"))
                         and os.path.getmtime(os.path.join(wd, f"{track}.{panel}.gen{gen}_chr{k}.Lat3"))
                         < os.path.getmtime(os.path.join(sim, f"{track}.{pop}{k}.hanc"))]
                pick = (a.chr if a.chr in done else 0) if a.chr else (max(done) if done else 0)
                print(f"== {label}: {len(done)}/22 finished"
                      + (f" ({len(stale)} OLDER THAN THE TRUTH: chr {' '.join(map(str, stale))})" if stale else "")
                      + (f"; scoring chr{pick}" if pick else "; nothing to score yet"))
                if stale:
                    flagged.append(f"{label}: {len(stale)} finished chromosome(s) older than the truth")
                if not pick:
                    continue
                try:
                    probs = score(sim, wd, track, pop, panel, gen, pick)
                except (OSError, ValueError, IndexError) as e:
                    probs = [f"could not score chr{pick}: {e}"]
                for p in probs:
                    print(f"  PROBLEM: {p}")
                    flagged.append(f"{label} chr{pick}: {p}")
    print()
    if flagged:
        print(f"{len(flagged)} problem(s):")
        for f in flagged:
            print(f"  {f}")
        sys.exit(1)
    print("no problems in the files checked")


if __name__ == "__main__":
    main()
