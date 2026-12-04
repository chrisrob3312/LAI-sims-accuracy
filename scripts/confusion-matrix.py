#!/usr/bin/env python3
"""
Per-ancestry confusion matrices for the finished LAI grid.

Why. The pooled summary carries TP, FP and FN per ancestry but not which true
class a false positive came from, so "where do the lost Indigenous American
calls go" can only be inferred from it. Decomposing the pooled counts under
PEL + EAS gives different answers in the two cohorts -- Brazilian-like sends
them to African, Mexican-like splits with the larger share to European -- and
Honorato-Mauer et al. 2025 (PMID 39753130), measuring it directly, report that
miscalls most often call European at true Indigenous American sites. This
settles it by counting truth-by-call pairs.

Reads the same files accuracy_v2.R does, so it needs no rerun of the callers:
  truth      ${SIM_DIR}/${track}.${ADMIX_POP}${chr}.hanc   (sites x haplotypes)
  positions  ${SIM_DIR}/1kg_hgdp.chr${chr}.snp             (truth site order)
  calls      ${WORKDIR}/${track}.${panel}.gen${GEN}_chr${chr}.Lat3
  hap class  ${WORKDIR}/${track}.${panel}.gen${GEN}_chr${chr}.classes

Writes one tidy TSV: every (panel, chr, true ancestry, called ancestry) count,
so the matrices can be normalised any way the figure needs.

Run inside the pipeline env (needs numpy only):
    module load anaconda3/2024.06
    source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate shapeit5
    python3 -I scripts/confusion-matrix.py --help
"""
import argparse
import os
from array import array
import sys
from pathlib import Path

import numpy as np

# 3b recodes the Viterbi path 1->0 NAT, 2->1 EUR, 3->2 AFR before writing
# .Lat3, and 2b's .hanc truth uses the same 0/1/2 coding.
CODES = {0: "NAT", 1: "EUR", 2: "AFR"}


def read_truth_pos(sim_dir: Path, chrom: int) -> np.ndarray:
    """Physical positions of the truth rows, column 4 of the .snp file."""
    f = sim_dir / f"1kg_hgdp.chr{chrom}.snp"
    return np.loadtxt(f, usecols=3, dtype=np.int64)


def read_hanc(path: Path) -> np.ndarray:
    """Truth ancestry as (n_sites, n_haps), matching accuracy_v2.R.

    The file has ONE LINE PER HAPLOTYPE, each line a string of per-site
    ancestry codes -- not one line per site. accuracy_v2.R reads it as
    matrix(chars, nrow = n_sites, ncol = n_haps) filled column-major, which
    is the transpose of reading the lines as rows.
    """
    with open(path) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    if not lines:
        raise ValueError(f"empty hanc: {path}")
    n_sites = len(lines[0])
    bad = [i for i, ln in enumerate(lines) if len(ln) != n_sites]
    if bad:
        raise ValueError(f"{path}: haplotype lines differ in length "
                         f"(first is {n_sites}, line {bad[0] + 1} is "
                         f"{len(lines[bad[0]])})")
    haps = np.frombuffer("".join(lines).encode(), dtype=np.uint8) - ord("0")
    return haps.reshape(len(lines), n_sites).T.astype(np.int8)


def read_lat3(path: Path, keep: np.ndarray):
    """(positions, calls) from a .Lat3, keeping only the wanted hap columns.

    Loading the whole file was what got this OOM-killed. RFMix writes a column
    for EVERY haplotype, reference ones included, so the PEL + EAS arm is
    1,526 columns wide: at chr1's 1.8M sites that is 2.8 billion values, and
    np.loadtxt materialises them as float64 before any downcast. Only the 60
    admixed columns are ever scored.

    `keep` indexes the hap columns (0-based), as .classes numbers them. The
    admixed haplotypes are the class-0 ones, which RFMix writes last, so the
    common case is a contiguous block at the end of the line and rsplit pulls
    it off without touching the reference columns. A non-contiguous or
    non-trailing set falls back to a full split, which is correct but slow.
    """
    n = len(keep)
    tail = np.array_equal(keep, np.arange(keep[0], keep[0] + n))
    pos = array("q")
    vals = array("b")
    with open(path) as fh:
        if tail:
            first = fh.readline()
            if not first:
                raise ValueError(f"empty Lat3: {path}")
            n_cols = len(first.split())
            fh.seek(0)
            # +2 for the position and snp-id columns
            trailing = (keep[0] + n + 2 == n_cols)
        else:
            trailing = False
        if tail and trailing:
            for line in fh:
                parts = line.rsplit(None, n)
                pos.append(int(parts[0].split(None, 1)[0]))
                for x in parts[1:]:
                    vals.append(int(x))
        else:
            want = [2 + int(i) for i in keep]
            for line in fh:
                f = line.split()
                pos.append(int(f[0]))
                for i in want:
                    vals.append(int(f[i]))
    p_arr = np.frombuffer(pos, dtype=np.int64)
    v_arr = np.frombuffer(vals, dtype=np.int8).reshape(len(p_arr), n)
    return p_arr, v_arr


def admixed_cols(path: Path) -> np.ndarray:
    """Indices of the class-0 (admixed) haplotype columns within the calls."""
    cls = np.loadtxt(path, dtype=np.int64)
    return np.flatnonzero(cls == 0)


def one_combo(sim_dir, workdir, track, panel, gen, chrom):
    base = f"{track}.{panel}.gen{gen}_chr{chrom}"
    lat3_f = workdir / f"{base}.Lat3"
    cls_f = workdir / f"{base}.classes"
    done_f = workdir / f"{base}.done"
    hanc_f = sim_dir / f"{track}.{os.environ.get('ADMIX_POP', 'Brasa')}{chrom}.hanc"
    missing = [n for n, p in (("Lat3", lat3_f), ("classes", cls_f),
                              ("done", done_f), ("hanc", hanc_f))
               if not p.exists()]
    if missing:
        return None, f"missing {','.join(missing)}"

    truth = read_hanc(hanc_f)
    tpos = read_truth_pos(sim_dir, chrom)
    if len(tpos) != truth.shape[0]:
        return None, f"truth pos {len(tpos)} vs hanc rows {truth.shape[0]}"

    keep = admixed_cols(cls_f)
    rpos, calls = read_lat3(lat3_f, keep)
    if calls.shape[1] != truth.shape[1]:
        return None, (f"hap mismatch: truth {truth.shape[1]} vs "
                      f"class-0 {calls.shape[1]}")

    # intersect on physical position, exactly as accuracy_v2.R does
    shared, ti, ri = np.intersect1d(tpos, rpos, return_indices=True)
    if len(shared) < 100:
        return None, f"only {len(shared)} shared sites"
    T = truth[ti, :].ravel()
    R = calls[ri, :].ravel()

    # 3x3 counts in one pass
    m = np.zeros((3, 3), dtype=np.int64)
    ok = (T >= 0) & (T < 3) & (R >= 0) & (R < 3)
    np.add.at(m, (T[ok], R[ok]), 1)
    return m, f"{len(shared)} sites x {truth.shape[1]} haps"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sim-dir", required=True,
                    help="02_simulations/<ADMIX_POP>/gen<GEN>")
    ap.add_argument("--workdir", required=True,
                    help="the caller's output dir holding the .Lat3 files")
    ap.add_argument("--track", required=True, help="NAT or NATMXB")
    ap.add_argument("--gen", required=True)
    ap.add_argument("--panels", nargs="+", required=True)
    ap.add_argument("--chrs", nargs="+", type=int,
                    default=list(range(1, 23)))
    ap.add_argument("--label", default="", help="free text copied into every row")
    ap.add_argument("--out", required=True, help="output TSV")
    ap.add_argument("--allow-inconsistent", action="store_true",
                    help="downgrade a truth/call disagreement from fatal to a "
                         "skip. Off by default: a combo whose files exist but "
                         "disagree on length means something wrote them while "
                         "they were being read, and silently dropping it "
                         "leaves a hole in a publication table that nothing "
                         "downstream can see.")
    a = ap.parse_args()

    sim_dir, workdir = Path(a.sim_dir), Path(a.workdir)
    rows, skipped, absent = [], 0, 0
    for panel in a.panels:
        for chrom in a.chrs:
            m, note = one_combo(sim_dir, workdir, a.track, panel, a.gen, chrom)
            if m is None:
                # An absent input is a legitimate state: some arms are never
                # run, e.g. +50 MXB for the Mexican-like cohort, whose donors
                # would be inside that panel. An input that EXISTS but does
                # not line up is not -- that is a race or a corruption.
                if note.startswith("missing "):
                    print(f"  [absent] {panel} chr{chrom}: {note}",
                          file=sys.stderr)
                    absent += 1
                    continue
                msg = (f"{panel} chr{chrom}: {note} -- inputs exist but "
                       f"disagree. Most often this is a concurrent write to "
                       f"{sim_dir}; re-run when nothing else is writing "
                       f"there, or pass --allow-inconsistent to skip it.")
                if not a.allow_inconsistent:
                    sys.exit(f"ERROR: {msg}")
                print(f"  [skip] {msg}", file=sys.stderr)
                skipped += 1
                continue
            for t in range(3):
                for c in range(3):
                    rows.append((a.label, a.track, panel, chrom,
                                 CODES[t], CODES[c], int(m[t, c])))
            print(f"  [ok]   {panel} chr{chrom}: {note}", file=sys.stderr)

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    # write-then-rename, so a reader never sees a partial table
    tmp = out.with_suffix(out.suffix + f".tmp.{os.getpid()}")
    with open(tmp, "w") as fh:
        fh.write("label\ttrack\tpanel\tchr\ttrue_ancestry\tcalled_ancestry\tn\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    tmp.replace(out)
    print(f"wrote {out} ({len(rows)} rows, {absent} combos absent, "
          f"{skipped} skipped as inconsistent)", file=sys.stderr)

    # a readable summary of the thing we actually wanted to know
    if rows:
        print("\nWhere do true-NAT sites get called? (summed over chromosomes)",
              file=sys.stderr)
        for panel in a.panels:
            tot = {c: sum(n for _, _, p, _, t, cc, n in rows
                          if p == panel and t == "NAT" and cc == c)
                   for c in ("NAT", "EUR", "AFR")}
            s = sum(tot.values())
            if not s:
                continue
            print(f"  {panel:18} NAT {tot['NAT'] / s:6.2%}   "
                  f"->EUR {tot['EUR'] / s:6.2%}   ->AFR {tot['AFR'] / s:6.2%}",
                  file=sys.stderr)


if __name__ == "__main__":
    main()
