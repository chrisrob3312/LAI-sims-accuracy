# results/ — what is here, and how to check a number

Every figure in the report traces back to a file in this directory. If you
want to audit a claim rather than trust it, start with the verifier:

    python3 scripts/verify-report-numbers.py

It recomputes 43 of the report's headline numbers from the raw per-haplotype
counts and prints, for each one, the claim, the file it came from, the
recomputed value and PASS or FAIL. It deliberately does **not** read the
derived tables that produced the claims, so it is an independent path to the
same answer rather than a restatement of it. It exits non-zero on any failure.

## The raw tables

| directory | what it holds | rows |
| --- | --- | --- |
| `accuracy_long/` | **the rawest thing in the repository.** One row per track, panel, chromosome, haplotype and ancestry, with raw `n_sites`, `n_correct`, `n_pred`, `n_fp`, `n_fn`. Every metric in the report is a sum over subsets of these. Eight files, one per arm. | ~23k each |
| `accuracy_pilot*/` | `accuracy_v2.R`'s own summaries per arm: `accuracy_summary.tsv` (pooled metrics with block-bootstrap intervals), `accuracy_per_chr.tsv`, `panel_vs_baseline.tsv` (paired Wilcoxon against HGDP), and diagnostic PDFs. | 15–18 |
| `accuracy_pilot_*_common*/` | the same, scored on the markers RFMix and FLARE share, so the caller comparison is like for like. | 15–18 |
| `archive_aug2026/` | the pre-rerun tables, recovered from commit `26eee4e`, so the August contrast is reproducible rather than remembered. | 33 |
| `tables/` | everything derived: the publication tables, the published-convention comparison, the confusion matrices. | varies |

## Which file answers which question

- **"Where does this accuracy number come from?"** → `accuracy_long/<arm>.tsv`.
  Sum `n_correct` and `n_fn` over the rows you want; recall is the ratio. Every
  other metric follows from `n_correct`, `n_fp`, `n_fn` and the arm total.
- **"Is this difference significant?"** → `accuracy_pilot*/panel_vs_baseline.tsv`
  for the per-block paired Wilcoxon, or `tables/honorato_mauer_panel_tests.tsv`
  for the same comparison on the published unit (one TPR per haplotype, n = 60).
- **"Does it agree with the published benchmark?"** →
  `tables/honorato_mauer_tpr.tsv`, which puts our per-haplotype means and SDs
  beside the ranges from Honorato-Mauer et al. 2025 Table 1.
- **"Do the new panels actually help?"** →
  `tables/honorato_mauer_improvement.tsv`.
- **"What changed since August?"** → `archive_aug2026/` against the current
  `accuracy_pilot*/`.

## What stays on the cluster

Only the per-site data, because of size:

- `03_rfmix/.../<track>.<panel>.gen<N>_chr<C>.Lat3` — one ancestry call per site
  per haplotype, the direct output of the callers. Several GB per arm.
- `02_simulations/.../<track>.<pop><C>.hanc` — the simulated truth mosaics.
- `04_accuracy*/` — the full scorer output, including the bootstrap draws
  (`accuracy_tract_bootstrap.tsv`) and the per-individual and tract tables.
  `accuracy_long.tsv` from each is staged here; the rest is reproducible by
  re-running the scorer.

Everything needed to check a reported number is in this repository. The
cluster files are needed only to re-derive the counts from the calls
themselves, which `scripts/confusion-matrix.py` does.
