# accuracy_long/ — the per-haplotype tables, staged from the cluster

`accuracy_v2.R` writes `accuracy_long.tsv` (one row per track, panel,
chromosome, haplotype and ancestry) under `OUTDIR` on the cluster only — the
review copy in `results/accuracy_pilot*/` carries the pooled summaries but
not this. It is needed here because Honorato-Mauer et al. 2025 report TPR per
**haplotype pooled across chromosomes**, which cannot be recovered from the
pooled tables.

The files are small, roughly 24,000 rows each. Stage all eight with the
`04_accuracy*` directory each arm wrote to:

| staged name | cluster OUTDIR |
| --- | --- |
| `accuracy_pilot.tsv` | `04_accuracy` |
| `accuracy_pilot_chip_gsa.tsv` | `04_accuracy_chip_gsa` |
| `accuracy_pilot_flare.tsv` | `04_accuracy_flare` |
| `accuracy_pilot_flare_chip_gsa.tsv` | `04_accuracy_flare_chip_gsa` |
| `accuracy_pilot_MexLike.tsv` | `04_accuracy_MexLike` |
| `accuracy_pilot_chip_gsa_MexLike.tsv` | `04_accuracy_chip_gsa_MexLike` |
| `accuracy_pilot_flare_MexLike.tsv` | `04_accuracy_flare_MexLike` |
| `accuracy_pilot_flare_chip_gsa_MexLike.tsv` | `04_accuracy_flare_chip_gsa_MexLike` |

The exact OUTDIR names are whatever `finalize_pilot.sbatch` used, so list
`${PROJECT_ROOT}/04_accuracy*` and match them up rather than assuming.

Then, off the cluster:

    python3 slides/honorato_mauer_convention.py
