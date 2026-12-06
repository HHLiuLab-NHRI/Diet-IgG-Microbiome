# Figure 1C reproducibility and input provenance — resolved

Run from a clean checkout, with the Python environment specified in `requirements.txt`:

    python scripts/replay_figure1c.py

No private archive, laboratory filesystem or external input is necessary. The two processed source tables in `data/microbiome/figure1/` are byte-identical to the original accepted 04E outputs.

| Input | Bytes | SHA-256 |
|---|---:|---|
| primary_metadata.tsv | 4329 | cf46b1f487d61c8200293f49725cf742e2cad5f0639a036640eec372c945350d |
| primary_pathway_relative.tsv | 615456 | ead3b61fa7dd254e4ed61476157c9c0e166d76ccae2f6c91a34fa2c32f69c20a |

The source metadata contain 84 samples from 30 mice (weeks 4, 12, 20), including missing visits. The pathway table contains all 379 native PICRUSt2 pathways, not a selected signature. The script uses square-root relative abundances, within-strain/week sex-adjusted diet contrasts, and 9,999 whole-mouse bootstrap resamples stratified by strain, diet and sex, with seed 20261119. The same mouse weights are used at both endpoints. The temporal contrast is calculated within each bootstrap replicate. Percentile 95% confidence intervals are computed from the bootstrap distributions. The per-pathway contrasts are used to calculate cross-strain Spearman correlation, not independent significance tests.

## Independent audit

The author-supplied original 05C review archive matched the recorded SHA-256 digest 367d979e0bdb1bab763911a42aebe9f2c272ad6e0ae5c87ab7538b8ce46f9e99 (2,612,449 bytes). All nine output-file SHA-256 hashes in its report matched. The standalone replay was executed locally with Python 3.13, NumPy 2.3.5, pandas 2.2.3 and SciPy 1.17.0, against the extracted original archive. The original execution used Python 3.11.18, NumPy 2.4.6, pandas 2.3.3 and SciPy 1.17.1.

All 9,999 × 30 mouse bootstrap multiplicities reproduced exactly. All 29,997 bootstrap correlation values (week 4, week 20, paired difference) reproduced within absolute tolerance 1e-5 (maximum difference 9.74064e-6). All nine summary estimates and confidence limits reproduced within 2e-6 (maximum difference 1.37584e-6). The numerical source of the very small differences was not isolated; they are compatible with numerical differences between runtime environments, and do not change any rounded manuscript value. Do not claim bitwise-identical floating-point results.

| Contrast | Original estimate | Original 95% CI | Replay estimate | Replay 95% CI |
|---|---:|---|---:|---|
| Week 4 | 0.7351399631 | 0.5231746543, 0.7703402312 | 0.73513886 | 0.52317486, 0.77033973 |
| Week 20 | 0.2503010221 | 0.0217196657, 0.4838142329 | 0.25030130 | 0.02171980, 0.48381427 |
| Week 20 minus week 4 | -0.4848389410 | -0.6232384227, -0.2513013364 | -0.48483757 | -0.62323849, -0.25130133 |

The script checks the original summary values automatically. It writes the full resampling and correlation distributions; the optional `--audit-archive` parameter supports independent comparison to the original extracted 05C archive when available. The historical archive also includes legacy/B6 and exploratory signature analyses not required for Fig. 1C, so the entire archive is not copied into the public-release candidate. The original archive remains in the lab's historical records.

This closes the **processed-profile statistical reproducibility** gap for Fig. 1C, not the upstream FASTQ-to-PICRUSt2 reconstruction. Full sequencing provenance and the raw-to-processed workflow remain required for end-to-end reproduction.
