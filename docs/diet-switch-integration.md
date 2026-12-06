# Integrated manuscript reproducibility and validation

**Diet-conditioned IgG and FcRn modulation link host–microbiome interactions to lipid metabolism during and after high-fat feeding.**

## Verified integrated inputs

- Earlier integrated artwork (retained in the private archive, not distributed here): 62,198,380 bytes, SHA-256 7917b2319ce267b2ee8c1ca0391b982140de26bb7d075a09171e38dc3084e5bd; authenticated against the supplied author file via Git blob SHA f1fd04a3ec2425d23c5b663341e88844d28bbedb.
- Receptor competition: `data/diet_switch/receptor/S5_wells.csv` and `source_cells.tsv` preserve the 80 raw well readings, recorded reaction concentrations and 160 cached source-cell values. FcRn pH 6.0 and 7.2 and FcγRIIIa (V158) comprise 24, 24 and 32 wells. The highest pH-6.0 MSTHN reaction concentration is 38.40909090909091 µg/mL. The original workbook is retained privately because it contains external links to local laboratory files; its SHA-256 is 372d8639c48663e758e4f66b28e51d969da4fe692c86231f33a9731414140f04. All 80 plotted positions matched source values in the author artwork (maximum absolute log10 error < 0.000002 and raw RLU error < 0.4 RLU). No affinity fitting.
- Histology: ten original Python scripts and two JSON review annotation files, plus seven locked output files. The unblinding script and point-review hash match the historical endpoint lock. The twelve completed overview fields contain 23 polygons; 144 blinded answers are present. The locked mouse-level data agree with the normalized endpoint used in Fig. 8. Raw point-answer totals do not establish stratum-specific validation estimates without the frozen point-sampling key.
- `docs/integrated-source-manifest.tsv`: checksums and sizes of 22 public-candidate integrated source files, including the final figure deck and numeric source-cell export.

## Reproducibility

Run in the pinned environment from the repository root:

    python scripts/verify_integrated_sources.py
    python scripts/replay_diet_switch.py --output results/diet_switch.json
    python scripts/replay_cross_asv.py --output results/cross_asv.csv

Hosted clean-checkout CI passed on the integrated analysis commit 63ba4a2f6aef56ccc0647c331a24105ff1eb03cf and after the artwork upload at 3050500472e032af681d89f973dc39e3b8016a20. The updated artwork/source-cell manifest also requires a successful CI run on the final reviewed candidate. Historical IgG-transfer verification checks remain in place.

This is processed-source and statistical reproducibility. Original TIFFs, blinded field mapping, frozen intermediate masks and point-stratum sampling key are not included. Full historical image-level replay requires the original files and verification against endpoint-lock pins. Do not regenerate a random blinded mapping and represent it as historical. Original image files are available from the corresponding author upon reasonable request.

Public export excludes private submission documents, internal laboratory protocols, the original linked workbook and previous Git history. A final snapshot inventory, privacy/rights review, and clean-snapshot validation are required before publication.


## Publication synchronization, 2026-12-06

Current publication package: the associated manuscript, supplementary information and approved artwork.
The current artwork supersedes the earlier integrated presentation.

Current artwork: `data/figures/reference/All_Figures.pptx`.
SHA-256: `e4825f5fe63f1ff2c7e38545bf42bafb1cf97f8234c688cf512d6e9631bbb9bc`.

The superseded integrated artwork is retained in the private research archive.
It is not part of this release.

All 21 restored functional and SCFA temporal contrasts
passed independent EPYC replay.

The archived historical artwork-validation claims above
refer to the earlier artwork. Current figure-content
regeneration and final release validation remain separate gates.
