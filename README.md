# Diet-IgG-Microbiome

Processed source data and analysis code for **Diet-conditioned IgG and FcRn modulation link host–microbiome interactions to lipid metabolism during and after high-fat feeding**, by Song-Wei Huang, Ya-Hui Chang and Hong-Hsing Liu.

**Reproducibility scope:** This repository provides the processed datasets, analysis workflows and figure source materials supporting the associated manuscript and supplementary information. This repository includes the sustained-HFD IgG-transfer study and the systemic FcRn-modulation diet-switch study. The processed-data workflow verifies source digests, replays statistical results and audits archived evidence. It does not independently reconstruct all original raw sequencing or histology.

## Quick start

Use Python 3.13.18 in an isolated environment with the pinned versions in `requirements.txt`:

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/check_release_manifests.py
python scripts/verify_inputs.py
python scripts/replay_tables.py
python scripts/check_expected_results.py
python scripts/replay_microbiome.py
python scripts/replay_figure1c.py
python scripts/replay_functional.py
python scripts/replay_phenotypes.py
python scripts/replay_restored_endpoints.py --repo .
python scripts/replay_dual_magnification.py
python scripts/replay_shotgun.py
python scripts/replay_histology_images.py
python scripts/prepare_picrust2_inputs.py
python scripts/regenerate_current_figures.py
python scripts/verify_integrated_sources.py
python scripts/replay_diet_switch.py --output results/diet_switch.json
python scripts/replay_cross_asv.py --output results/cross_asv.csv
```

The final editable 14-slide presentation is `data/figures/reference/All_Figures.pptx`. The historical ten-figure renderer and its source files remain pinned for the validated IgG-transfer baseline. The current renderer produces 14 content-verification PNGs under `results/figure_replay_current/`, refreshing Figures 3, S2–S3 and adding Figures 7–8 and S5–S6. See [current figure replay](docs/current-figure-replay.md). These PNGs are not pixel-identical or fully annotation-equivalent substitutes for the approved deck. Generated outputs remain untracked.

## Source data and workflows

- `data/diet_switch/`: mouse-level fecal and serum IgG, blood biochemistry, body weights, receptor competition well readings and locked H&E measurements.
- `data/cross_asv/`: complete exploratory ASV screen with read-count and multiplicity sensitivity analyses.
- `data/supplementary/`, `data/audit/`: processed IgG-transfer source tables and historical correlation family; these are repository datasets rather than formal numbered tables in the current supplementary information.
- `data/microbiome/`, `data/sequencing/`: model matrices, ASV counts, filtered QIIME 2 artifacts, representative sequences and curated ENA manifest.
- `data/functional/`, `data/genome/`, `data/shotgun/`: functional predictions, chromosome and archived annotation/assembly evidence.
- `data/histology/`, `data/scfa/`: transfer-study measurements, representative full-field PNGs and fecal SCFA data.
- `docs/figure-data-map.md`, `docs/diet-switch-integration.md`, `docs/data-dictionary.md`, `docs/*-source-manifest.tsv`: panel dependencies, validation, units and source checksums.
- `docs/sequencing-provenance.md`, `docs/upstream-input-migration.md`, `docs/shotgun-workflow.md`, `docs/histology-workflow.md`: upstream provenance and optional rerun instructions.

Raw sequences are deposited in ENA study [PRJEB59237](https://www.ebi.ac.uk/ena/browser/view/PRJEB59237), including pooled donor HiFi shotgun run [ERR12660948](https://www.ebi.ac.uk/ena/browser/view/ERR12660948). The ENA run manifest identifies 177 relevant runs. Raw reads, complete assembly, third-party databases and original histological TIFFs are not embedded. Original histological images are available from the corresponding author upon reasonable request. Historical MiSeq and bead preprocessing records are incomplete. PICRUSt2 reference and BIOM authentication passed, but fresh inference was not performed. Shotgun replay audits archived evidence, not fresh assembly or annotation.

## Interpretation and limitations

Protein G bead-to-total representation is relative ASV representation, not a measured fraction of antigen-specific IgG-coated bacteria. Functional predictions do not establish enzymatic activity, SCFA production or host flux. Negative assay-derived IgG estimates are retained. The 50× ORO endpoint was retrospectively promoted for broader coverage; the historical 200× fixed-frame endpoint is reported in Supplementary Fig. S4. Nominal targeted comparisons and exploratory cross-ASV results should not be interpreted as confirmatory. The diet-switch H&E compact-vacuole endpoint is a restricted morphometric index, not total hepatic lipid content. The original image-level workflow requires private TIFFs, mappings and frozen intermediate records. No affinity constants were fitted to receptor competition data. The statistical replay includes exact permutation and ANCOVA sensitivity analyses; endpoint-wise closed testing does not control multiplicity across all lipid outcomes.

## Citation and licensing

Please cite the associated manuscript and versioned repository; see `CITATION.cff`. The archival DOI will be added when assigned. See [Licensing](LICENSE.md): independently authored analysis code is licensed under MIT; original study-owned data and figures are licensed under CC BY 4.0. Third-party materials retain their applicable original terms. See `docs/third-party-rights-review.md`. 
