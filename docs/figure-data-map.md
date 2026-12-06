# Final manuscript figure-to-data map

Figure dependencies for the associated manuscript and supplementary information. The current independent renderer produces eight main and six supplementary content-verification figures. Historical verification outputs remain available for provenance. Neither is a pixel-identical substitute for approved artwork. S1–S6 source tables referenced below are repository data, not numbered tables in the current supplementary document.

| Panel | Main source inputs | Replay and limitations |
|---|---|---|
| 1A–B | `data/microbiome/figure1/`: paired change matrices, wild weights, paired distances, metadata | `replay_microbiome.py`; 28 mice, wild bootstrap/HC3 contrasts |
| 1C | Same directory: 379 x 84 pathway matrix and metadata | `replay_figure1c.py`; 9,999 mouse-bootstrap draws, sex-adjusted effects |
| 2A | Approved design artwork | Schematic, not individual injection log |
| 2B–C | Supplementary Table S1 | `replay_tables.py`; serum/fecal IgG |
| 3A | `data/microbiome/figure3/`: bead and total count matrices | `replay_microbiome.py`; expected richness at depth 13,084, full BH family |
| 3B | Same matrices, candidate sequence identity; S3 | Exact contrasts and screening family; 0.5-read pseudocount, K=379 |
| 3C–D | Early/delayed count tables; S2 | Full longitudinal sign-test family and candidate replay |
| 4A | `data/genome/`, `data/shotgun/`: contig, annotation and HMMER records | `replay_shotgun.py`, `replay_functional.py`; archived evidence |
| 4B–D | `data/functional/`: native predictions, normalized ASV values, paired contributions | `replay_functional.py`; eight tests with Holm adjustment |
| 5A–B | Supplementary Table S4 | `replay_tables.py`; all six visits, trapezoidal AUC, exact tests |
| 6A | `data/histology/`, S6 | `replay_phenotypes.py`, `replay_dual_magnification.py`; primary 50x exterior-only endpoint |
| 6B–E | `data/histology/representative/`, approved artwork | `verify_representative_images.py`; 12 authenticated 200x fields; physical calibration unverified |
| 6F–H | S3, S5, historical matched data | 576 stratified permutations; three-test 50x and six-test Holm families |
| S1 | Chromosome coordinates and gene annotations | Archived evidence audit and locus rendering |
| S2A-B | Six native EC-based organic-acid markers | `replay_restored_endpoints.py`; six-marker Holm family |
| S2C | Early-transfer normalized ASV abundances and PTB-BUK copy predictions | `replay_restored_endpoints.py`; three pooled temporal contrasts |
| S3 | `data/scfa/`: concentrations and archived test outputs | `replay_phenotypes.py` and `replay_restored_endpoints.py`; 12 pooled temporal and 16 treatment AUC comparisons |
| S4A | `data/histology/`, S6 | Historical 200x pooled fixed-frame endpoint; four-treatment-contrast Holm family |
| S4B–D | S3, S5, historical matched data | `replay_dual_magnification.py`; 576 stratified permutations, 200x and six-test Holm families |
| 7A | Author-approved integrated artwork and experiment design in `data/diet_switch/README.md` | Schematic: weeks 8–18 treatment, weeks 19–20 washout |
| 7B–C | `data/diet_switch/fecal_mouse.tsv`, `fecal_human.tsv` | `replay_diet_switch.py`; absolute AUCs, weeks 8–18 and 9–18; exact tests |
| 7D | `data/diet_switch/serum.tsv` | Exact tests and closed testing for changes from week 7 |
| 8A–D | `data/diet_switch/blood.tsv` | Welch's ANOVA, two-sided Welch's tests and closed testing; exact and ANCOVA sensitivity |
| 8E / S6D | Integrated artwork, `data/diet_switch/histology_locked/mouse_level.csv`, `scripts/diet_switch_histology/working/DSH06_representative_HE.py` | Historical selection rule; independently acquired 50× and 200× images; original TIFFs and frozen mapping required for image authentication |
| 8F | `data/diet_switch/he_mouse_level.csv`, locked H&E records and original workflow scripts | Processed-endpoint replay; Welch and exact sensitivity; not full original-image replay |
| S5A–C | `data/diet_switch/receptor/S5_wells.csv`, `source_cells.tsv` | All 80 raw readings and actual reaction concentrations; no affinity fitting |
| S6A–C | `data/diet_switch/body_weight.tsv`, `blood.tsv` | Body-weight change AUC, HDL and glucose; Welch's ANOVA |
| Exploratory cross-ASV screen | `data/cross_asv/results.csv`, original bead/total matrices and paired ORO values | `replay_cross_asv.py`; 576 within-treatment permutations; BH and read-count sensitivity |

See `docs/current-figure-replay.md` for current scope, `docs/figure-replay.md` for historical scope and `docs/workstation-validation.md` for historical acceptance. Raw sequencing reconstruction and independent physical calibration remain separate questions.
