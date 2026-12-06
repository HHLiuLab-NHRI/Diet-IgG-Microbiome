# Exploratory cross-ASV correlation screen

The eight week-8 early-transfer IgG recipients are analyzed using the existing sequence-matched bead and total ASV matrices and matched 50×/200× hepatic ORO measurements. Full library totals are checked against the lead-ASV phenotype table. The 200× endpoint is joined using the unique exact 50× value within the early cohort, with treatment checked in the Python replay. No PBS mice or pseudocounts are used. The ratio is log2(bead relative abundance / total relative abundance). Spearman rank tests enumerate all 576 permutations within donor-IgG treatment strata. BH adjustment is computed separately per magnification and jointly over both magnifications within each read-count threshold (1, 5, 10).

`results.csv` contains every eligible ASV and all nominal and adjusted results. Calculated independently from the repository source matrices on 2026-12-02 and regression-checked against the manuscript. Lead ASV SHA-256 sequence identifier: 88062a5d5e57220780d60befb7b73ece1d24a346406d1f07002e954bae9c1214. The rows are exploratory. None of the associations survived the joint two-magnification adjustment at any threshold. One low-abundance ASV passed BH at 200× alone for threshold 1. The lead was the only nominally significant ASV at thresholds 5 and 10.

Replay: `python scripts/replay_cross_asv.py --output results/cross_asv.csv`. The Python replay compares its outputs with the archived table; a clean-checkout Python run remains required before release.

## Source Git blobs (unchanged)
- `data/microbiome/figure3/bead_counts.tsv`: `c8f01f83a07c0930ab78577e050f58528bd37616`
- `data/microbiome/figure3/paired_total_counts.tsv`: `1431cfb34e9e8b6dca5e946fe944762e2c9b170e`
- `data/histology/reference_mouse_matched_50x.csv`: `47b49708cec2ba822cea428d0ec2b399ca3efc9b`
- `data/supplementary/S6_ORO_animal_level.csv`: `c7922e238922bad0311eef912f85088a2de5a9fa`
