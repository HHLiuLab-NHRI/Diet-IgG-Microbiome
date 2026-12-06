# Data dictionary

This guide describes the processed IgG-transfer and longitudinal microbiome data. The exact field names in the CSV/TSV files are retained. See [figure-data-map.md](figure-data-map.md) for figure dependencies and the replay scripts for calculation details. No raw-image or raw-sequence reconstruction is implied.

## Common conventions

- HFD = high-fat diet; IgG = immunoglobulin G; PBS = phosphate-buffered saline. Treatment codes in historical tables: HH = HFD-IgG, CH = chow-IgG, NH = PBS. Timing: early = weeks 0–8 of HFD, delayed (late in historical data) = weeks 6–14. Week is counted from HFD initiation, not from transfer.
- Mouse IDs (e.g., 1HH) identify experimental animals within the study, whereas sample IDs (e.g., 1HH0w) denote mouse/visit. Blinded IDs Mxxx (mouse) and Ixxxx (image) are distinct namespaces. Use the provided tables and replay linkage, not ID numbering, to relate endpoints. Mouse is the biological replicate; repeated visits, fields and matched bead/total libraries are not independent animals.
- ASV = amplicon sequence variant; candidate ID 919e5f02e13f954c6d412316289030c7. Relative abundance in percent is 100 × candidate reads / library reads. Protein G bead association is relative representation, not the absolute fraction of IgG-coated bacteria.
- Blank cells denote unavailable measurements; negative assay-derived IgG estimates are retained. AUC = trapezoidal area under the curve; P values are two-sided unless specified otherwise. Holm or BH adjustment families are documented in the manuscript and replay scripts.

## Supplementary tables (data/supplementary)

| File | Rows / observation unit | Fields and units |
|---|---|---|
| S1_serum_and_fecal_IgG.csv | 23 mice | mouse_id, cohort, treatment; serum_IgG_week_0_ug_per_mL through serum_IgG_week_8_ug_per_mL: μg/mL (eight early IgG recipients); serum_IgG_AUC_0_8_ug_week_per_mL: μg·week/mL; fecal_sampling_week: 8 or 14; fecal_IgG_ng_per_mg_feces: ng/mg feces |
| S2_ASV_longitudinal.csv | 57 bulk-fecal observations | panel: figure panel designation; cohort, mouse, group, week, sample; reads: candidate count; depth: total reads; rel_pct: relative abundance (%) |
| S3_mouse_matched.csv | 11 early recipients | Mouse ID, Treatment; ORO 50x area (%): exterior-only endpoint; ORO 200x fixed-frame area (%): pooled three-field endpoint; Candidate ASV bulk-fecal reads and Total fecal sequencing reads; Bulk-fecal ASV relative abundance (%); Candidate ASV bead-associated reads and Bead sequencing reads; Bead-associated ASV relative abundance (%); Log2 bead-to-total representation: pseudocount-adjusted log2 ratio; Baseline-normalized glycogen AUC (ratio × weeks) |
| S4_glycogen_full.csv | 11 early recipients | mouse_id, treatment; week_{0,1,2,3,5,7}_glycogen_mg_per_g_wet_weight: mg/g wet feces; week_{0,1,2,3,5,7}_baseline_normalized_ratio: concentration divided by week 0; absolute_AUC_mg_per_g_wet_weight_times_week: mg/g × weeks; normalized_AUC_ratio_times_week: ratio × weeks |
| S5_ASV_ORO_correlations.csv | 6 predictor/endpoint pairs | predictor, endpoint; n: 8 early IgG recipients; spearman_rho: rank correlation; extreme_permutations: count with absolute statistic at least observed; total_permutations: 576; p_exact: extreme/total; p_holm_three: Holm within magnification; p_holm_six: Holm across both magnifications |
| S6_ORO_animal_level.csv | 23 mice | Blinded mouse ID, Cohort, Treatment; ORO 50x exterior-only area (%); ORO 200x fixed-frame area (%) |

The S3 bead-to-total calculation uses log2 of the ratio of (candidate count + 0.5)/(library depth + 0.5 × 379) between matched bead and bulk fractions. The 379 shared ASVs in this pseudocount calculation are unrelated to the 379 MetaCyc pathways in Fig. 1C. The six correlations permute outcome ranks within each of the two IgG treatment blocks (4! × 4!); PBS recipients are not included in inference.

## Histology (data/histology)

| Field / pattern | Meaning |
|---|---|
| blind_id, blind_mouse, mag | Blinded field, animal, nominal magnification (50 or 200) |
| cohort, group | Historical early/late and HH/CH/NH codes |
| decision, action, reason, flags | Archived provisional segmentation/QC decision and annotations; not independent pathological validation |
| frame_pixels | Fixed-frame pixels after exclusion of the annotation rectangle |
| auto_roi_pixels, roi_pixels, outer_roi_pixels | Proposed automatic ROI, selected ROI, exterior-only ROI pixel denominators |
| roi_frame_pct, exterior_pct, lumen_pct, extra_relaxed_exterior_pct, possible_lumen_pct | Area percentages used in QC/ROI sensitivity |
| HSV_S40, HSV_S30, LAB_A15 | Historical strong-stain primary and alternative segmentation thresholds; see histology-workflow.md and original scripts |
| *_roi_pixels, *_outer_pixels, *_frame_positive_pixels | Stain-positive pixel counts for selected ROI, exterior-only ROI, and fixed frame |
| *_roi_pct, *_outer_only_pct, *_frame_pct, *_auto_pct | Percent positive area under corresponding denominator |
| n_fields, flagged_fields | Number of contributing fields and flagged fields per mouse/magnification |
| *_mean_field_pct, *_field_min_pct, *_field_max_pct | Arithmetic field summaries, not the pooled pixel endpoint |

The 50x primary endpoint is HSV_S40_outer_only_pct from one broad field per mouse; internal lumens remain in its denominator. The 200x endpoint is HSV_S40_frame_pct, computed from summed positive pixels and summed fixed-frame denominators over three fields per mouse. It is not an arithmetic mean of percentages with unequal denominators. These are strong ORO-positive area fractions, not validated intracellular lipid-droplet area. There are 92 quantitative fields, 23 mice and 46 animal/magnification rows. The 12 representative 200x fields are illustrative. Original TIFFs are available from the corresponding author upon reasonable request. The exact export report, full-field PNGs, and provenance are in representative/.

## Other processed inputs

| Directory / file | Unit and important fields |
|---|---|
| data/scfa/SCFA_raw.csv | Early mouse/visit; sample_no, mouse, group, week; acetate, propionate, butyrate (μg/g dry feces). Molar sum (μmol/g) is calculated using 60.052, 74.079, 88.106 g/mol, respectively. |
| data/microbiome/figure1/community_pair_metadata.tsv | 28 paired mice; MouseID, start/end_week, start/end_sample, Strain, Diet, Sex. Change-vector matrices use paired samples; primary_pathway_relative.tsv has 379 pathway rows and 84 sample columns (relative abundances, proportions). |
| data/microbiome/figure3/*_counts.tsv | ASV by sample read-count matrices; candidate and reference contrast tables link to longitudinal and bead/total analyses. |
| data/sequencing/ena_runs.tsv | One sequencing run per row: cohort, sample_id, run/study/sample_accession, sample_alias, experiment_title, instrument_model, read_count, fastq_ftp, fastq_md5, submitted_ftp, submitted_md5. Submitted and ENA-converted checksums are distinct. |
| data/sequencing/early_bead_total_pairs.tsv | Eleven matched early week-8 specimens; MouseID, Group, Week and shared sample accession, separate bound/total run accessions, read counts, filenames, FTP locations and MD5 digests. |
| data/sequencing/processed/scid_metadata.tsv | ID, Timing, Transfer, Week, Accession, sample_name, MouseID, condition; filtered QZA tables and representative FASTA sequences preserve processed sequence/feature IDs. |
| data/functional/sample_contributions.tsv | cohort, trait (KO/EC), marker, label, units, sample, mouse, group, week; community, lead, other (predicted support per community genome equivalent), lead_fraction (lead/community). |
| data/functional/W0_W6_paired_mice.tsv | trait, marker, mouse, group; community/lead/other at W0 and W6 and corresponding W6−W0 deltas. Predicted support, not measured flux. |
| data/functional/ | Study-specific per-ASV copy predictions, copy-number-normalized abundance, carrier distribution, paired summaries and test outputs. |
| data/genome/, data/shotgun/ | Study-derived chromosome (bp), predicted coding sequences/proteins, annotation coordinates, HMMER scores and domain hits, KO thresholds, dbCAN calls, ANI, coverage (read depth), and reference accession/identity/checksum evidence. See shotgun-workflow.md for threshold definitions, coordinate conventions and archived-vs-rerun scope. |

The file-specific replay scripts are authoritative for historical intermediate schemas; this guide does not redefine the original archival formats. Reference database identifiers and annotations remain subject to their respective source terms.
