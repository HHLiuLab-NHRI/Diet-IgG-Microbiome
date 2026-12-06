# Systemic diet-switch experiment: processed source measurements

This extension accompanies the integrated manuscript **Diet-conditioned IgG and FcRn modulation link host–microbiome interactions to lipid metabolism during and after high-fat feeding**. It does not replace the historical IgG-transfer workflow. The processed-data replay covers both the historical transfer study and the integrated diet-switch study.

## Source normalization and units

The five TSV matrices preserve all source numeric strings (outer whitespace removed), with weeks as rows and original mouse numbers as columns. Mouse numbers 1–4 = GL (source hGL), 5–8 = MSTHN, 9–12 = PBS. All animals male BALB/c, approximately 4–5 weeks at onset; random assignment; eight weeks HFD then twelve weeks chow; weekly intraperitoneal treatment weeks 8–18 inclusive (25 mg/kg antibody, 5 mg/mL PBS, derived volume 5 mL/kg); washout weeks 19–20. PBS volume not separately confirmed. Submandibular blood sampling weeks 7, 12, 20; biochemical testing by National Laboratory Animal Center, Taiwan. Analyzer not confirmed.

| File | Source filename | Units / interpretation |
|---|---|---|
| serum.tsv | Serum(1).csv | mouse IgG mg/mL |
| blood.tsv | BloodBiochem.csv | each cell TG,HDL,glucose in mg/dL; empty glucose at weeks 7,12; ratios recomputed |
| fecal_mouse.tsv | Feces.csv | dilution-corrected ng/mL extract; divide by 100 to obtain ng/mg wet feces |
| fecal_human.tsv | huFeces(1).csv | same units; eight treated mice only; zeros retained |
| body_weight.tsv | AbsBW.csv | grams; calculate percent change from each animal's week 0 |
| he_mouse_level.csv | DSH05_unblinded_results.zip / mouse_level.csv | locked compact-vacuole counts, denominators A and B0, original source filenames and SHA-256; CRLF normalized to LF |

Mouse IgG AUC weeks 8–18; human IgG AUC weeks 9–18; no fabricated week-8 value. Body weight AUC weeks 8–18; washout excluded. Serum IgG changes week 12 or 20 minus week 7; lipid changes week 20 minus week 7. Fecal mouse IgG Cayman 501240; human IgG Elabscience E-EL-H0169. H&E index = 100 × compact_px/A_denominator_px. Optical magnification 10× eyepiece and 5×/20× objectives; scale bar calibration remains nominal. The H&E source table is an endpoint replay, not a pixel-level replay.

## Status / remaining inputs

- All 80 receptor competition readings and 160 cached numeric source cells are archived under `receptor/`; the linked original workbook is retained privately and excluded from the public export.
- Original H&E review annotations, scripts, endpoint lock and mouse-level results are archived; full original TIFFs, private mapping, point-stratum sampling key and frozen intermediate mask files are still required for pixel-level historical replay.
- Author-edited manuscript and supplement are archived privately. The final integrated artwork has been archived and authenticated.
- Do not mark public release ready until all new inputs are authenticated, analyses reproduced, original-image access and release rights reviewed, and clean checkout validated. Historical IgG-transfer checks cover the transfer-study inputs only; the integrated replay covers the diet-switch data.

See SHA256SUMS for canonical normalized input checksums.

See [integrated source intake](../../docs/diet-switch-integration.md) for current status and source checks.
