# Representative image authentication

Earlier authenticated Figure 6B–E uses twelve authenticated 200x full-field photographs. The final photographs were selected uniformly for both cohorts using a deterministic rule applied retrospectively to the archived measurements, independent of their appearance, as detailed in `docs/histology-workflow.md`.

| Cohort | Group | Mouse | H&E | ORO |
|---|---|---|---|---|
| Early | HFD-IgG | M008 | I0223 | I0217 |
| Early | chow-IgG | M001 | I0006 | I0177 |
| Early | PBS | M018 | I0045 | I0059 |
| Delayed | HFD-IgG | M004 | I0066 | I0145 |
| Delayed | chow-IgG | M019 | I0025 | I0247 |
| Delayed | PBS | M003 | I0183 | I0109 |

Author-side TIFF authentication and lossless PNG export passed for all 12 images (Python 3.12.16, Pillow 13.0.0). The three source selection tables and the original private manifest were verified. Exported PNG bytes and decoded RGB values were independently checked, as were the final deck's embedded PNGs. All full fields preserve the original 50 micrometre annotations; their 149-pixel length is internally consistent with nominal acquisition magnification. Independent calibration evidence remains unavailable. The images and blinded provenance are in `data/histology/representative/`. Original histological images are available from the corresponding author upon reasonable request; the original private manifest is not distributed. The metadata-sanitized deck has exactly the same slide and media bytes as the author artwork. The approved Figure 6 PNG is unchanged by repository preparation. No changes to quantitative ORO measurements or statistics were made.

The historical reference presentation retains all twelve original embedded PNGs, panel identities and full-field geometry; the Figure 6 PNG remains byte-identical to the earlier authenticated PNG. The revised artwork digests are recorded in `data/histology/representative/artwork_provenance.json`.
