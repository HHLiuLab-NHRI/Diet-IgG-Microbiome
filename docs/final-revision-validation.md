# Final revision validation scope

The earlier authenticated artwork and supplementary tables supersede the earlier reference assets. S1, S2 and S4 are unchanged; S3 adds 200x ORO values, S5 includes all six correlation rows, and S6 provides both endpoints for 23 mice. The eight original unchanged PNGs remain byte-identical. Figure 6 and S4 use final approved artwork. The repository deck changes only hidden core metadata, not visible artwork. Twelve lossless source PNGs and their author-side blinded export report are supplied. The final representative selection and all six correlations/eight treatment contrasts passed separate local checks using the archived input tables. The original 92-field replay and shotgun provenance acceptance pertain to the unchanged historical inputs. Full-checkout verification subsequently passed, as described below. Independent physical calibration remains unverified.


## Accepted integrated workstation result

The author-supplied validation report (schema 2; 2026-11-27T12:56:31.065360+00:00) recorded PASS for all 17 gates. The validated staged tree b7a41959b542a74d6bb6a889270f684fb5a8e216 exactly matched the integrated scientific snapshot (commit df71b3a312b4918e45176aeef033bc41197c152b) at the time of verification. The candidate contains 236 tracked files, including 65 changed paths in the migration. All 154 entries across the six staged source-manifest families passed (functional 43, phenotype 10, sequencing 4, shotgun 46, histology 35, figure 16); the separate supplementary-input manifest also passed. The ten verification figures rendered, and the terminology/privacy scan reported zero findings and zero skipped entries. All table, microbiome, concordance, functional, phenotype, dual-magnification, shotgun, archived histology and processed PICRUSt2-input checks passed. The source checkout was unchanged during validation.

Environment: Python 3.13.18, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, Matplotlib 3.11.2, h5py 3.16.0, Pillow 13.0.0, scikit-image 0.26.0.

Decision: accept the earlier integrated processed-data candidate. The earlier original shotgun checks, ordered FASTA/FASTQ equivalence, PICRUSt2 reference/BIOM authentication and 92-field TIFF replay are carried forward, not newly executed. The representative TIFF authentication was performed on the author workstation; the updated processed gate verifies lossless exports and selection. The original compressed FASTA remains unavailable. Independent physical calibration and biological mask review were not established. This report concerns scientific reproducibility, not full upstream reconstruction.

## Independent hosted replay

A fresh Ubuntu 24.04 checkout using Python 3.13.18 and the pinned requirements completed GitHub Actions run 46006139492 successfully. Dependency installation, all seven source manifests, statistical and archived-evidence checks, ten figure renderings and the unchanged-input check all passed. The hosted run does not repeat the private original-image gate or perform new upstream inference.

## Historical reference artwork revision

The author-reviewed revision clarifies Figure 2 dosing, Figure 4 functional labels, Supplementary Figure S1 taxonomy formatting and Supplementary Figure S4 axis layout. All six supplementary tables and the underlying scientific inputs and statistical procedures are unchanged. The twelve embedded histology images retain their original authenticated PNG bytes and full-field geometry. The manuscript clarifies that the three 200x fields were selected according to the operator’s subjective perception of randomness; the separate retrospective selection of representative photographs is unchanged. The prior authentication-stage validation is historical evidence; routine replay must pass for the revised artwork. No new original-TIFF authentication, raw-read processing or functional inference is claimed.


## Integrated publication candidate

Publication package: associated manuscript,
supplementary information and approved editable artwork.
Target journal: Gut Microbes.

EPYC validation on 2026-12-06 established:

- Baseline processed-data replay at commit
  909ed43708d239fb2e5157b8447fd13dbfb98c74.
- All 21 restored functional and SCFA temporal contrasts
  independently reproduced.
- All existing source manifests passed.
- Updated integrated artwork authenticated.
- All 18 embedded representative histology pictures retained
  their previous authenticated image identities.
- All 14 current figure-content PNGs generated successfully.
- Seven retained verification figures were byte-identical
  to the preceding baseline outputs.
- All generated output checksums passed.
- Visual review of the 14 verification figures completed.

Current artwork SHA-256:
e4825f5fe63f1ff2c7e38545bf42bafb1cf97f8234c688cf512d6e9631bbb9bc

The approved editable artwork remains authoritative.
Independent PNG renderings verify scientific content,
not exact publication layout or complete annotation equivalence.

Environment: Python 3.13.18 with the pinned dependencies.

These results establish processed-data reproducibility,
not fresh raw-read inference, genome assembly, original TIFF
reconstruction or independent physical scale calibration.

Final staged-tree validation and clean-history public-candidate
review remain separate acceptance gates.
