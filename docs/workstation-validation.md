# Earlier workstation validation

On 2026-11-27, the author-supplied EPYC validation report for base commit 2cb77d3c6756b7ff2727cb3d2d7813272ba9fb1e recorded PASS for all 14 required processed-data gates. The original terminology scan reported one historical script path, which was corrected before integration.

## Integrated candidate

The second author-supplied validation report, timestamp 2026-11-27T10:09:27.443355+00:00, identifies integrated commit 95f222c497edeb31e5fe47380cc98bf1aa4d70d1. The integrated tree was independently checked to match that commit, with 229 tracked files. All 14 required processed-data gates passed again; all 152 staged source-manifest entries passed (43 functional, 10 phenotype, 4 sequencing, 46 shotgun, 34 histology, 15 figure). All nine verification figures rendered and passed output checks. The optional PICRUSt2 reference and BIOM gate passed. The source checkout remained unchanged. The independent terminology/privacy scan inspected 659 text units with zero findings and zero skipped large text units. It is not a visual, binary-secret, rights or history audit.

Environment: Python 3.13.18, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, Matplotlib 3.11.2, h5py 3.16.0, Pillow 13.0.0, scikit-image 0.26.0.

Decision: accept the integrated processed-data release candidate. No raw sequence denoising or inference, shotgun external-tool reruns, original TIFF segmentation, or original shotgun file checks were performed in this validation. Subsequent original TIFF and shotgun authentication and subsequent authentication-stage validation are documented separately. Physical scale calibration and biological mask review remain unverified. No new scientific result or end-to-end reconstruction is claimed.
