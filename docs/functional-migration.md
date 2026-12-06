# Functional prediction and chromosome source-data migration

Scope: Figure 4 and Supplementary Figures S1–S2, as included in the historical IgG-transfer reference analysis. This is a processed-input statistical replay and an archived annotation-output audit. It is not an independent rerun of genome assembly, gene prediction, HMM searches or PICRUSt2.

Run from the repository root:

    python scripts/replay_functional.py

The script verifies every staged input against `docs/functional-source-manifest.tsv`, reconstructs sample-level community, lead-ASV and other-ASV contributions from normalized ASV tables and positive predicted carrier records, checks all archived contribution values and the delayed-cohort means, and independently calculates exact paired tests and Holm correction for both complete families. Native EC community counts are also reconciled to the archived EC panel. Source archives are identified by byte count and SHA-256 in `docs/functional-source-archives.tsv`. The original archives are not required for routine replay. Some original HMMER and fastANI outputs were sanitized to remove comments containing local paths, or to reduce paths to basenames; the manifest identifies transformations. HMM profile files and database payloads are not redistributed pending licensing review.

## Validation

- Figure 4: six KO and two native EC comparisons, 12 paired mice, all 4,096 sign assignments; all eight raw and adjusted P values match the final supplementary methods. GH57 branching and transfer each have one positive retained carrier in both cohorts, with identical lead trajectories. Selected KO sums, maxima and presence are reconciled with the carrier table and native EC predictions are kept separate.
- Supplementary Figure S2: six original organic-acid indicators (L-LDH, D-LDH, PTA–ACK, PFL–ACT, FRD, PTB–BUK). All six exact sign-flip and sign-test P values and both Holm families are computed. PTA–ACK: raw P=0.0029296875, adjusted P=0.0146484375; FRD: raw P=0.08056640625, adjusted P=0.1611328125. PTA–ACK uses the within-ASV minimum of the two EC marker predictions before abundance weighting. No claim of measured activity or flux.
- Figure 4A: all eight KOfam profiles independently thresholded from archived HMMER domain tables and compared to the processed hit tables, yielding five threshold-passing ORFs; four positive KO counts and two alternative KO zeros are independently checked against the retained carrier records. The two other ASV-predicted zero counts (K00975/K02438) are recorded in the comparison table, but their original native prediction columns are not included in this stage. Zero confident genomic assignments do not establish biological absence.
- Supplementary Figure S1: recovered chromosome sequence (2,359,927 bp), 2,158 predicted proteins, and seven-ORF locus spanning 1,172,095–1,183,668 bp verified against archived coordinate and dbCAN evidence; GH57_5, GH57_1 and GH57_2 assignments checked against passing-hit records. The raw dbCAN domain table is provided, but dbCAN HMM search and threshold selection are not independently repeated.

## Remaining limitations

No raw HiFi assembly/read-mapping or reference-based ANI rerun was performed. The ANI and coverage outputs are included as archived evidence, not independently generated results. The normalized PICRUSt2 ASV tables and sparse positive-carrier data reconstruct the selected marker contributions, not the full native prediction matrices or upstream hidden-state inference. The eight-target HMMER query protein file and archived score tables allow auditing cutoff decisions but not fresh HMM searches without the external reference profiles. Upstream commands, database snapshots, full 16S-match and read-mapping evidence, licensing, and complete figure plotting remain to be reconciled. No unrelated intervention materials are intentionally included.
