# Processed sequencing input recovery and functional-inference rerun

The primary count, sequence and metadata files were extracted byte-for-byte from the validated input export; unrelated datasets and legacy results are excluded. The count matrix is 1,096 × 84, with 5,893,352 reads from 30 mice. Its FASTA SHA-256 equals the accepted PICRUSt2 primary FASTA hash. The archived filtered QIIME 2 count artifacts contain 317 × 33 and 290 × 48 features/samples, with 542,875 and 789,080 reads respectively. The three datasets have a combined 7,225,307 reads. The early and delayed original QZA tables and representative sequences are already in the repository; their source Git blob identities were preserved.

`docs/sequencing-source-manifest.tsv` records the four newly staged input files. `scripts/prepare_picrust2_inputs.py` validates counts, exact sample identities, sequence identities, accepted FASTA digest, and optional installed reference database checksums. It can create fresh BIOM files in a PICRUSt2 environment; HDF5 metadata can change binary hashes even when the count matrix and axes agree. Do not call regenerated BIOM files byte-identical to the historical ones. A mismatching FASTA digest stops the script; investigate feature ordering rather than silently choosing a different sequence set.

## Running the input gate

From the repository root, after importing the staging package:

    mamba create -n diet-igg-picrust2-sc -c conda-forge -c bioconda --strict-channel-priority python=3.11 picrust2=2.6.3=pyhdfd78af_2
    mamba activate diet-igg-picrust2-sc
    REF=$(python -c 'import pathlib,picrust2; print(pathlib.Path(picrust2.__file__).parent / "default_files")')
    python scripts/prepare_picrust2_inputs.py --reference-dir "$REF" --write-biom

Use the command arguments recorded in `config/sequencing/picrust2_execution.json`, replacing the input, output and reference placeholders with local paths. The pipeline can be computationally expensive; run on the laboratory workstation, separately for each cohort. Retain the actual environment lock, output checksums and QC; compare native retained ASV/OTU identities, copy-number normalization, EC/KO predictions and pathway profiles with the accepted processed outputs before claiming upstream reproducibility. Exact legacy MiSeq commands/versions and bead-library pre-import provenance are not fully established.

## Validation scope

Locally checked: primary count shape, exact metadata/FASTA identifier sets, nonnegative integer counts, all four staged file digests, accepted primary FASTA digest, original early and delayed QZA table SHA-256, ZIP integrity, dimensions and read totals. The complete three-cohort processed-input check and reference/BIOM gate subsequently passed on the workstation. The processed-input check also passed hosted CI. Fresh PICRUSt2 inference and raw FASTQ processing were not performed for validation.
