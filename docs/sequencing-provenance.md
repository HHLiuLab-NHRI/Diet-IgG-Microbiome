# Sequencing source provenance

## ENA run reconciliation

Source: archived ENA read_run report for PRJEB59237 (SHA-256 f6210cf51f6630505876de696a0effb1c91938d4faa762135504690160622bd7; 219 distinct runs). The curated manifest includes 177 relevant runs: 84 MiSeq primary, 33 early total, 48 delayed total, 11 early bead-associated and one pooled donor shotgun (ERR12660948). All 42 NextSeq repertoire runs are excluded. All 165 total microbiome sample identifiers match their original cohort metadata exactly. All 11 bead runs match the paired total run by sample accession, alias and deposited filename/checksum. The 176 16S runs are not 176 independent animals or specimens: 11 bead runs share week-8 specimen accessions with their total counterparts. The six absent primary visits were HFD23, HFD25, HFD43, HFD47, HFD82 and HFD83 (author-reported sequencing failures). Missingness is not assumed random.

The manifest preserves the original submitted and ENA-converted FASTQ paths and their separate MD5s. These compressed-file checksums are not interchangeable. No FASTQ content was downloaded or verified in this migration. Run metadata derive from the archived report rather than a new live ENA query.

## Functional inference

PICRUSt2 2.6.3, Bioconda build pyhdfd78af_2, Python 3.11; SC dual-domain reference. The 19-file database manifest and sanitized original command arguments are included in config/sequencing. These are the accepted modern reanalysis settings, not the original historical PICRUSt2 release. Verify the installed reference files against the recorded sizes and SHA-256s before running. The archived environment lock SHA-256 is recorded, but the full lock and exact input BIOM/FASTA payloads are not yet included in this commit.

## Legacy sequence processing

Early and delayed total-library QZA provenance records QIIME 2 2022.2.0, q2-dada2 2022.2.0, q2-feature-table 2022.2.0, Cutadapt 3.7 and Python 3.8.13. Denoising: denoise_ccs; front/adapter none; max_mismatch 2; indels false; trunc_len 0; trim_left 0; max_ee 2; trunc_q 2; min_len 1000; max_len 1600; pseudo pooling; consensus chimera; min_fold_parent_over_abundance 3.5; 32 threads; n_reads_learn 1000000; hashed IDs true. Filter min_frequency 5, min_samples 1, filter_empty_samples true. These are executed parameters recorded inside the QZA files. The archived Nextflow evidence includes a historical 2022-10-12 invocation of maincp.nf, revision f710bb5565, Nextflow 22.04.5 build 5708. Separate original logs and imported FASTQ provenance are required to confirm the exact pre-import processing for each cohort, especially bead libraries. Do not substitute later test runs for the production run.

The legacy MiSeq raw-to-OTU chain and its tool versions still need run-specific verification. Replaying accepted processed count/sequence artifacts and rerunning raw sequencing are distinct goals. No new sequencing inference or raw-read reconstruction is claimed here. Raw logs, unrelated repertoire metadata, private filesystem paths and historical companion-study materials are excluded from these additions.
