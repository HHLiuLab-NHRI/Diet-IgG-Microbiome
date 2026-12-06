# Shotgun assembly and annotation reproducibility

The input is one pooled BALB/c donor fecal metagenome (four mice, not independent replicates), ENA ERR12660948. The original submitted FASTQ has MD5 cb9cdc36d8fa20492c49717112d77e3a (17,475,631,877 bytes). The historical Flye input was a separately archived FASTA, not that compressed FASTQ; its compressed MD5 is recorded. The 2023 Flye log records 2.9.2-b1794, `flye --pacbio-hifi BALBcHFD.1Cell.hifi.fasta --out-dir flyeOutput --threads 64`, with no `--meta` flag; minimum overlap 6000, 24,513,028,529 input bases, 783 final contigs and 279,543,456 assembled bases. The exact assembly file SHA-256 is in config/shotgun/provenance.json. Do not equate a new assembly with that historical assembly if the digest differs; if the original FASTA is absent, FASTQ-to-FASTA conversion is a reconstruction, not demonstrated byte identity.

## Archived evidence audit

From the repository root, run `python scripts/replay_shotgun.py`. This checks all new source-file digests, direct candidate ASV sequence matches at three loci, chromosome identity and GC content, protein sequence equivalence and original protein digests, all 236 contiguous depth-window records, reciprocal ANI result tables, all 27 targeted HMM search records (21 distinct KO profiles), and 49 dbCAN passing domains across 42 ORFs. The global depth median is retained from the original run; window summaries do not independently reconstruct its per-base distribution. HMMER domain records have private-path-bearing comments removed; numerical rows are retained. No third-party HMM profiles are redistributed. Original archives remain in author custody.

## Workstation rerun

Start with a clean repository and use an isolated environment. Recorded versions: Flye 2.9.2-b1794, minimap2 2.31-r1302, Prodigal 2.6.3, HMMER 3.4. Original executable versions of fastANI, samtools and BLAST+ were not captured by the archived report (which listed paths only); record actual versions and do not call the environment exactly reproduced. Package solver availability has not been verified. Use the historical software builds when recoverable. Each command requires a fresh output directory; never overwrite originals.

```bash
python scripts/fetch_ena_reads.py --cohort shotgun --download
# Verify original lab FASTA archive separately; not provided by ENA.
bash scripts/run_shotgun.sh assembly /path/to/original.hifi.fasta.gz results/shotgun/assembly
bash scripts/run_shotgun.sh identify /path/to/original/assembly.fasta results/shotgun/identify
bash scripts/run_shotgun.sh coverage /path/to/original/assembly.fasta results/shotgun/coverage /path/to/submitted.fastq.gz
bash scripts/run_shotgun.sh prodigal data/genome/contig_1503.fna results/shotgun/prodigal
# Fetch reference genomes/proteins by versioned accession using NCBI Datasets.
# Repeat ANI and homology for GCF_000487995.2 and GCA_900157005.1.
bash scripts/run_shotgun.sh ani data/genome/contig_1503.fna results/shotgun/ani_ref1 /path/to/reference1.fna
bash scripts/run_shotgun.sh homology data/genome/contig_1503.prodigal.faa results/shotgun/homology_ref1 /path/to/reference1.faa
bash scripts/run_shotgun.sh kofam /path/to/kofam/profiles results/shotgun/organic_acid organic_acid
bash scripts/run_shotgun.sh kofam /path/to/kofam/profiles results/shotgun/alpha_glucan alpha_glucan
bash scripts/run_shotgun.sh dbcan /path/to/dbCAN-HMMdb-V14.txt results/shotgun/dbcan
```

Create `results/shotgun` first. Obtain KOfam profiles and ko_list from https://www.genome.jp/ftp/db/kofam/ ; use the recorded historical hashes (current releases may differ). The ko_list gzip hash and per-profile hashes are retained; threshold values are frozen from the original manifests. Obtain dbCAN V14 from the dbCAN distribution; the exact HMM file hash is mandatory. NCBI reference genome SHA-256s are verified before ANI, but reference protein file hashes were not individually recorded; the original downloaded package hashes are retained. Homology rerun is therefore provisional unless original packages are available. The archived competitive coverage workflow maps to the full assembly, not the target alone, with secondary, supplementary, duplicate and QC-failed reads excluded at depth calculation, base quality >=10 and mapping quality >=20.

The archived dbCAN rule uses independent domain E-value <=1e-15 and HMM coverage >=0.35. KOfam uses KO-specific full/domain bit-score cutoffs; one strongest domain per ORF/KO. Organic-acid markers are not counts of complete functional complexes. No confident assignment is not proof of gene absence. The recovered annotations do not establish enzyme activity, expression, flux or IgG-dependent metabolic effects.

The external-tool workflow has been syntax-checked but not rerun for validation. The original FASTQ, full assembly and ordered FASTA/FASTQ sequence equivalence were subsequently authenticated (see historical-flye-input-authentication.md); original compressed FASTA byte identity remains unavailable. Exact reference packages, runtime versions and fresh outputs are required to claim upstream reproduction. Retain generated outputs outside Git; never redistribute third-party databases without confirming terms.
