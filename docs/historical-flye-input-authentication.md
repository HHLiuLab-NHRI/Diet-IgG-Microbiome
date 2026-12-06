# Historical Flye input authentication

Author-side EPYC verification, 2026-11-27. The surviving historical uncompressed input is BALBcHFD.1Cell.hifi.fasta (24,603,928,383 bytes). The September 7, 2023 Flye log and contemporary README identify this basename as the actual input to Flye 2.9.2-b1794 (Python 3.10.12), using --pacbio-hifi and 64 threads without --meta. The logged minimum overlap is 6000 bp; read N50/N90 are 11,309/6,156 bp.

The author supplied the following command results:

| Check | Observed value |
|---|---|
| Uncompressed FASTA SHA-256 | 462f72f1ccdded6cb31df07c22f82e4d9b7e189ff0877ef333f80ee478b54f1e |
| FASTA sequence count | 2,431,976 |
| FASTA total bases | 24,513,028,529 |
| Historical Flye total read length | 24,513,028,529 |
| FASTA ordered sequence-stream SHA-256 | dd405cc1b15b028a9c8617ad3043c46fe7fe6deaf61a72dcf02a2355a8cb6494 |
| Submitted FASTQ ordered sequence-stream SHA-256 | dd405cc1b15b028a9c8617ad3043c46fe7fe6deaf61a72dcf02a2355a8cb6494 |

Reproduction commands, from the original input directory:

```bash
set -o pipefail
sha256sum BALBcHFD.1Cell.hifi.fasta
awk '/^>/ {n++; next} {bp += length($0)} END {printf "Sequences: %d\nTotal bases: %.0f\n", n, bp}' BALBcHFD.1Cell.hifi.fasta
seqkit seq -s -w 0 BALBcHFD.1Cell.hifi.fasta | sha256sum
seqkit seq -s -w 0 BALBcHFD.1Cell.hifi.fastq.gz | sha256sum
```

The ordered sequence-stream digest agreement supports nucleotide-sequence equivalence, including order and read boundaries, under the stated sequence-only serialization. It does not compare read identifiers, qualities or compressed bytes. The uncompressed digest is newly measured, not a comparison to an archived uncompressed digest. The historical compressed FASTA MD5 remains recorded but the compressed archive was not located. No recompression was attempted. The original FASTQ historical MD5 and assembly SHA-256 comparisons await the expanded workstation validation report. The historical log and README, exact base-count match, and ordered sequence equivalence together establish strong provenance of the surviving Flye input, conditional on authenticating the FASTQ against the historical checksum. No fresh assembly or upstream inference was performed. The SeqKit version was not reported. Original files and private paths are not redistributed.

This supplemental record does not modify the frozen source manifests or analytical inputs.

## Expanded workstation validation

The author-supplied report dated 2026-11-27T10:31:11.212195+00:00 for base commit 2e0703ad8c1ec9f12cf8f411a26ce5ee14feaacd confirmed the historical submitted FASTQ MD5 cb9cdc36d8fa20492c49717112d77e3a (17,475,631,877 bytes) and historical assembly SHA-256 309dec1cbb76193934cd57a407964636b9129facaf0ddabd3300c8138d82ec99 (284,212,602 bytes). Both match the archived values exactly. Together with the earlier ordered sequence-stream comparison and historical execution records, these checks support acceptance of the shotgun input and assembly provenance for the processed-data release scope. The compressed historical FASTA archive remains unverified, and external assembly, mapping and annotation tools were not rerun. No claim of byte identity of the original compressed FASTA is made.

All 14 required processed-data gates, PICRUSt2 reference/BIOM verification and terminology scan passed again. The optional original TIFF segmentation gate failed (exit code 1); the error log has not yet been reviewed and no pixel-level reproduction is claimed. Publication clearance remains pending. No analytical inputs or frozen source manifests are altered by this record.
