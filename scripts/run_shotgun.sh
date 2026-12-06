#!/usr/bin/env bash
# Run from repository root; immutable inputs and new output directories only.
set -euo pipefail
if [[ $# -lt 3 ]]; then
  echo 'Usage: bash scripts/run_shotgun.sh {assembly|identify|coverage|prodigal|ani|homology|kofam|dbcan} INPUT OUTPUT_DIR [SECOND_INPUT] [THREADS]' >&2; exit 2
fi
stage=$1; input=$2; out=$3; second=${4:-}; threads=${5:-24}
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || exit 2
[[ ! -e "$out" ]] || { echo 'Output must not exist' >&2; exit 1; }
root=$(pwd); cfg=$root/config/shotgun/provenance.json; data=$root/data/shotgun; genome=$root/data/genome
[[ -f "$cfg" ]] || { echo 'Run from repository root after importing data' >&2; exit 1; }
checksha(){ local actual; actual=$(sha256sum "$1" | cut -d' ' -f1); [[ "$actual" == "$2" ]] || { echo "SHA-256 mismatch: $1" >&2; exit 1; }; }
checkmd5(){ local actual; actual=$(md5sum "$1" | cut -d' ' -f1); [[ "$actual" == "$2" ]] || { echo "MD5 mismatch: $1" >&2; exit 1; }; }
value(){ python -c 'import json,sys; d=json.load(open(sys.argv[1])); print(d[sys.argv[2]])' "$cfg" "$1"; }
case "$stage" in
assembly)
  checkmd5 "$input" "$(value original_fasta_gz_md5)"
  [[ $(flye --version) == 2.9.2-b1794 ]] || { echo 'Expected Flye 2.9.2-b1794' >&2; exit 1; }
  mkdir "$out"; gzip -dc "$input" > "$out/reads.fasta"
  flye --pacbio-hifi "$out/reads.fasta" --out-dir "$out/flye" --threads 64
  sha256sum "$out/flye/assembly.fasta" > "$out/assembly.sha256"
  checksha "$out/flye/assembly.fasta" "$(value assembly_sha256)"
  ;;
identify)
  checksha "$input" "$(value assembly_sha256)"; mkdir "$out"
  makeblastdb -in "$input" -dbtype nucl -parse_seqids -out "$out/assembly"
  blastn -task blastn -query "$data/lead_asv.fasta" -db "$out/assembly" -num_threads "$threads" -dust no -evalue 1e-12 -max_target_seqs 500 -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen nident gaps' > "$out/lead_hits.tsv"
  python - "$out/lead_hits.tsv" <<'PY'
import sys
rows=[l.split('\t') for l in open(sys.argv[1])]
hits=[x for x in rows if x[1]=='contig_1503' and int(x[3])==1471 and int(x[14])==1470 and int(x[15])==0]
assert len(hits)==3 and {min(int(x[8]),int(x[9]))-1 for x in hits}=={4261,543733,1463059}
print('PASS: three expected 16S loci')
PY
  ;;
coverage)
  checksha "$input" "$(value assembly_sha256)"; checkmd5 "$second" "$(value submitted_fastq_md5)"
  [[ $(minimap2 --version) == 2.31-r1302 ]] || { echo 'Expected minimap2 2.31-r1302' >&2; exit 1; }
  mkdir "$out"
  minimap2 -ax map-hifi --secondary=no -t "$threads" "$input" "$second" | samtools view -h -F 4 - | awk 'BEGIN{FS=OFS="\t"} /^@/{print;next} $3=="contig_1503"{print}' | samtools sort -@ "$threads" -o "$out/target.bam" -
  samtools index "$out/target.bam"
  samtools depth -aa -q 10 -Q 20 -G SECONDARY,SUPPLEMENTARY,QCFAIL,DUP "$out/target.bam" | awk '$1=="contig_1503"' > "$out/depth.tsv"
  python - "$out/depth.tsv" <<'PY'
import statistics,sys,json
x=[]
for l in open(sys.argv[1]):
 _,i,v=l.split(); assert int(i)==len(x)+1;x.append(int(v))
assert len(x)==2359927
r={'mean_depth':round(statistics.mean(x),4),'median_depth':statistics.median(x),'zero_bases':x.count(0),'bases_under_10x':sum(v<10 for v in x)}
print(json.dumps(r,indent=2));assert r=={'mean_depth':44.743,'median_depth':44,'zero_bases':0,'bases_under_10x':0}
PY
  ;;
prodigal)
  checksha "$input" cdab72867acf0fb15b2e268dfdbf4924baaa9c101ca501ada1dd18496b033b7e; mkdir "$out"
  prodigal -i "$input" -a "$out/proteins.faa" -d "$out/cds.fna" -o "$out/genes.gff" -f gff -p single -q
  checksha "$out/proteins.faa" "$(value original_protein_fasta_sha256)"; checksha "$out/genes.gff" "$(value gff_sha256)"
  ;;
ani)
  # INPUT is chromosome; SECOND_INPUT is an accession-specific genomic FASTA.
  checksha "$input" cdab72867acf0fb15b2e268dfdbf4924baaa9c101ca501ada1dd18496b033b7e
  ref=$(python - "$cfg" "$second" <<'PY'
import hashlib,json,sys
c=json.load(open(sys.argv[1])); h=hashlib.sha256(open(sys.argv[2],'rb').read()).hexdigest(); refs=[k for k,v in c['references'].items() if v['genome_sha256']==h];assert len(refs)==1;print(refs[0])
PY
)
  mkdir "$out"
  fastANI -q "$input" -r "$second" -o "$out/query_to_reference.tsv" --threads "$threads"
  fastANI -q "$second" -r "$input" -o "$out/reference_to_query.tsv" --threads "$threads"
  minimap2 -cx asm5 --secondary=no -t "$threads" "$second" "$input" > "$out/synteny.paf"
  python - "$cfg" "$ref" "$out" <<'PY'
import json,sys,pathlib
for r in json.load(open(sys.argv[1]))['ani'][sys.argv[2]]:
 a=(pathlib.Path(sys.argv[3])/(r['direction']+'.tsv')).read_text().strip().split('\t');assert (float(a[-3]),int(a[-2]),int(a[-1]))==(r['ANI_pct'],r['fragments_matched'],r['fragments_total'])
print('PASS: reciprocal ANI')
PY
  ;;
homology)
  checksha "$input" "$(value original_protein_fasta_sha256)"; mkdir "$out"
  makeblastdb -in "$second" -dbtype prot -out "$out/reference"
  blastp -query "$input" -db "$out/reference" -evalue 1e-8 -max_target_seqs 15 -num_threads "$threads" -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen' -out "$out/blastp.tsv"
  echo 'Reference protein bytes were not independently pinned in the original audit; review homology output before acceptance.'
  ;;
kofam)
  # INPUT = local KOfam profile directory; SECOND_INPUT = organic_acid or alpha_glucan.
  [[ "$second" == organic_acid || "$second" == alpha_glucan ]] || exit 2
  checksha "$genome/hmmer_query_proteins.faa" "$(value hmmer_query_sha256)"
  hmmsearch -h | grep -m1 'HMMER 3.4' >/dev/null
  mkdir "$out"
  python - "$data/${second}_profiles.tsv" "$input" "$genome/hmmer_query_proteins.faa" "$out" "$threads" "$root" "$second" <<'PY'
import csv,hashlib,pathlib,subprocess,sys,importlib.util
manifest,profile,protein,out,threads,root,group=sys.argv[1:];profile=pathlib.Path(profile);out=pathlib.Path(out);root=pathlib.Path(root)
for r in csv.DictReader(open(manifest),delimiter='\t'):
 ko=r['ko'];h=profile/(ko+'.hmm');assert hashlib.sha256(h.read_bytes()).hexdigest()==r['profile_sha256'],ko
 with (out/(ko+'.log')).open('w') as f:subprocess.run(['hmmsearch','--domtblout',str(out/(ko+'.domtblout')),'--noali','-E','1000','--domE','1000','--max','--cpu',threads,str(h),protein],stdout=f,check=True)
spec=importlib.util.spec_from_file_location('replay',root/'scripts/replay_shotgun.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
a=m.screen(out,pathlib.Path(manifest),m.fasta(pathlib.Path(protein)));expected={(r['ko'],r['orf']) for r in m.rows(root/'data/shotgun'/(group+'_threshold_passes.tsv'))};assert {(k,x) for k,v in a.items() for x in v}==expected
print('PASS: threshold-passing ORFs')
PY
  ;;
dbcan)
  checksha "$input" "$(value dbcan_sha256)"; checksha "$data/dbcan_query_proteins.faa" "$(value dbcan_query_sha256)"
  hmmscan -h | grep -m1 'HMMER 3.4' >/dev/null
  mkdir "$out"; cp "$input" "$out/dbCAN.hmm"; hmmpress "$out/dbCAN.hmm"
  hmmscan --domtblout "$out/dbcan.domtblout" --noali -E 10 --domE 10 --cpu "$threads" "$out/dbCAN.hmm" "$data/dbcan_query_proteins.faa" > "$out/dbcan.log"
  python - "$out/dbcan.domtblout" "$data/dbcan_pass_hits.tsv" <<'PY'
import csv,sys
observed=set()
for l in open(sys.argv[1]):
 if not l.strip() or l.startswith('#'):continue
 z=l.split();cov=(int(z[16])-int(z[15])+1)/int(z[2])
 if float(z[12])<=1e-15 and cov>=.35:observed.add((z[3],z[0],int(z[15]),int(z[16]),int(z[17]),int(z[18])))
expected={(r['protein'],r['model'],int(r['model_start']),int(r['model_end']),int(r['protein_start']),int(r['protein_end'])) for r in csv.DictReader(open(sys.argv[2]),delimiter='\t')};assert observed==expected;print('PASS: dbCAN domains')
PY
  ;;
*) echo 'Unknown stage' >&2;exit 2;;
esac
