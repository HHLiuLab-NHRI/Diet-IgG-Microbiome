#!/usr/bin/env python3
"""Audit archived sequence and annotation evidence; does not run external bioinformatics tools."""
import argparse,csv,hashlib,json,math
from pathlib import Path

def need(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
    with p.open() as f: return list(csv.DictReader(f,delimiter='\t'))
def fasta(p):
    out={};key=None
    for line in p.read_text().splitlines():
        if line.startswith('>'):
            key=line[1:].split()[0];need(key not in out,'duplicate FASTA ID');out[key]=''
        elif line.strip():need(key is not None,'FASTA header missing');out[key]+=line.strip()
    return out

def screen(folder,manifest,proteins):
    result={}
    for r in rows(manifest):
        ko=r['ko'];cut=float(r['threshold']);typ=r['score_type'];need(typ in ('full','domain'),'score type');best={}
        for ln in (folder/(ko+'.domtblout')).read_text().splitlines():
            if not ln.strip() or ln.startswith('#'):continue
            a=ln.split();need(a[3]==ko and a[0] in proteins and int(a[2])==len(proteins[a[0]]),'invalid HMMER axes')
            dom=float(a[13]);rank=(dom,(int(a[16])-int(a[15])+1)/int(a[5]),-float(a[12]));score=float(a[7]) if typ=='full' else dom
            if a[0] not in best or rank>best[a[0]][0]:best[a[0]]=(rank,score)
        passed={k for k,v in best.items() if v[1]>=cut};need(len(best)==int(r['reported_orfs']),'reported count '+ko);need(len(passed)==int(r.get('passing_orfs',r.get('accepted_orfs'))),'pass count '+ko);result[ko]=passed
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--out',type=Path);a=p.parse_args();root=a.root;d=root/'data/shotgun';g=root/'data/genome';c=json.loads((root/'config/shotgun/provenance.json').read_text())
    for r in rows(root/'docs/shotgun-source-manifest.tsv'):
        q=root/r['path'];need(q.stat().st_size==int(r['bytes']) and sha(q)==r['sha256'],'digest '+r['path'])
    seq=fasta(g/'contig_1503.fna')[c['target']];need(len(seq)==2359927 and hashlib.sha256(seq.encode()).hexdigest()==c['chromosome']['sha256_sequence'],'chromosome identity');need(abs(100*(seq.count('G')+seq.count('C'))/len(seq)-31.12762)<1e-5,'GC')
    lead=fasta(d/'lead_asv.fasta')['lead_ASV'];rc=str.maketrans('ACGT','TGCA');hits=[r for r in rows(d/'lead_asv_assembly_hits.tsv') if r['sseqid']==c['target'] and int(r['nident'])==1470 and int(r['length'])==1471 and float(r['qcov_pct'])==100];need(len(hits)==3,'lead hits')
    for r in hits:
        sub=seq[int(r['sstart_0']):int(r['send_0'])];sub=sub.translate(rc)[::-1] if r['strand']=='-' else sub;need(len(sub)==len(lead) and sum(x==y for x,y in zip(sub,lead))==1470,'direct locus alignment mismatch')
    prot=fasta(g/'contig_1503.prodigal.faa');hmm=fasta(g/'hmmer_query_proteins.faa');dbp=fasta(d/'dbcan_query_proteins.faa');need(len(prot)==len(hmm)==len(dbp)==2158 and {k:v.rstrip('*') for k,v in prot.items()}==hmm and {k:v.rstrip('*') for k,v in dbp.items()}==hmm,'proteome mismatch')
    need(sha(g/'contig_1503.prodigal.faa')==c['original_protein_fasta_sha256'] and sha(g/'hmmer_query_proteins.faa')==c['hmmer_query_sha256'] and sha(d/'dbcan_query_proteins.faa')==c['dbcan_query_sha256'],'protein hashes')
    rr=rows(g/'depth_10kb_windows.tsv');prev=0;weighted=0
    for r in rr:
        l=int(r['start_1']);u=int(r['end_1']);need(l==prev+1 and u>=l and float(r['zero_frac'])==0 and int(r['bases_under_10x'])==0,'depth window');prev=u;weighted+=(u-l+1)*float(r['mean_depth'])
    need(prev==len(seq) and abs(weighted/len(seq)-c['depth']['mean_depth'])<.0001,'weighted coverage mean')
    for ref,expected in c['ani'].items():
        for z in expected:
            q=g/(ref+'_'+z['direction']+'.tsv');parts=q.read_text().strip().split('\t');need(float(parts[-3])==z['ANI_pct'] and int(parts[-2])==z['fragments_matched'] and int(parts[-1])==z['fragments_total'],'ANI reference')
    e=screen(d/'organic_acid',d/'organic_acid_profiles.tsv',hmm);f=screen(d/'alpha_glucan',d/'alpha_glucan_profiles.tsv',hmm)
    for name,x in [('organic_acid',e),('alpha_glucan',f)]:
        expected={(r['ko'],r['orf']) for r in rows(d/(name+'_threshold_passes.tsv'))};need({(ko,k) for ko,v in x.items() for k in v}==expected,'threshold-passing ORFs '+name)
    for ko in set(e)&set(f):need(e[ko]==f[ko],'continuity '+ko)
    db=set()
    for line in (d/'dbcan.domtblout').read_text().splitlines():
        if not line or line.startswith('#'):continue
        z=line.split();need(z[3] in dbp,'dbCAN ORF');cov=(int(z[16])-int(z[15])+1)/int(z[2]);
        if float(z[12])<=1e-15 and cov>=.35:db.add((z[3],z[0],int(z[15]),int(z[16]),int(z[17]),int(z[18])))
    expected={(r['protein'],r['model'],int(r['model_start']),int(r['model_end']),int(r['protein_start']),int(r['protein_end'])) for r in rows(d/'dbcan_pass_hits.tsv')};need(db==expected,'dbCAN passing domains')
    r={'status':'PASS_ARCHIVED_EVIDENCE','chromosome_bp':len(seq),'lead_loci':len(hits),'ORFs':len(prot),'depth_windows':len(rr),'weighted_mean_depth':weighted/len(seq),'organic_acid_profiles':len(e),'alpha_glucan_profiles':len(f),'unique_profiles':len(set(e)|set(f)),'organic_acid_passing_assignments':sum(map(len,e.values())),'alpha_glucan_passing_assignments':sum(map(len,f.values())),'dbcan_domains':len(db),'dbcan_orfs':len({x[0] for x in db})}
    print(json.dumps(r,indent=2));
    if a.out:a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2)+'\n')
if __name__=='__main__':main()
