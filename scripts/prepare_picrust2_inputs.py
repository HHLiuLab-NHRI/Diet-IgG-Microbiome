#!/usr/bin/env python3
"""Validate accepted processed feature/sequence inputs; optionally generate BIOM inputs."""
import argparse, csv, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
from scipy.sparse import csr_matrix

EXPECTED = {'primary': (1096,84,5893352), 'early': (317,33,542875), 'late': (290,48,789080)}
QZA_SHA = {'early':'902a574ab23f780439410e7a4e7a3dc14d824cc386a4eb35f3ff6fd00962b19e', 'late':'74d8faa283325fe7297e8afc854ffbf9f4c9cdd0793ed247279bdad01334c4f9'}
FASTA_SHA = {'primary':'a4fb00135d9588ac5159ae659189c41ceb9af3095a9018bb2fa2a79cc87e95bf','early':'8ac9880812aa509dd4c2a1583a067b2862f415d6b34e891ca80b9418ab5adcaa'}
# The delayed input's accepted SHA-256 is loaded from the committed execution record.
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def read_fasta(path):
    seq={}; key=None
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            key=line[1:].strip();require(bool(key) and key not in seq,'Duplicate/empty FASTA ID');seq[key]=''
        elif line.strip():
            require(key is not None,'FASTA sequence before header');seq[key]+=line.strip().upper()
    require(all(seq.values()),'Empty FASTA sequence');return seq
def qza_table(path,cohort):
    require(sha(path)==QZA_SHA[cohort],'Original QZA checksum mismatch')
    with zipfile.ZipFile(path) as z:
        require(z.testzip() is None,'QZA CRC failure')
        files=[n for n in z.namelist() if n.endswith('/data/feature-table.biom')];require(len(files)==1,'Unexpected QZA BIOM payload')
        with h5py.File(io.BytesIO(z.read(files[0])),'r') as h:
            ids=[x.decode() for x in h['observation/ids'][:]];samples=[x.decode() for x in h['sample/ids'][:]];g=h['observation/matrix'];a=csr_matrix((g['data'][:],g['indices'][:],g['indptr'][:]),shape=tuple(h.attrs['shape'])).toarray()
    return pd.DataFrame(a,index=ids,columns=samples)
def check_manifest(root):
    with (root/'docs/sequencing-source-manifest.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            p=root/r['path'];require(p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],'Input mismatch: '+r['path'])
def check_references(root,ref):
    cfg=json.loads((root/'config/sequencing/picrust2_reference_manifest.json').read_text());
    for n,r in cfg['files'].items():
        p=ref/n;require(p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],'Reference mismatch '+n)
    print('PASS',len(cfg['files']),'reference files')
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--cohort',choices=['primary','early','late','all'],default='all');p.add_argument('--out',type=Path,default=Path('results/picrust2_inputs'));p.add_argument('--reference-dir',type=Path);p.add_argument('--write-biom',action='store_true');a=p.parse_args();root=a.root.resolve();d=root/'data/sequencing/processed';check_manifest(root)
    if a.reference_dir:check_references(root,a.reference_dir)
    execution=root/'config/sequencing/picrust2_execution.json';accepted=json.loads(execution.read_text())['cohorts'] if execution.exists() else {}
    for name in EXPECTED if a.cohort=='all' else [a.cohort]:
        base=d/name;seq=read_fasta(base/'representative_sequences.fasta')
        if name=='primary':
            counts=pd.read_csv(base/'counts.tsv',sep='\t',index_col=0);meta=pd.read_csv(base/'metadata.tsv',sep='\t');samples=meta.Sample.tolist()
        else:
            counts=qza_table(base/'filtered_table.qza',name);meta=pd.read_csv(d/'scid_metadata.tsv',sep='\t');samples=meta.loc[meta.Timing.eq('Early' if name=='early' else 'Late'),'sample_name'].tolist()
        require(counts.index.is_unique and counts.columns.is_unique and len(samples)==len(set(samples)),'Duplicate axis');require(set(counts.index)==set(seq) and set(counts.columns)==set(samples),'Sequence/sample identity mismatch '+name)
        counts=counts.loc[:,samples];v=counts.to_numpy(float);require(np.isfinite(v).all() and (v>=0).all() and np.equal(v,np.floor(v)).all(),'Invalid counts');require((*v.shape,int(v.sum()))==EXPECTED[name],'Shape or depth mismatch '+name)
        if name!='primary':require(all(hashlib.md5(s.encode()).hexdigest()==i for i,s in seq.items()),'Hashed ASV sequence mismatch')
        fasta=''.join(f'>{i}\n{seq[i]}\n' for i in counts.index);digest=hashlib.sha256(fasta.encode()).hexdigest();expected=accepted.get(name,{}).get('accepted_input',{}).get('fasta_sha256',FASTA_SHA.get(name));require(expected is not None,'Missing accepted FASTA digest')
        require(digest==expected,'Ordered FASTA does not match original PICRUSt2 input; investigate ordering, do not run inference '+name)
        print('PASS',name,v.shape,int(v.sum()),'FASTA SHA-256',digest)
        if a.write_biom:
            from biom import Table,load_table
            from biom.util import biom_open
            a.out.mkdir(parents=True,exist_ok=True);bp=a.out/(name+'.biom');fp=a.out/(name+'.fasta');require(not bp.exists() and not fp.exists(),'Refuse to overwrite outputs')
            with biom_open(str(bp),'w') as h:Table(v,list(counts.index),samples,type='OTU table').to_hdf5(h,'Diet-IgG-Microbiome')
            back=load_table(str(bp));require(list(back.ids(axis='observation'))==list(counts.index) and list(back.ids(axis='sample'))==samples and np.array_equal(back.matrix_data.toarray(),v),'BIOM roundtrip mismatch');fp.write_text(fasta);print('New BIOM SHA-256',sha(bp),'(binary metadata may differ from historical file)')
if __name__=='__main__':main()
