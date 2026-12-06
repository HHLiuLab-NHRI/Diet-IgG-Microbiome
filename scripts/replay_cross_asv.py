#!/usr/bin/env python3
"""Exploratory cross-ASV bead-to-total/ORO correlations; 576 stratified permutations."""
import argparse
import csv
import itertools
from pathlib import Path
import numpy as np
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
MICE = ['1HH','2HH','3HH','4HH','5CH','6CH','7CH','8CH']
LEAD = '88062a5d5e57220780d60befb7b73ece1d24a346406d1f07002e954bae9c1214'
FIELDS = ['threshold','asv','min_bead','min_total','mean_bulk_percent','mean_bead_percent','rho50','p50','rho200','p200','q50','q200','q50_joint','q200_joint']

def read_counts(path):
    with path.open(newline='') as f:
        rows=list(csv.reader(f,delimiter='\t'))
    assert rows[0][1:9]==MICE
    return [r[0] for r in rows[1:]],np.array([r[1:9] for r in rows[1:]],dtype=int)

def records(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

def bh(p):
    p=np.asarray(p,float); order=np.argsort(p,kind='stable'); q=np.empty(len(p))
    q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    return q

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=ROOT)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args(); root=args.root
    keys,b=read_counts(root/'data/microbiome/figure3/bead_counts.tsv')
    keys2,t=read_counts(root/'data/microbiome/figure3/paired_total_counts.tsv')
    assert keys==keys2 and len(keys)==379 and len(set(keys))==379
    matched={r['Mouse ID']:r for r in records(root/'data/histology/reference_mouse_matched_50x.csv')}
    old=[r for r in records(root/'data/supplementary/S6_ORO_animal_level.csv') if r['Cohort']=='early']
    bs=b.sum(axis=0); ts=t.sum(axis=0)
    assert np.array_equal(bs,[float(matched[m]['Bead sequencing reads']) for m in MICE])
    assert np.array_equal(ts,[float(matched[m]['Total fecal sequencing reads']) for m in MICE])
    y50=np.array([float(matched[m]['ORO 50x area (%)']) for m in MICE])
    y200=[]
    for y,m in zip(y50,MICE):
        hit=[r for r in old if float(r['ORO 50x exterior-only area (%)'])==y]
        assert len(hit)==1
        assert hit[0]['Treatment']==('HFD-IgG' if m.endswith('HH') else 'chow-IgG')
        y200.append(float(hit[0]['ORO 200x fixed-frame area (%)']))
    perms=np.array([a+c for a in itertools.permutations(range(4)) for c in itertools.permutations(range(4,8))])
    assert len(perms)==576
    def corr(x,y):
        a=rankdata(x); c=rankdata(y); a-=a.mean(); c-=c.mean()
        d=np.linalg.norm(a)*np.linalg.norm(c); assert d>0
        rho=float(a@c/d); vals=c[perms]@a/d
        return rho,float(np.mean(np.abs(vals)>=abs(rho)-1e-12))
    out=[]
    for threshold in (1,5,10):
        part=[]
        for i in np.where((b>=threshold).all(axis=1)&(t>=threshold).all(axis=1))[0]:
            x=np.log2((b[i]/bs)/(t[i]/ts))
            r50,p50=corr(x,y50); r200,p200=corr(x,y200)
            part.append(dict(threshold=threshold,asv=keys[i],min_bead=int(b[i].min()),min_total=int(t[i].min()),mean_bulk_percent=float(100*np.mean(t[i]/ts)),mean_bead_percent=float(100*np.mean(b[i]/bs)),rho50=r50,p50=p50,rho200=r200,p200=p200))
        assert len(part)=={1:23,5:19,10:18}[threshold]
        q50=bh([r['p50'] for r in part]); q200=bh([r['p200'] for r in part]); qjoint=bh([r['p50'] for r in part]+[r['p200'] for r in part])
        for j,r in enumerate(part):
            r.update(q50=q50[j],q200=q200[j],q50_joint=qjoint[j],q200_joint=qjoint[j+len(part)])
        lead=next(r for r in part if r['asv']==LEAD)
        assert abs(lead['rho50']+0.8095238095238095)<1e-12 and abs(lead['p50']-17/576)<1e-12
        assert sum(r['p50']<.05 for r in part)==(4 if threshold==1 else 1)
        assert sum(r['p200']<.05 for r in part)==(2 if threshold==1 else 0)
        assert not any(r['q50_joint']<.05 or r['q200_joint']<.05 for r in part)
        out.extend(part)
    expected=records(root/'data/cross_asv/results.csv')
    assert len(expected)==len(out)
    for a,b in zip(expected,out):
        assert a['asv']==b['asv']
        for k in FIELDS:
            if k!='asv': assert abs(float(a[k])-float(b[k]))<1e-10,(a['asv'],k)
    if args.output:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        with args.output.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=FIELDS);w.writeheader();w.writerows(out)
    print('PASS cross-ASV replay: 23/19/18 eligible ASVs; 576 permutations; all archived numerical results reproduced.')

if __name__=='__main__':main()
