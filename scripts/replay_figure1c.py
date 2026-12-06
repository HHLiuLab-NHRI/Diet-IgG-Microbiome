#!/usr/bin/env python3
"""Replay the 379-pathway Fig. 1C analysis from the accepted processed input profiles."""
import argparse, hashlib, json, os
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT=Path(__file__).resolve().parents[1]
B=9999
SEED=20261119
ZERO=1e-12
HASHES={'primary_metadata.tsv':'cf46b1f487d61c8200293f49725cf742e2cad5f0639a036640eec372c945350d','primary_pathway_relative.tsv':'ead3b61fa7dd254e4ed61476157c9c0e166d76ccae2f6c91a34fa2c32f69c20a'}
EXPECTED=np.array([[.73513996309819918,.52317465431883436,.77034023122076034],[.25030102209284671,.021719665676369335,.483814232917193],[-.48483894100535246,-.62323842268648311,-.25130133641067703]])

def replay(data):
    for name,digest in HASHES.items():
        assert hashlib.sha256((data/name).read_bytes()).hexdigest()==digest, name
    m=pd.read_csv(data/'primary_metadata.tsv',sep='\t',dtype=str).set_index('Sample')
    x=pd.read_csv(data/'primary_pathway_relative.tsv',sep='\t',dtype=str,keep_default_na=False).set_index('pathway').apply(pd.to_numeric,errors='raise')
    assert m.index.is_unique and x.index.is_unique and x.shape==(379,84) and set(x.columns)==set(m.index)
    x=x.loc[:,m.index]; assert np.isfinite(x.to_numpy()).all() and (x>=0).all().all()
    np.testing.assert_allclose(x.sum(0),1,atol=1e-12,rtol=1e-12)
    mice=m.drop_duplicates('MouseID').set_index('MouseID').sort_index()
    assert len(mice)==30 and not m.duplicated(['MouseID','Weeks']).any()
    for col in ['Strain','Diet','Sex']: assert m[col].eq(m.MouseID.map(mice[col])).all()
    rng=np.random.default_rng(SEED); w=np.zeros((B+1,len(mice)),dtype=np.int16);w[0]=1
    for _,g in mice.groupby(['Strain','Diet','Sex'],sort=True):
        idx=mice.index.get_indexer(g.index);n=len(idx)
        w[1:,idx]=rng.multinomial(n,np.full(n,1/n),size=B)
    y=np.sqrt(x.T.to_numpy(float));effects={}
    for strain in ['BALB/c','NSG']:
        for week in ['4','20']:
            sub=(m.Strain.eq(strain)&m.Weeks.eq(week)).to_numpy()
            ww=w[:,mice.index.get_indexer(m.MouseID)]*sub
            coeff=np.zeros(ww.shape,float);den=np.zeros(len(w));sex_present=np.ones(len(w),bool)
            for sex in ['Female','Male']:
                ix=m.Sex.eq(sex).to_numpy();h=ix&m.Diet.eq('High fat').to_numpy();c=ix&m.Diet.eq('Normal').to_numpy()
                nh=ww[:,h].sum(1);nc=ww[:,c].sum(1);total=nh+nc;sex_present&=total>0
                den+=np.divide(nh*nc,total,out=np.zeros(len(w)),where=total>0)
                coeff[:,h]=ww[:,h]*np.divide(nc,total,out=np.zeros(len(w)),where=total>0)[:,None]
                coeff[:,c]=-ww[:,c]*np.divide(nh,total,out=np.zeros(len(w)),where=total>0)[:,None]
            valid=(den>0)&sex_present;assert valid.all();coeff[valid]/=den[valid,None]
            q=m.loc[sub];X=np.column_stack([np.ones(len(q)),q.Diet.eq('High fat'),q.Sex.eq('Male')]).astype(float)
            assert np.linalg.matrix_rank(X)==3
            np.testing.assert_allclose(coeff[0,sub],np.linalg.pinv(X)[1],atol=1e-12,rtol=1e-12)
            effects[strain,week]=coeff@y
    def rho(a,b):
        result=np.empty(len(a))
        for start in range(0,len(a),512):
            aa=a[start:start+512].copy();bb=b[start:start+512].copy()
            aa[np.abs(aa)<=ZERO]=0;bb[np.abs(bb)<=ZERO]=0
            u=rankdata(aa,axis=1);v=rankdata(bb,axis=1)
            u-=u.mean(1,keepdims=True);v-=v.mean(1,keepdims=True)
            result[start:start+len(u)]=np.clip((u*v).sum(1)/np.sqrt((u*u).sum(1)*(v*v).sum(1)),-1,1)
        assert np.isfinite(result).all();return result
    r4,r20=[rho(effects['NSG',week],effects['BALB/c',week]) for week in ['4','20']]
    r=np.column_stack([r4,r20,r20-r4]);summary=np.column_stack([r[0],np.quantile(r[1:],.025,axis=0),np.quantile(r[1:],.975,axis=0)])
    np.testing.assert_allclose(summary,EXPECTED,rtol=0,atol=2e-6)
    return mice,w,r,summary

def main():
    p=argparse.ArgumentParser();p.add_argument('--data',type=Path,default=ROOT/'data/microbiome/figure1');p.add_argument('--out',type=Path,default=ROOT/'results/figure1c');p.add_argument('--audit-archive',type=Path,help='Optional extracted original 05C archive for draw-by-draw audit');a=p.parse_args()
    mice,w,r,s=replay(a.data)
    if a.audit_archive:
        old=pd.read_csv(a.audit_archive/'mouse_bootstrap_counts.tsv.gz',sep='\t',index_col=0)
        assert list(old.columns)==list(mice.index)
        np.testing.assert_array_equal(w[1:],old.to_numpy())
        b=pd.read_csv(a.audit_archive/'SC_native_bootstrap_metrics.tsv.gz',sep='\t')
        cols=['SC_native|NSG_vs_BALBc|W4|all_matched|rho','SC_native|NSG_vs_BALBc|W20|all_matched|rho','SC_native|W20_minus_W4|all_matched|rho']
        np.testing.assert_allclose(r[1:],b[cols],rtol=0,atol=1e-5)
    a.out.mkdir(parents=True,exist_ok=True)
    names=['W4','W20','W20_minus_W4']
    pd.DataFrame(s,index=pd.Index(names,name='contrast'),columns=['estimate','CI95_low','CI95_high']).to_csv(a.out/'concordance.tsv',sep='\t')
    pd.DataFrame(r[1:],index=pd.RangeIndex(1,B+1,name='draw'),columns=names).to_csv(a.out/'bootstrap_rho.tsv.gz',sep='\t',compression={'method':'gzip','mtime':0})
    pd.DataFrame(w[1:],columns=mice.index,index=pd.RangeIndex(1,B+1,name='draw')).to_csv(a.out/'mouse_bootstrap_counts.tsv.gz',sep='\t',compression={'method':'gzip','mtime':0})
    print('PASS: Figure 1C all 9,999 bootstrap draws; archive audit:',bool(a.audit_archive));print(s)
if __name__=='__main__':main()
