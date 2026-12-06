#!/usr/bin/env python3
"""Reproduce final Fig. 1A/B model-level and Fig. 3 processed-count statistics.
Figure 1C is handled by replay_figure1c.py. Raw-read reconstruction is not included.
"""
import itertools, json, os
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
import pandas as pd
from scipy import stats

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data'/'microbiome'
NATIVE=['taxonomic','SC_functional']
def need(ok,msg):
    if not ok: raise ValueError(msg)
def asfloat(x): return np.asarray(x,float)
def close(a,b,atol=1e-9):
    np.testing.assert_allclose(a,b,rtol=0,atol=atol)
def read(p,index_col=None):
    return pd.read_csv(p,sep='\t',index_col=index_col)
def holm(p):
    p=np.asarray(p,float); i=np.argsort(p); q=np.empty_like(p)
    q[i]=np.minimum(1,np.maximum.accumulate(p[i]*np.arange(len(p),0,-1)))
    return q
def bh(p):
    p=np.asarray(p,float); i=np.argsort(p); q=np.empty_like(p)
    q[i]=np.minimum(1,np.minimum.accumulate((p[i]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    return q
# Original 05F wild_trace function, unchanged; helper names maintained.
def wild_trace(Y,X,signs):
    """HC3 trace studentization; restricted HC2 wild residual bootstrap.
    Compress by SVD only (all singular dimensions retained).
    Wild weights are shared across the features of each mouse.
    """
    X=asfloat(X);Y=asfloat(Y);signs=asfloat(signs);n,p=X.shape
    Z=X[:,[0,1,2,4]]
    need(n>p and np.linalg.matrix_rank(X)==p and np.linalg.matrix_rank(Z)==p-1,'Invalid multivariate design')
    u,s,_=np.linalg.svd(Y,full_matrices=False);Y=u*s
    P=np.linalg.pinv(X);Q=np.linalg.pinv(Z);M=np.eye(n)-X@P
    h=np.diag(X@P);h0=np.diag(Z@Q)
    need(np.max(h)<1-1e-10 and np.max(h0)<1-1e-10,'Unit leverage')
    a=P[3];weight=(a/(1-h))**2
    fit=Z@(Q@Y);resid=(Y-fit)/np.sqrt(1-h0[:,None])
    def stat(y):
        beta=a@y;E=M@y
        num=float(beta@beta);den=float(weight@np.sum(E**2,axis=1))
        return num,den
    num,den=stat(Y)
    base={'interaction_norm':float(np.sqrt(num)),'HC3_covariance_trace':den,
          'n_mice':n,'max_full_leverage':float(h.max()),'max_reduced_leverage':float(h0.max())}
    if den<=0:return {**base,'status':'UNTESTABLE_VARIANCE','statistic':None,'p_wild':None,'valid_draws':0,'invalid_draws':len(signs),'exceedances':0}
    obs=num/den;vals=[];valid=0
    for j in range(0,len(signs),128):
        z=fit[None,:,:]+signs[j:j+128,:,None]*resid[None,:,:]
        beta=np.einsum('i,kij->kj',a,z)
        er=np.einsum('ij,kjl->kil',M,z)
        nums=np.sum(beta**2,axis=1);dens=np.einsum('i,ki->k',weight,np.sum(er**2,axis=2))
        ok=np.isfinite(nums)&np.isfinite(dens)&(dens>0)
        vals.extend((nums[ok]/dens[ok]).tolist());valid+=int(ok.sum())
    # No redraw: invalid draws invalidate the nominal Monte Carlo test.
    exceed=int(np.sum(np.asarray(vals)>=obs-1e-12*max(1.,obs)))
    return {**base,'status':'OK' if valid==len(signs) else 'REVIEW_INVALID_WILD_DRAWS',
            'statistic':float(obs),'p_wild':float((exceed+1)/(len(signs)+1)) if valid==len(signs) else None,
            'valid_draws':valid,'invalid_draws':len(signs)-valid,'exceedances':exceed}

def factorial(m):
    s=m.Strain.eq('NSG').to_numpy(float); d=m.Diet.eq('High fat').to_numpy(float)
    return np.column_stack([np.ones(len(m)),s,d,s*d,m.Sex.eq('Male').to_numpy(float)])
def scalar_hc3(y,X):
    P=np.linalg.pinv(X); b=P@y; e=y-X@b; h=np.diag(X@P); v=(P*(e/(1-h))**2)@P.T
    se=np.sqrt(v[3,3]); df=len(y)-X.shape[1]; p=2*stats.t.sf(abs(b[3]/se),df); delta=stats.t.ppf(.975,df)*se
    return dict(estimate=float(b[3]),SE=float(se),p=float(p),CI95_low=float(b[3]-delta),CI95_high=float(b[3]+delta))
def fig1():
    d=D/'figure1'; m=read(d/'community_pair_metadata.tsv').set_index('MouseID')
    assert len(m)==28 and m.index.is_unique
    X=factorial(m); Z=X[:,[0,1,2,4]]
    sign=read(d/'wild_mouse_signs.tsv.gz').loc[:,m.index].to_numpy()
    assert sign.shape==(9999,28) and set(np.unique(sign))=={-1,1}
    rw=read(d/'reference_wild.tsv').set_index('matrix'); rs=read(d/'reference_scalar.tsv').set_index('matrix')
    drift=read(d/'paired_bray_curtis.tsv'); out={}
    for k,nf in zip(NATIVE,[1096,379]):
        Y=read(d/f'{k}_change_vectors.tsv',0).loc[m.index].to_numpy()
        assert Y.shape==(28,nf)
        sse=np.sum((Y-X@np.linalg.pinv(X)@Y)**2); ss0=np.sum((Y-Z@np.linalg.pinv(Z)@Y)**2)
        r2=(ss0-sse)/ss0
        w=wild_trace(Y,X,sign); close(r2,rw.loc[k,'original_partial_R2']); close(w['p_wild'],rw.loc[k,'p_wild']); assert w['status']=='OK'
        y=drift.loc[drift.matrix.eq(k)].set_index('MouseID').loc[m.index,'bray_curtis'].to_numpy()
        s=scalar_hc3(y,X)
        for col in s: close(s[col],rs.loc[k,col])
        out[k]={'partial_R2':float(r2),'wild':w,'scalar':s}
    for k,p1,p2 in zip(NATIVE,holm([out[k]['wild']['p_wild'] for k in NATIVE]),holm([out[k]['scalar']['p'] for k in NATIVE])):
        close(p1,rw.loc[k,'Holm_two_native_wild']); close(p2,rs.loc[k,'p_Holm_primary'])
        out[k]['wild_p_holm']=float(p1); out[k]['scalar_p_holm']=float(p2)
    close([out[k]['wild_p_holm'] for k in NATIVE],[.0002,.0032])
    return out

def exact_mean(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float); z=np.r_[a,b]; v=a.mean()-b.mean()
    ix=list(itertools.combinations(range(len(z)),len(a))); ext=0
    for i in ix:
        mask=np.zeros(len(z),bool); mask[list(i)]=True
        ext+=abs(z[mask].mean()-z[~mask].mean())>=abs(v)-1e-12
    return float(ext/len(ix))
def fig3():
    d=D/'figure3'; B,T,E,L=[read(d/f'{n}.tsv',0) for n in ['bead_counts','paired_total_counts','early_counts','late_counts']]
    assert B.index.equals(T.index) and B.columns.equals(T.columns)
    for x in (B,T,E,L): assert (x.to_numpy()>=0).all() and np.equal(x.to_numpy(),x.to_numpy().astype(int)).all()
    K=len(B); assert B.shape==T.shape==(379,11) and E.shape==(317,33) and L.shape==(290,48)
    assert B.index.is_unique and E.index.is_unique and L.index.is_unique
    assert set(B.index)==set(E.index)|set(B.index[B.sum(1)>0])
    np.testing.assert_array_equal(T.to_numpy(),E.reindex(B.index,fill_value=0)[[m+'8w' for m in B]].to_numpy())
    h=read(d/'candidate.tsv').iloc[0].sequence_sha256
    lr=np.log2(B.add(.5).div(B.sum()+.5*K)/T.add(.5).div(T.sum()+.5*K))
    groups={g:[m for m in B if m.endswith(g)] for g in ('HH','CH','NH')}
    assert [len(v) for v in groups.values()]==[4,4,3]
    bead=lr.loc[B.sum(1)>0]; assert len(bead)==270
    p=[exact_mean(row[groups['HH']],row[groups[g]]) for g in ('CH','NH') for _,row in bead.iterrows()]
    q=bh(p); assert len(q)==540 and (q<=.1).sum()==0
    close(min(q),.26150121065375304)
    enrichment=pd.DataFrame({'sequence_sha256':bead.index,'p_HH_CH':p[:270],'p_HH_NH':p[270:],'q_HH_CH':q[:270],'q_HH_NH':q[270:]})
    depth=int(min(B.sum().min(),T.sum().min())); assert depth==13084
    def rich(M):return pd.Series({m:stats.hypergeom.sf(0,int(M[m].sum()),M[m].to_numpy(),depth).sum() for m in M})
    rb,rt=rich(B),rich(T); vals={'bead':rb,'total':rt,'difference':rb-rt,'ratio':rb/rt}
    tests=[]
    for k,v in vals.items():
        for g in ('CH','NH','CH+NH'):
            controls=groups[g] if g in groups else groups['CH']+groups['NH']
            tests.append(dict(outcome=k,control=g,p_exact=exact_mean(v[groups['HH']],v[controls])))
    qt=bh([x['p_exact'] for x in tests])
    ref=read(d/'reference_richness_contrasts.tsv'); close(qt,ref.BH12)
    for row,adj in zip(tests,qt):row['BH12']=float(adj)
    rel=L.div(L.sum()); mice=sorted(c[:-2] for c in L if c.endswith('0w') and not c.endswith('10w')); assert len(mice)==12
    delta=rel[[m+'6w' for m in mice]].to_numpy()-rel[[m+'0w' for m in mice]].to_numpy()
    pl=[stats.binomtest(int((a<0).sum()),int((a!=0).sum())).pvalue if (a!=0).any() else 1. for a in delta]
    ql=bh(pl); ref=read(d/'reference_late_pretreatment_ASV_sign_tests.tsv').set_index('sequence_sha256').loc[L.index]
    close(pl,ref.sign_p); close(ql,ref.sign_BH290)
    i=L.index.get_loc(h); means=[float(lr.loc[h,groups[g]].mean()) for g in groups]
    close(means,[-1.5097036064378524,-3.2344673553571757,-3.928998563361972])
    close(ql[i],.03916638962765957)
    out=ROOT/'results'; out.mkdir(exist_ok=True)
    enrichment.to_csv(out/'figure3_full_bead_BH.tsv',sep='\t',index=False)
    pd.DataFrame(tests).to_csv(out/'figure3_richness_BH.tsv',sep='\t',index=False)
    pd.DataFrame({'sequence_sha256':L.index,'sign_p':pl,'sign_BH290':ql}).to_csv(out/'figure3_delayed_sign_BH.tsv',sep='\t',index=False)
    return dict(shared_features=K,depth=depth,candidate=h,candidate_group_means=means,min_bead_q=float(min(q)),candidate_delayed_p=float(pl[i]),candidate_delayed_q=float(ql[i]),richness_ratio_tests=tests[-3:])
def main():
    result={'scope':'processed model/count-level replay, not raw-read or Fig. 1C bootstrap','figure1_AB':fig1(),'figure3':fig3()}
    (ROOT/'results'/'microbiome_replay.json').write_text(json.dumps(result,indent=2)+'\n')
    print('PASS: Figure 1A/B model-level and Figure 3 full screening-family replay')
if __name__=='__main__':main()
