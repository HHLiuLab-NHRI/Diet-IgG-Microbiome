#!/usr/bin/env python3
"""Mouse-level replay for integrated paper Figs. 7, 8 and S6A-C."""
import argparse
import csv
import hashlib
import itertools as it
import json
from pathlib import Path
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
GROUPS = ('GL', 'MSTHN', 'PBS')
PAIRS = ((0,2),(1,2),(0,1))

def matrix(root, name):
    with (root / f'{name}.tsv').open(newline='') as f:
        r = csv.reader(f, delimiter='\t'); head = next(r)
        assert head[0] == 'week'
        mice = list(map(int,head[1:])); data={}
        for row in r:
            assert len(row)==len(head) and int(row[0]) not in data
            data[int(row[0])] = row[1:]
    assert mice == list(range(1,len(mice)+1))
    return data

def numeric(root,name,weeks,n):
    raw=matrix(root,name)
    assert sorted(raw)==list(weeks)
    data={w:np.array(row,dtype=float) for w,row in raw.items()}
    assert all(x.shape==(n,) and np.isfinite(x).all() for x in data.values())
    return data

def auc(d,start,end):
    return sum((d[w]+d[w+1])/2 for w in range(start,end))

def split(x):
    return tuple(np.split(np.asarray(x),len(x)//4))

def welch_anova(groups):
    n=np.array([len(g) for g in groups],float); m=np.array([g.mean() for g in groups]); v=np.array([g.var(ddof=1) for g in groups]); k=len(groups)
    w=n/v; z=w.sum(); grand=(w*m).sum()/z; a=(((1-w/z)**2)/(n-1)).sum()
    f=(w*(m-grand)**2).sum()/(k-1)/(1+2*(k-2)*a/(k*k-1)); df2=(k*k-1)/(3*a)
    return float(stats.f.sf(f,k-1,df2))

def exact(groups):
    x=np.concatenate(groups); n=len(x); k=len(groups)
    assert all(len(g)==4 for g in groups)
    combos=np.array(list(it.combinations(range(n),4)),dtype=int)
    sums=x[combos].sum(axis=1)
    if k==2:
        obs=abs(groups[0].sum()-groups[1].sum()); vals=abs(2*sums-x.sum())
    else:
        mask=np.sum(1<<combos,axis=1); a,b=np.where((mask[:,None]&mask[None,:])==0)
        s1,s2=sums[a],sums[b]; s3=x.sum()-s1-s2
        vals=s1*s1+s2*s2+s3*s3; obs=sum(g.sum()**2 for g in groups)
    assert len(vals)==(70 if k==2 else 34650)
    return float(np.mean(vals>=obs-1e-10*max(1,abs(obs))))

def results(x,method,pairwise=True):
    groups=split(x); omnibus=exact(groups) if method=='exact' else welch_anova(groups)
    ans={'means':{g:float(v.mean()) for g,v in zip(GROUPS,groups)},'sem':{g:float(stats.sem(v)) for g,v in zip(GROUPS,groups)},'omnibus':omnibus}
    if pairwise:
        ans['pairwise']={}
        for a,b in PAIRS:
            p=exact((groups[a],groups[b])) if method=='exact' else float(stats.ttest_ind(groups[a],groups[b],equal_var=False).pvalue)
            ans['pairwise'][GROUPS[a]+'-'+GROUPS[b]]={'nominal':p,'closed':max(p,omnibus)}
    return ans

def ancova(y,baseline):
    X=np.column_stack((np.ones(12),baseline,np.arange(12)<4,(np.arange(12)>=4)&(np.arange(12)<8)))
    beta=np.linalg.lstsq(X,y,rcond=None)[0]; df=8; rss=np.sum((y-X@beta)**2); cov=rss/df*np.linalg.inv(X.T@X)
    reduced=X[:,:2]; r0=np.sum((y-reduced@np.linalg.lstsq(reduced,y,rcond=None)[0])**2)
    return {'omnibus':float(stats.f.sf((r0-rss)/2/(rss/df),2,df)), 'GL-PBS':float(2*stats.t.sf(abs(beta[2]/np.sqrt(cov[2,2])),df)), 'MSTHN-PBS':float(2*stats.t.sf(abs(beta[3]/np.sqrt(cov[3,3])),df))}

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--data',type=Path,default=ROOT/'data/diet_switch'); p.add_argument('--output',type=Path); a=p.parse_args(); root=a.data
    for line in (root/'SHA256SUMS').read_text().splitlines():
        sha,name=line.split()
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==sha, name
    serum=numeric(root,'serum',(7,12,20),12); m=numeric(root,'fecal_mouse',(0,4,7,*range(8,21)),12); h=numeric(root,'fecal_human',range(9,21),8); bw=numeric(root,'body_weight',range(21),12)
    raw=matrix(root,'blood'); assert sorted(raw)==[7,12,20]
    blood={w:np.array([[float(v) if v else np.nan for v in s.split(',')] for s in row]) for w,row in raw.items()}; tg={w:b[:,0] for w,b in blood.items()}; hdl={w:b[:,1] for w,b in blood.items()}; ratio={w:tg[w]/hdl[w] for w in tg}
    with (root/'he_mouse_level.csv').open(newline='') as f: he=sorted(csv.DictReader(f),key=lambda r:int(r['original_mouse_number']))
    assert [int(r['original_mouse_number']) for r in he]==list(range(1,13)); hist=np.array([100*int(r['compact_px'])/int(r['A_denominator_px']) for r in he]); assert np.allclose(hist,[float(r['A_pct']) for r in he],rtol=0,atol=1e-12)
    human=auc(h,9,18)/100; mouse=auc(m,8,18)/100; percent={w:100*(b/bw[0]-1) for w,b in bw.items()}; bauc=auc(percent,8,18)
    f7={'mouse_fecal_auc':results(mouse,'exact',False),'human_fecal_auc':{'means':dict(zip(GROUPS[:2],map(float,[human[:4].mean(),human[4:].mean()]))),'pairwise_exact':exact(split(human))},'serum_change_12':results(serum[12]-serum[7],'exact'),'serum_change_20':results(serum[20]-serum[7],'exact')}
    endpoints={'TG12':tg[12],'TG20':tg[20],'ratio12':ratio[12],'ratio20':ratio[20],'dTG':tg[20]-tg[7],'dratio':ratio[20]-ratio[7],'histology':hist}
    f8={k:results(x,'welch') for k,x in endpoints.items()}; sens={k:results(x,'exact') for k,x in endpoints.items()}; s6={k:results(x,'welch',False) for k,x in {'BW_AUC':bauc,'HDL7':hdl[7],'HDL12':hdl[12],'HDL20':hdl[20],'glucose20':blood[20][:,2]}.items()}
    def holm2(p,q): return [max(p, min(1,2*p)) if p<=q else max(p,min(1,2*q)),max(q,min(1,2*q)) if q<=p else max(q,min(1,2*p))]
    res={'figure7':f7,'figure8':f8,'S6':s6,'exact_sensitivity':sens,'holm_lipid_changes':{name:holm2(d['dTG']['omnibus'],d['dratio']['omnibus']) for name,d in [('Welch',f8),('exact',sens)]},'ANCOVA':{f'{name}{w}':ancova(d[w],d[7]) for name,d in [('TG',tg),('ratio',ratio)] for w in [12,20]},'mouse_level':{'mouse_fecal_auc':mouse.tolist(),'human_fecal_auc':human.tolist(),'body_weight_auc':bauc.tolist(),'TG_change':endpoints['dTG'].tolist(),'TG_HDL_change':endpoints['dratio'].tolist(),'HE_compact_area_pct':hist.tolist()}}
    assert abs(f7['mouse_fecal_auc']['omnibus']-.0864)<.0001
    assert abs(f7['human_fecal_auc']['pairwise_exact']-.0286)<.0001
    assert abs(f7['serum_change_12']['omnibus']-.0054)<.0001 and abs(f7['serum_change_20']['omnibus']-.3564)<.0001
    for k,expected in {'TG12':.034728792186,'TG20':.060100784010,'ratio12':.008024803578,'ratio20':.018091951542,'dTG':.045325254253,'dratio':.025264480675,'histology':.100965954226}.items(): assert abs(f8[k]['omnibus']-expected)<1e-9,(k,f8[k]['omnibus'],expected)
    for k,expected in {'BW_AUC':.229496804931,'HDL7':.283251665584,'HDL12':.628549869082,'HDL20':.171836527836,'glucose20':.984}.items(): assert abs(s6[k]['omnibus']-expected)<(.001 if k=='glucose20' else 1e-9),(k,s6[k]['omnibus'],expected)
    txt=json.dumps(res,indent=2,allow_nan=False)+'\n'
    if a.output: a.output.parent.mkdir(parents=True,exist_ok=True); a.output.write_text(txt)
    else: print(txt,end='')
if __name__=='__main__': main()
