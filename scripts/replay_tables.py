#!/usr/bin/env python3
"""Replay selected final-paper numerical results from supplied supplementary tables.
Not a raw-read or full figure workflow. See docs/release-audit.md.
"""
import argparse, hashlib, itertools, json, math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
GROUPS = ['HFD-IgG','chow-IgG','PBS']
P = .5
# Confirmed from the archived full paired feature matrices (Fig. 3).
SHARED_FEATURES = 379

def holm(p):
    a=np.asarray(p,float); order=np.argsort(a); adj=np.empty_like(a)
    adj[order]=np.minimum(1,np.maximum.accumulate(a[order]*np.arange(len(a),0,-1)))
    return adj

def check(a,b,atol=1e-7):
    np.testing.assert_allclose(a,b,atol=atol,rtol=0)

def means(df,g,col):
    return {k:float(df.loc[df[g]==k,col].mean()) for k in GROUPS}

def mw(a,b):
    return float(stats.mannwhitneyu(a,b,alternative='two-sided',method='exact').pvalue)

def group_test(df,g,col,kind):
    a,b,c=[df.loc[df[g]==k,col].to_numpy() for k in GROUPS]
    fn=mw if kind=='rank' else lambda a,b:float(stats.ttest_ind(a,b,equal_var=False).pvalue)
    return {'HFD_vs_chow':fn(a,b),'HFD_vs_PBS':fn(a,c)}

def sign(x):
    x=np.asarray(x); nz=x[x!=0]; k=int((nz>0).sum())
    return {'n':len(x),'increased':k,'decreased':int((nz<0).sum()),'p':float(stats.binomtest(k,len(nz),.5).pvalue)}

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--out',type=Path,default=ROOT/'results'/'table_replay.json'); args=ap.parse_args()
    d=ROOT/'data'/'supplementary'; files=sorted(d.glob('S*.csv')); assert len(files)==6
    s1,s2,s3,s4,s5,s6=[pd.read_csv(f) for f in files]
    assert len(s5)==6 and len(s6)==23
    assert s5.endpoint.tolist()==['ORO 50x area (%)']*3+['ORO 200x fixed-frame area (%)']*3
    # Primary 50x regression check; all six endpoints independently replayed by replay_dual_magnification.py.
    s5=s5.iloc[:3].copy()
    assert list(map(len,[s1,s2,s3,s4,s5]))==[23,57,11,11,3]
    assert not s1.mouse_id.duplicated().any() and not s3['Mouse ID'].duplicated().any() and not s4.mouse_id.duplicated().any()
    assert not s2.duplicated(['cohort','mouse','week']).any()
    res={'status':'PARTIAL_TABLE_LEVEL_REPLAY','input_sha256':{str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files}}
    igg=s1[(s1.cohort=='early') & s1.treatment.isin(GROUPS[:2])].copy()
    sc=[f'serum_IgG_week_{w}_ug_per_mL' for w in range(9)]
    a='serum_IgG_AUC_0_8_ug_week_per_mL'; check(np.trapezoid(igg[sc].to_numpy(),axis=1),igg[a])
    def serum(col):
        v=[igg.loc[igg.treatment==k,col].to_numpy() for k in GROUPS[:2]]
        return {'means':dict(zip(GROUPS[:2],map(lambda z:float(z.mean()),v))),'p_welch':float(stats.ttest_ind(*v,equal_var=False).pvalue)}
    res['figure_2']={'serum_auc':serum(a),'serum_week8':serum(sc[-1])}
    fc='fecal_IgG_ng_per_mg_feces'; variances=[]; differences=[]; ns=[]
    for co in ['early','delayed']:
        t=s1[s1.cohort==co]; v=[t.loc[t.treatment==k,fc].to_numpy() for k in GROUPS[:2]]
        res['figure_2'][co]={'means':means(t,'treatment',fc),'p_welch':float(stats.ttest_ind(*v,equal_var=False).pvalue)}
        differences.append(v[0].mean()-v[1].mean()); variances.extend([np.var(z,ddof=1)/len(z) for z in v]); ns.extend(map(len,v))
    vv=np.array(variances); df=vv.sum()**2/np.sum(vv**2/(np.array(ns)-1)); res['figure_2']['between_cohort_contrast_p']=float(2*stats.t.sf(abs(differences[0]-differences[1])/np.sqrt(vv.sum()),df))
    check(s2.rel_pct,100*s2.reads/s2.depth)
    res['figure_3']={}
    for co,wp in [('early',[0,4,8]),('delayed',[0,6])]:
        t=s2[s2.cohort==co]; wide=t.pivot(index='mouse',columns='week',values='rel_pct'); assert wide.notna().all().all()
        pairs=[(0,4),(4,8),(0,8)] if co=='early' else [(0,6)]
        ss={f'{i}_{j}':sign(wide[j]-wide[i]) for i,j in pairs}
        if co=='early':
            for z,p in zip(ss.values(),holm([z['p'] for z in ss.values()])): z['p_holm']=float(p)
            changes=wide[8]-wide[0]; obs=t.drop_duplicates('mouse').set_index('mouse').loc[wide.index,'group'].to_numpy()=='PBS'; ar=changes.to_numpy(); diff=lambda mask: ar[~mask].mean()-ar[mask].mean(); observed=diff(obs); extreme=0
            for inds in itertools.combinations(range(len(ar)),int(obs.sum())):
                m=np.zeros(len(ar),bool); m[list(inds)]=True; extreme+=abs(diff(m))>=abs(observed)-1e-12
            ss['IgG_vs_PBS_change']={'p_permutation':float(extreme/math.comb(len(ar),int(obs.sum())))}
        res['figure_3'][co]={'week_means':{str(k):float(wide[k].mean()) for k in wp},'paired_tests':ss}
    s3=s3.set_index('Mouse ID',drop=False); s4=s4.set_index('mouse_id',drop=False)
    assert set(s3.index)==set(s4.index); assert (s3.Treatment==s4.loc[s3.index,'treatment']).all()
    w8=s2[(s2.cohort=='early') & (s2.week==8)].set_index('mouse').loc[s3.index]
    check(w8.reads,s3['Candidate ASV bulk-fecal reads']); check(w8.depth,s3['Total fecal sequencing reads']); assert (w8.group==s3.Treatment).all()
    bt='Candidate ASV bead-associated reads'; bd='Bead sequencing reads'; tt='Candidate ASV bulk-fecal reads'; td='Total fecal sequencing reads'; l='Log2 bead-to-total representation'
    check(100*s3[tt]/s3[td],s3['Bulk-fecal ASV relative abundance (%)']); check(100*s3[bt]/s3[bd],s3['Bead-associated ASV relative abundance (%)'])
    calc=np.log2(((s3[bt]+P)/(s3[bd]+P*SHARED_FEATURES))/((s3[tt]+P)/(s3[td]+P*SHARED_FEATURES)))
    check(calc,s3[l],atol=1e-8); s3[l]=calc
    res['figure_3']['bead_to_total']={'means':means(s3,'Treatment',l),'p_pairwise':group_test(s3,'Treatment',l,'rank'),'p_chow_vs_PBS':mw(s3.loc[s3.Treatment=='chow-IgG',l],s3.loc[s3.Treatment=='PBS',l]),'shared_feature_count_provisional':SHARED_FEATURES}
    weeks=[0,1,2,3,5,7]; absolute=s4[[f'week_{w}_glycogen_mg_per_g_wet_weight' for w in weeks]].to_numpy(); assert (absolute[:,0]>0).all()
    norm=absolute/absolute[:,[0]]; check(norm,s4[[f'week_{w}_baseline_normalized_ratio' for w in weeks]])
    ac='absolute_AUC_mg_per_g_wet_weight_times_week'; nc='normalized_AUC_ratio_times_week'; check(np.trapezoid(absolute,x=weeks,axis=1),s4[ac]); check(np.trapezoid(norm,x=weeks,axis=1),s4[nc]); check(s3['Baseline-normalized glycogen AUC (ratio × weeks)'],s4.loc[s3.index,nc])
    tests=group_test(s4,'treatment',nc,'rank'); res['figure_5']={'normalized_auc_means':means(s4,'treatment',nc),'p_exact':tests,'p_holm':dict(zip(tests,map(float,holm(list(tests.values()))))),'absolute_auc_p_exact':group_test(s4,'treatment',ac,'rank'),'normalized_week_means':{k:dict(zip(map(str,weeks),map(float,norm[s4.treatment==k].mean(axis=0)))) for k in GROUPS}}
    y='ORO 50x area (%)'; res['figure_6']={'early_ORO_means':means(s3,'Treatment',y),'early_ORO_p_exact':group_test(s3,'Treatment',y,'rank'),'correlations':[]}
    ig=s3[s3.Treatment.isin(GROUPS[:2])]; groups=[np.flatnonzero(ig.Treatment.to_numpy()==k) for k in GROUPS[:2]]; yr=stats.rankdata(ig[y]); pred=s5.predictor.tolist(); raw=[]
    for j,col in enumerate(pred):
        xr=stats.rankdata(ig[col]); rho=float(np.corrcoef(xr,yr)[0,1]); extreme=0; count=0
        for a,b in itertools.product(itertools.permutations(groups[0]),itertools.permutations(groups[1])):
            perm=yr.copy(); perm[groups[0]]=yr[list(a)]; perm[groups[1]]=yr[list(b)]; r=float(np.corrcoef(xr,perm)[0,1]); extreme+=abs(r)>=abs(rho)-1e-12; count+=1
        p=extreme/count; check(rho,s5.spearman_rho.iloc[j]); check(p,s5.p_exact.iloc[j]); assert extreme==s5.extreme_permutations.iloc[j] and count==576
        raw.append(p); res['figure_6']['correlations'].append({'predictor':col,'rho':rho,'p_exact':p,'extreme_permutations':extreme,'total_permutations':count})
    audit=ROOT/'data'/'audit'/'ORO_six_correlation_family.csv'; hist=pd.read_csv(audit); assert len(hist)==6 and hist.predictor.tolist()[:3]==['ASV total abundance (%)','ASV bead abundance (%)','Log2 bead/total']
    check(hist.p_exact.iloc[:3],raw); check(holm(hist.p_exact),hist.p_holm_six); check(holm(hist.p_exact)[:3],s5.p_holm_six)
    check(holm(raw),s5.p_holm_three)
    for row,p3,p6 in zip(res['figure_6']['correlations'],holm(raw),holm(hist.p_exact)[:3]):
        row['p_holm_three']=float(p3); row['p_holm_six']=float(p6)
    res['figure_6']['historical_200x_adjustment']='Historical six-test correction checked here; both magnifications and final S3/S5/S6 independently replayed by replay_dual_magnification.py.'
    res['audit_sha256']=hashlib.sha256(audit.read_bytes()).hexdigest()
    res['not_replayed']=['Fig. 1','Fig. 3A and full ASV multiple-testing families','Fig. 4','delayed ORO and four-test ORO Holm family','histology image segmentation','Figs. S1–S3','raw sequencing and functional inference']
    args.out.parent.mkdir(parents=True,exist_ok=True); args.out.write_text(json.dumps(res,indent=2)+'\n'); print('PASS: selected table-level replay; see',args.out)

if __name__=='__main__': main()
