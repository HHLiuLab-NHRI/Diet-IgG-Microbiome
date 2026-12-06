#!/usr/bin/env python3
"""Replay histology from field-level pixel counts and fecal SCFA from concentration data."""
from pathlib import Path
import itertools as it
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, rankdata
ROOT=Path(__file__).resolve().parents[1]
H=ROOT/'data/histology'; S=ROOT/'data/scfa'; OUT=ROOT/'results/phenotypes'

def need(x,msg):
    if not bool(x): raise ValueError(msg)
def near(a,b,msg,atol=1e-9):
    need(np.allclose(a,b,rtol=1e-10,atol=atol,equal_nan=True),msg)
def holm(p):
    p=np.asarray(p,float); i=np.argsort(p); out=np.empty(len(p)); out[i]=np.minimum(1,np.maximum.accumulate(p[i]*(len(p)-np.arange(len(p))))); return out
def perm_mean(a,b):
    a,b=np.asarray(a),np.asarray(b); v=np.r_[a,b]; n=len(a); obs=a.mean()-b.mean()
    d=np.array([v[list(j)].mean()-np.delete(v,list(j)).mean() for j in it.combinations(range(len(v)),n)])
    return obs,float(np.mean(abs(d)>=abs(obs)-1e-12))
def verify():
    for r in pd.read_csv(ROOT/'docs/phenotype-source-manifest.tsv',sep='\t').itertuples():
        p=ROOT/r.path; need(p.stat().st_size==r.bytes and hashlib.sha256(p.read_bytes()).hexdigest()==r.sha256,'Checksum mismatch: '+r.path)
def histology():
    f=pd.read_csv(H/'field_metrics.csv'); a=pd.read_csv(H/'animal_metrics.csv'); need(len(f)==92 and f.blind_id.is_unique and len(a)==46 and a.blind_mouse.nunique()==23,'Field/animal counts')
    need(not a.duplicated(['blind_mouse','mag']).any(),'Duplicate animal endpoint')
    need(f.decision.eq('provisional_accept').all(),'Unexpected review decision')
    keys=['blind_mouse','mag','cohort','group']; grouped=f.groupby(keys); counts=grouped.size(); need(all(n==(1 if k[1]==50 else 3) for k,n in counts.items()),'Field count per mouse')
    g=grouped.sum(numeric_only=True).reset_index(); a=a.merge(g,on=keys,suffixes=('','_sum'),validate='one_to_one')
    for rule in ['HSV_S40','HSV_S30','LAB_A15']:
        for suffix,den,num in [('frame','frame_pixels','frame_positive_pixels'),('roi','roi_pixels','roi_pixels'),('outer_only','outer_roi_pixels','outer_pixels')]:
            v=100*a[f'{rule}_{num}']/a[f'{den}_sum']; near(v,a[f'{rule}_{suffix}_pct'],f'{rule} {suffix} aggregation')
    f50=f[f.mag==50]; sens=[float((f50.HSV_S40_outer_only_pct-f50[c]).abs().max()) for c in ['HSV_S40_auto_pct','HSV_S40_frame_pct']]; near(sens,[.1325002070022805,2.5248967825476374],'ROI sensitivity')
    rows=[]; ref=pd.read_csv(H/'sensitivity_contrasts.csv')
    for mag,endpoint in [(50,'HSV_S40_outer_only_pct'),(200,'HSV_S40_frame_pct')]:
        x=a[a.mag==mag]; z=[]
        for cohort in ['early','late']:
            for control in ['CH','NH']:
                h=x[(x.cohort==cohort)&(x.group=='HH')][endpoint]; c=x[(x.cohort==cohort)&(x.group==control)][endpoint]; u,p=mannwhitneyu(h,c,alternative='two-sided',method='exact'); z.append(dict(mag=mag,endpoint=endpoint,cohort=cohort,contrast='HH-'+control,n_HH=len(h),n_control=len(c),mean_HH=h.mean(),mean_control=c.mean(),U_HH=u,exact_rank_p=p))
        d=pd.DataFrame(z); d['holm_within_endpoint_4']=holm(d.exact_rank_p); r=d.merge(ref,on=['mag','endpoint','cohort','contrast'],suffixes=('','_ref'),validate='one_to_one'); need(len(r)==4,'Missing reference contrasts')
        for c in ['n_HH','n_control','mean_HH','mean_control','U_HH','exact_rank_p','holm_within_endpoint_4']: near(r[c],r[c+'_ref'],'ORO '+c)
        rows.extend(d.to_dict('records'))
    d=pd.DataFrame(rows); d.to_csv(OUT/'oro_contrasts.csv',index=False)
    m=pd.read_csv(H/'historical_mouse_matched.csv'); cur=pd.read_csv(H/'reference_mouse_matched_50x.csv'); need(len(m)==11 and m['Mouse ID'].is_unique,'Matched table mouse count'); k=m.merge(cur,on='Mouse ID',suffixes=('','_current'),validate='one_to_one'); need(len(k)==11,'Matched source table linkage')
    for c in ['ORO 50x area (%)','ASV total abundance (%)','ASV bead abundance (%)','Log2 bead/total']: near(k[c],k[c+'_current'],c+' historical/current linkage')
    for group,sub in m.groupby('Treatment'):
        ax=a[(a.cohort=='early')&(a.group==group)]
        for row in sub.itertuples(index=False,name=None):
            match=ax[(ax.mag==50)&np.isclose(ax.HSV_S40_outer_only_pct,row[2],rtol=0,atol=1e-10)]; need(len(match)==1,'Unique paired 50x audit match'); other=ax[(ax.mag==200)&(ax.blind_mouse==match.blind_mouse.iloc[0])]; near(other.HSV_S40_frame_pct,[row[3]],'200x linkage')
    x=m[m.Treatment.isin(['HH','CH'])].reset_index(drop=True); rows=[]; blocks=[np.flatnonzero(x.Treatment==v) for v in ['HH','CH']]; perms=[]
    for b,c in it.product(*[list(it.permutations(v)) for v in blocks]):
        idx=np.arange(len(x));idx[blocks[0]]=b;idx[blocks[1]]=c;perms.append(idx)
    need(len(perms)==576,'Correlation permutation family')
    for endpoint in ['ORO 50x area (%)','ORO 200x area (%)']:
        for predictor in ['ASV total abundance (%)','ASV bead abundance (%)','Log2 bead/total']:
            a1=rankdata(x[predictor]);b1=rankdata(x[endpoint]);a1-=a1.mean();b1-=b1.mean();norm=np.linalg.norm(a1)*np.linalg.norm(b1);rho=float(a1@b1/norm); vals=a1@b1[np.asarray(perms)].T/norm; extreme=int(np.sum(abs(vals)>=abs(rho)-1e-12));rows.append(dict(predictor=predictor,endpoint=endpoint,n=8,spearman_rho=rho,extreme_permutations=extreme,total_permutations=576,p_exact=extreme/576))
    cor=pd.DataFrame(rows);cor['p_holm_six']=holm(cor.p_exact);cor['p_holm_within_endpoint']=cor.groupby('endpoint').p_exact.transform(holm); ref=pd.read_csv(H/'reference_correlations.csv'); z=cor.merge(ref,on=['predictor','endpoint'],suffixes=('','_ref'),validate='one_to_one');need(len(z)==6,'Correlation reference count')
    for c in ['n','spearman_rho','extreme_permutations','total_permutations','p_exact','p_holm_six','p_holm_within_endpoint']:near(z[c],z[c+'_ref'],'Correlation '+c)
    cor.to_csv(OUT/'oro_correlations.csv',index=False)
    return {'fields':len(f),'mice':23,'roi_sensitivity_max_pp':sens,'contrasts':rows_summary(d),'correlations':cor.to_dict('records')}
def rows_summary(d):return d.to_dict('records')
def scfa():
    x=pd.read_csv(S/'SCFA_raw.csv'); acids=['acetate','propionate','butyrate']; weeks=[0,3,5,7];groups=['HH','CH','NH']; need(len(x)==44 and x.mouse.nunique()==11 and x.sample_no.is_unique and not x.duplicated(['mouse','week']).any(),'SCFA axes'); need((x[acids]>0).all().all(),'SCFA concentrations not positive')
    x['sum_mass']=x[acids].sum(axis=1)
    for a,mw in zip(acids,[60.052,74.079,88.106]):x[a+'_umol_g']=x[a]/mw
    x['sum_molar']=x[[a+'_umol_g' for a in acids]].sum(axis=1)
    for a in acids:x[a+'_mol_pct']=100*x[a+'_umol_g']/x.sum_molar
    metrics=acids+['sum_mass','sum_molar']+[a+'_mol_pct' for a in acids];stats=[];means=[]
    for variant,d in [('all',x),('omit_1HH',x[x.mouse!='1HH'])]:
        for marker in metrics:
            z=d.pivot(index=['mouse','group'],columns='week',values=marker).reindex(columns=weeks);need(not z.isna().any().any(),'Incomplete trajectory');l=np.log(z.div(z[0],axis=0));auc=np.trapezoid(l,weeks,axis=1)/7;g=z.index.get_level_values('group')
            for group in groups:
                mask=g==group
                for w in weeks:means.append(dict(variant=variant,marker=marker,group=group,week=w,n=int(mask.sum()),mean=z.loc[mask,w].mean(),median=z.loc[mask,w].median(),geo_pct_baseline=100*np.exp(l.loc[mask,w].mean()),geo_auc_pct=100*np.exp(auc[mask].mean())))
            for contrast,v in [('W7_logFC',l[7].values),('logFC_AUC',auc),('W5_logFC',l[5].values),('W5_raw',z[5].values)]:
                for control in ['CH','NH']:
                    h=v[g=='HH'];c=v[g==control];eff,p=perm_mean(h,c);stats.append(dict(variant=variant,marker=marker,contrast=contrast,control=control,n_HH=len(h),n_control=len(c),difference=eff,ratio=np.exp(eff) if contrast!='W5_raw' else np.nan,p=p))
    t=pd.DataFrame(stats);need(t.groupby(['variant','contrast']).size().eq(16).all(),'SCFA correction family');t['holm']=t.groupby(['variant','contrast']).p.transform(holm); ref=pd.read_csv(S/'SCFA_tests.csv');keys=['variant','marker','contrast','control'];z=t.merge(ref,on=keys,suffixes=('','_ref'),validate='one_to_one');need(len(z)==128,'SCFA test count')
    for c in ['n_HH','n_control','difference','ratio','p','holm']:near(z[c],z[c+'_ref'],'SCFA '+c)
    means=pd.DataFrame(means);ref=pd.read_csv(S/'SCFA_group_summary.csv');z=means.merge(ref,on=['variant','marker','group','week'],suffixes=('','_ref'),validate='one_to_one');need(len(z)==192,'SCFA summary count')
    for c in ['n','mean','median','geo_pct_baseline','geo_auc_pct']:near(z[c],z[c+'_ref'],'SCFA summary '+c)
    t.to_csv(OUT/'scfa_tests.csv',index=False);means.to_csv(OUT/'scfa_group_means.csv',index=False);means[(means.variant=='all')&means.marker.isin(acids+['sum_molar'])].to_csv(OUT/'supplementary_figure3_means.csv',index=False)
    return {'samples':len(x),'mice':x.mouse.nunique(),'tests':len(t),'min_adjusted_p_all':float(t[t.variant=='all'].holm.min()),'min_adjusted_p_sensitivity':float(t[t.variant!='all'].holm.min())}
def main():
    verify();OUT.mkdir(parents=True,exist_ok=True);r={'histology':histology(),'scfa':scfa()};(OUT/'report.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2));print('PASS: histology and SCFA processed-data replay')
if __name__=='__main__':main()
