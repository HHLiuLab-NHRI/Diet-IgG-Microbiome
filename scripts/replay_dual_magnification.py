#!/usr/bin/env python3
"""Verify submission tables S3/S5/S6 against archived animal data and fresh exact permutation tests."""
import itertools as it, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata, mannwhitneyu
ROOT=Path(__file__).resolve().parents[1]; H=ROOT/'data/histology'; S=ROOT/'data/supplementary'
def check(a,b):np.testing.assert_allclose(a,b,rtol=0,atol=1e-9)
def holm(p):
 p=np.asarray(p,float);i=np.argsort(p);a=np.empty(len(p));a[i]=np.minimum(1,np.maximum.accumulate(p[i]*np.arange(len(p),0,-1)));return a

def main():
 a=pd.read_csv(H/'animal_metrics.csv');s3=pd.read_csv(S/'S3_mouse_matched.csv');s5=pd.read_csv(S/'S5_ASV_ORO_correlations.csv');s6=pd.read_csv(S/'S6_ORO_animal_level.csv');h=pd.read_csv(H/'historical_mouse_matched.csv'); groups={'HH':'HFD-IgG','CH':'chow-IgG','NH':'PBS'}
 assert len(s3)==len(h)==11 and len(s5)==6 and len(s6)==23 and s6['Blinded mouse ID'].is_unique
 s3=s3.set_index('Mouse ID'); h=h.set_index('Mouse ID').loc[s3.index];assert (h.Treatment.map(groups)==s3.Treatment).all()
 endpoints=['ORO 50x area (%)','ORO 200x fixed-frame area (%)'];preds=['Bulk-fecal ASV relative abundance (%)','Bead-associated ASV relative abundance (%)','Log2 bead-to-total representation']
 for k,l in zip(endpoints+preds,['ORO 50x area (%)','ORO 200x area (%)','ASV total abundance (%)','ASV bead abundance (%)','Log2 bead/total']):check(s3[k],h[l])
 v=s6.set_index('Blinded mouse ID');assert set(v.index)==set(a.blind_mouse)
 for mag,metric,c in [(50,'HSV_S40_outer_only_pct','ORO 50x exterior-only area (%)'),(200,'HSV_S40_frame_pct',endpoints[1])]:
  b=a[a.mag.eq(mag)].set_index('blind_mouse').loc[v.index];check(b[metric],v[c]);assert (b.cohort.replace({'late':'delayed'})==v.Cohort).all() and (b.group.map(groups)==v.Treatment).all()
 x=s3[s3.Treatment.isin(list(groups.values())[:2])];blocks=[np.flatnonzero(x.Treatment.to_numpy()==g) for g in list(groups.values())[:2]];assert list(map(len,blocks))==[4,4]
 rows=[]
 for y in endpoints:
  yr=rankdata(x[y]);
  for pred in preds:
   xr=rankdata(x[pred]);rho=float(np.corrcoef(xr,yr)[0,1]);n=0;extreme=0
   for u,w in it.product(*[it.permutations(b) for b in blocks]):
    r=yr.copy();r[blocks[0]]=yr[list(u)];r[blocks[1]]=yr[list(w)];extreme+=abs(np.corrcoef(xr,r)[0,1])>=abs(rho)-1e-12;n+=1
   rows.append(dict(predictor=pred,endpoint=y,n=8,spearman_rho=rho,extreme_permutations=int(extreme),total_permutations=n,p_exact=extreme/n))
 d=pd.DataFrame(rows);d['p_holm_three']=d.groupby('endpoint').p_exact.transform(holm);d['p_holm_six']=holm(d.p_exact);z=d.merge(s5,on=['endpoint','predictor'],suffixes=('','_submitted'),validate='one_to_one');assert len(z)==6
 for c in ['n','spearman_rho','extreme_permutations','total_permutations','p_exact','p_holm_three','p_holm_six']:check(z[c],z[c+'_submitted'])
 means={};contrasts=[];ref=pd.read_csv(H/'sensitivity_contrasts.csv')
 for mag,metric,col in [(50,'HSV_S40_outer_only_pct','ORO 50x exterior-only area (%)'),(200,'HSV_S40_frame_pct',endpoints[1])]:
  ts=[]
  for co in ['early','delayed']:
   u=v[v.Cohort.eq(co)];means[f'{mag}x_{co}']={k:float(u[u.Treatment.eq(g)][col].mean()) for k,g in groups.items()}
   for control in ['CH','NH']:
    p=mannwhitneyu(u[u.Treatment.eq(groups['HH'])][col],u[u.Treatment.eq(groups[control])][col],alternative='two-sided',method='exact').pvalue;ts.append(dict(mag=mag,cohort='late' if co=='delayed' else co,endpoint=metric,contrast='HH-'+control,exact_rank_p=p))
  for row,p in zip(ts,holm([r['exact_rank_p'] for r in ts])):row['holm_within_endpoint_4']=float(p)
  contrasts.extend(ts)
 z=pd.DataFrame(contrasts).merge(ref,on=['mag','cohort','endpoint','contrast'],suffixes=('','_ref'),validate='one_to_one');assert len(z)==8
 for c in ['exact_rank_p','holm_within_endpoint_4']:check(z[c],z[c+'_ref'])
 out=ROOT/'results/dual_magnification.json';out.parent.mkdir(exist_ok=True);out.write_text(json.dumps({'status':'PASS','mice':23,'correlations':rows,'contrasts':contrasts,'means':means},indent=2)+'\n');print('PASS S3/S5/S6; all six correlations and eight treatment contrasts independently replayed')
if __name__=='__main__':main()
