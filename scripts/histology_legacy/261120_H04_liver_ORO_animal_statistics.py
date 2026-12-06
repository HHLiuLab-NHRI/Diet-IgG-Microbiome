#!/usr/bin/env python3
"""H04: locked, animal-level ORO analysis of the reviewed H03A-v1 run.
No TIFF decoding, no ROI re-fitting, no H&E or positive controls. Reads exact H01/H02/H03A
source tables. --check-blinded verifies only public tables without reading treatment labels.
The full run unblinds using the original private H01 manifest. Output review ZIP omits paths.
"""
import argparse, hashlib, itertools, json, math, zipfile
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

VERSION='H04-v1'
HASHES={
 'h01_manifest':'08090cdd92f34386a8b446a11016751121b0885eb875404965bf63e90b3982da',
 'h01_qc':'aa4859d88f8029d72d129b04ef60ae16010648a45cc2cd63e6d71ab331621f51',
 'h02_metrics':'bd2155a42c2b33f97402d56a7e2a122e6059a74c1a3f789e945156d889bc6c71',
 'field':'6edb20e83f321c7150df2e5d89cfc4171bf2a829e2961df7d573b11f5de10c33',
 'mouse':'7ee75f7ddf1afc742c053217cf7acf7646f38e7cdda9bb11fb2e8a35880bfab6',
 'summary':'67ffefaf2f7502b31c8b98759f89c73fcf075a89e9d99841b3f8b3f65fd790d9',
 'h03':'a469c15a3c8d4e569af36d40673d8bd75fa7abdd6664175eb9be3da708b5f8fc',
 'h03a':'26fec788d680df7e53e7dbc786c488d435d7bb3b0fa20ffe8abadafab7273962'}
RULES=('HSV_S40','HSV_S30','LAB_A15')
DENOMS={'frame':('frame_pixels','frame_positive_pixels'),'roi':('roi_pixels','roi_pixels'),'outer_only':('outer_roi_pixels','outer_pixels')}
GROUPS=('HH','CH','NH'); COHORTS=('early','late')
EXPECTED={('early','HH'):[1,2,3,4],('early','CH'):[5,6,7,8],('early','NH'):[9,10,11],('late','HH'):[21,22,23,24],('late','CH'):[25,26,27,28],('late','NH'):[29,30,31,32]}
PRIMARY='HSV_S40_frame_pct'
SUPPORT='HSV_S40_outer_only_pct'
PLAN={
 'primary_magnitude':'200X','primary_endpoint':PRIMARY,
 'endpoint_label':'Strong ORO-positive area / analyzed image frame (fixed scale-bar corner excluded); not exact intracellular lipid area.',
 'reason_for_blinded_revision':'H03A inspection showed partial missed lumens and false exclusion of pale tissue; 200X fields are tissue-dominated and rank agreement across all denominators was exactly 1.0 before unblinding. Fixed-frame primary avoids uncertain anatomical exclusions. Previously proposed anatomical ROI retained as sensitivity.',
 'primary_comparison':'early HH vs CH (historical primary contrast; retrospective blinded reanalysis, not prospective preregistration)',
 'primary_family':'four within-cohort HH-vs-CH and HH-vs-NH comparisons at 200X; exact two-sided rank permutation tests with Holm correction across four.',
 'effect':'HH minus control in percentage points; mean difference with unadjusted 95% Welch CI; median difference and rank-biserial correlation.',
 'timing_family':'early minus late HH-control difference in means; two Welch-Satterthwaite contrasts, Holm across two; not causal timing because cohort, duration and staining/acquisition may differ.',
 'sensitivity':'All 3 color rules x 3 denominators at each magnification. Exploratory p values, no independent discovery claims. 50X HSV_S40 outer-only prespecified supporting measure; 50X has one field per mouse and uncertain masks. No pooling magnifications.',
 'field_aggregation':'sum positive pixels / sum denominator pixels across all 3 (200X) or 1 (50X) fields per mouse. No statistical tests on fields as independent replicates.',
 'exclusions':'All 92 reviewed ORO fields kept. PTC and BALB/c controls excluded. No H&E quantification.',
 'limitations':'Retrospective analysis; original group-level results previously known. Blinded algorithm selection is not independent biological replication. Different animals in cohorts, uncertain field sampling/overlap and staining conditions.'}

def require(cond, msg):
    if not bool(cond): raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def verified(path,key):
    require(path.is_file(),f'Missing {key}: {path}')
    digest=sha(path);require(digest==HASHES[key],f'{key} SHA-256 mismatch; use original reviewed run, not a rerun: {digest}')
    return digest
def csv(p):return pd.read_csv(p,keep_default_na=False)

def load_blinded(h01,h02,h03a):
    # BEFORE unblinding, check exact reviewed H03A tables plus earlier blinded data.
    paths={'h01_qc':h01/'review/blinded_qc.csv','h02_metrics':h02/'review/candidate_field_metrics.csv',
           'field':h03a/'review/blinded_field_metrics.csv','mouse':h03a/'review/blinded_mouse_metrics.csv','summary':h03a/'review/summary.json'}
    provenance={k:verified(p,k) for k,p in paths.items()}
    s=json.loads(paths['summary'].read_text())
    require(s['status']=='AUTO_ROI_PROVISIONAL_BLINDED_QC_REQUIRED' and s['version']=='H03A-v1', 'Unexpected H03A state')
    require(s['fields']==92 and s['mice']==23 and s['excluded_fields']==0,'H03A counts differ')
    for sk,hk in [('source_H02_metrics_sha256','h02_metrics'),('source_H03_script_sha256','h03'),('script_sha256','h03a')]:require(s[sk]==HASHES[hk],f'Provenance mismatch: {sk}')
    f=csv(paths['field']);m=csv(paths['mouse']);q=csv(paths['h01_qc']);h=csv(paths['h02_metrics'])
    q=q[(q.stain=='ORO') & (q.control.astype(str).str.lower()=='false')]
    for a,name in [(f,'H03A field'),(q,'H01 public ORO'),(h,'H02')]:
        require(len(a)==92 and a.blind_id.is_unique,f'{name}: unexpected field count or duplicate ID')
    require(len(m)==46 and not m.duplicated(['blind_mouse','mag']).any(),'H03A mouse table count')
    for a in [q,h]:
        require(f[['blind_id','blind_mouse','mag']].sort_values('blind_id').reset_index(drop=True).equals(a[['blind_id','blind_mouse','mag']].sort_values('blind_id').reset_index(drop=True)), 'Blinded field identities differ across stages')
    require(f.decision.eq('provisional_accept').all() and f.action.eq('auto').all(),'Unreviewed overrides or exclusions')
    require(f.mag.value_counts().to_dict()=={200:69,50:23} and f.blind_mouse.nunique()==23,'Unexpected sample sizes')
    require((f.frame_pixels==1891200).all(),'Frame area mismatch')
    require((f.roi_pixels>0).all() and (f.roi_pixels<=f.outer_roi_pixels).all() and (f.outer_roi_pixels<=f.frame_pixels).all(),'Invalid ROI denominator')
    h=h.set_index('blind_id')
    for k in RULES:
        for denom,(dcol,suf) in DENOMS.items():
            ncol=f'{k}_{suf}';pcol=f'{k}_{denom}_pct'
            require(((f[ncol]>=0)&(f[ncol]<=f[dcol])).all(),f'Invalid {k} counts')
            require(np.allclose(100*f[ncol]/f[dcol],f[pcol],atol=1e-10,rtol=1e-10),f'{pcol} inconsistent with pixel counts')
        require(np.array_equal(f[f'{k}_frame_positive_pixels'].to_numpy(),h.loc[f.blind_id,f'{k}_pixels'].to_numpy()),f'Original H02 stain counts differ: {k}')
    require((f.HSV_S40_frame_positive_pixels==f.HSV_S40_roi_pixels).all(),'Strong stain pixels excluded; reviewed result differs')
    rows=[]
    for (mid,mag),v in f.groupby(['blind_mouse','mag'],sort=True):
        require(len(v)==(3 if mag==200 else 1),f'Field count: {mid}, {mag}')
        r={'blind_mouse':mid,'mag':int(mag),'n_fields':len(v),'flagged_fields':int(v['flags'].ne('').sum())}
        for denom,(dcol,suf) in DENOMS.items():
            r[dcol]=int(v[dcol].sum())
            for k in RULES:r[f'{k}_{denom}_pct']=100*int(v[f'{k}_{suf}'].sum())/r[dcol]
        for k in RULES:r[k+'_mean_field_pct']=float(v[k+'_roi_pct'].mean())
        r['HSV_S40_field_min_pct']=float(v.HSV_S40_frame_pct.min());r['HSV_S40_field_max_pct']=float(v.HSV_S40_frame_pct.max())
        rows.append(r)
    a=pd.DataFrame(rows);a=a.merge(m,on=['blind_mouse','mag'],suffixes=('','_archived'),validate='one_to_one')
    for k in RULES:
        for suf in ('frame_pct','roi_pct','outer_only_pct','mean_field_pct'):
            col=f'{k}_{suf}';require(np.allclose(a[col],a[col+'_archived'],rtol=1e-10,atol=1e-10),'Animal aggregation replay differs '+col)
    require(a.n_fields.eq(a.accepted_fields).all() and a.n_fields.eq(a.expected_fields).all() and a.roi_pixels.eq(a.roi_pixels_archived).all(),'Archived mouse totals differ')
    a=pd.DataFrame(rows);p=a[a.mag==200];secondary=a[a.mag==50]
    corr=stats.spearmanr(p[PRIMARY],p.HSV_S40_roi_pct).statistic
    require(abs(corr-1)<1e-12,'Reviewed rank invariance not reproduced')
    report={'blinded_fields':len(f),'blinded_mice':a.blind_mouse.nunique(),'mouse_200X_roi_frame_spearman':float(corr),
            '200X_max_absolute_roi_frame_difference_pp':float(abs(p[PRIMARY]-p.HSV_S40_roi_pct).max()),
            '50X_max_absolute_roi_frame_difference_pp':float(abs(secondary[PRIMARY]-secondary.HSV_S40_roi_pct).max()),
            'cross_magnification_auto_roi_spearman':float(stats.spearmanr(a.pivot(index='blind_mouse',columns='mag',values='HSV_S40_roi_pct')[200],a.pivot(index='blind_mouse',columns='mag',values='HSV_S40_roi_pct')[50]).statistic),
            'provenance':provenance}
    return f,a,report

def unblind(h01,f,a,report):
    path=h01/'private_keep_on_EPYC/image_manifest.csv';report['provenance']['h01_manifest']=verified(path,'h01_manifest')
    v=csv(path);v=v[(v.stain=='ORO') & (v.control.astype(str).str.lower()=='false')].copy()
    require(len(v)==92 and v.status.eq('OK').all(),'Private manifest ORO counts/status differ')
    require(v.blind_id.is_unique,'Duplicate private image ID')
    require(f[['blind_id','blind_mouse','mag']].sort_values('blind_id').reset_index(drop=True).equals(v[['blind_id','blind_mouse','mag']].sort_values('blind_id').reset_index(drop=True)),'Private/public mapping differs')
    keys=v[['blind_mouse','cohort','mouse','group']].drop_duplicates()
    require(len(keys)==23 and keys.blind_mouse.is_unique and not keys.duplicated(['cohort','mouse']).any(),'Unblinding map invalid')
    actual={k:sorted(g.mouse.tolist()) for k,g in keys.groupby(['cohort','group'])}
    require(actual==EXPECTED,f'Unexpected treatment identities: {actual}')
    d=a.merge(keys,on='blind_mouse',validate='many_to_one')
    # Only share blind mouse ID, cohort and group; no original paths or file names.
    d=d.drop(columns='mouse').sort_values(['mag','cohort','group','blind_mouse'],ascending=[False,True,True,True]);
    return d, f.merge(keys.drop(columns='mouse'),on='blind_mouse',validate='many_to_one')

def exact_rank(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float);n=len(x);m=len(y);r=stats.rankdata(np.r_[x,y]);u=float(r[:n].sum()-n*(n+1)/2);center=n*m/2
    vals=[float(r[list(ix)].sum()-n*(n+1)/2) for ix in itertools.combinations(range(n+m),n)]
    p=sum(abs(t-center)>=abs(u-center)-1e-12 for t in vals)/len(vals)
    return u,float(p),2*u/(n*m)-1,len(vals)
def welch_linear(arrays,coefs):
    means=np.array([np.mean(x) for x in arrays]);cs=np.array(coefs,float);v=np.array([np.var(x,ddof=1)/len(x) for x in arrays])*cs**2
    estimate=float(cs@means);se=float(np.sqrt(v.sum()));den=float(sum(z*z/(len(x)-1) for z,x in zip(v,arrays)))
    if se==0:return estimate,estimate,estimate,None,None,0.0
    df=float(v.sum()**2/den);t=stats.t.ppf(.975,df);p=float(2*stats.t.sf(abs(estimate)/se,df));return estimate,estimate-t*se,estimate+t*se,df,p,se

def holm(values):
    values=np.asarray(values,float);out=np.full(len(values),np.nan);idx=np.flatnonzero(np.isfinite(values));order=idx[np.argsort(values[idx])];running=0.
    for rank,i in enumerate(order):running=max(running,(len(order)-rank)*values[i]);out[i]=min(1.,running)
    return out

def contrasts(d,mag,metric):
    rows=[];v=d[d.mag==mag]
    for c in COHORTS:
        for g in ('CH','NH'):
            x=v[(v.cohort==c)&(v.group=='HH')][metric].to_numpy();y=v[(v.cohort==c)&(v.group==g)][metric].to_numpy();u,p,rb,nperm=exact_rank(x,y);e,lo,hi,df,wp,se=welch_linear([x,y],[1,-1]);
            rows.append(dict(mag=mag,endpoint=metric,cohort=c,contrast='HH-'+g,n_HH=len(x),n_control=len(y),mean_HH=float(x.mean()),mean_control=float(y.mean()),median_HH=float(np.median(x)),median_control=float(np.median(y)),mean_diff_pp=e,median_diff_pp=float(np.median(x)-np.median(y)),CI95_low_pp=lo,CI95_high_pp=hi,U_HH=u,rank_biserial=rb,exact_rank_p=p,permutations=nperm,welch_df=df,welch_p=wp))
    t=pd.DataFrame(rows);t['holm_within_endpoint_4']=holm(t.exact_rank_p);return t

def timing(d,mag,metric):
    v=d[d.mag==mag];out=[]
    for g in ('CH','NH'):
        arr=[v[(v.cohort==c)&(v.group==gg)][metric].to_numpy() for c in COHORTS for gg in ('HH',g)]
        est,lo,hi,df,p,se=welch_linear(arr,[1,-1,-1,1]);out.append(dict(mag=mag,endpoint=metric,contrast='early-minus-late HH-'+g,early_diff_pp=arr[0].mean()-arr[1].mean(),late_diff_pp=arr[2].mean()-arr[3].mean(),interaction_pp=est,CI95_low_pp=lo,CI95_high_pp=hi,welch_SE=se,welch_df=df,welch_p=p))
    t=pd.DataFrame(out);t['holm_within_endpoint_2']=holm(t.welch_p);return t

def figures(d,pr,ti,out):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42})
    colors={'HH':'#376994','CH':'#C27C36','NH':'#81858C'};labels={'HH':'HFD-IgG','CH':'Chow-IgG','NH':'PBS'}
    fig,axs=plt.subplots(1,2,figsize=(9,4.1),layout='constrained')
    for ax,mag,metric,letter,title in zip(axs,[200,50],[PRIMARY,SUPPORT],['A','B'],['200× | fixed frame (primary)','50× | exterior-only ROI (supporting)']):
        v=d[d.mag==mag];ax.set_title(f'{letter}  {title}',loc='left',fontweight='bold');xs=[];ticks=[]
        for ci,c in enumerate(COHORTS):
            for gi,g in enumerate(GROUPS):
                x=ci*4+gi;y=v[(v.cohort==c)&(v.group==g)][metric].to_numpy();j=np.linspace(-.12,.12,len(y));ax.scatter(x+j,y,c=colors[g],s=28,edgecolor='white',linewidth=.5,zorder=3);ax.plot([x-.23,x+.23],[y.mean()]*2,c='black',lw=1.5,zorder=4);xs.append(x);ticks.append(f'{labels[g]}\n(n={len(y)})')
            ax.text(ci*4+1,1.015,c.capitalize()+' transfer',transform=ax.get_xaxis_transform(),ha='center',fontsize=9)
        ax.set_xticks(xs,ticks,fontsize=8);ax.set_ylabel('Strong ORO-positive area (%)');ax.set_ylim(0,max(v[metric])*1.2);ax.grid(axis='y',alpha=.2);ax.axvline(3,color='#bbbbbb',lw=.7,ls='--')
    for ext in ('png','svg'):fig.savefig(out/f'Figure_5_ORO_animal_level.{ext}',dpi=300,facecolor='white',bbox_inches='tight')
    plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(9,3.3),layout='constrained')
    for ax,t,point,lab in [(axs[0],pr,'mean_diff_pp','Within-cohort HH minus control'),(axs[1],ti,'interaction_pp','Early minus late treatment contrast')]:
        yy=np.arange(len(t))[::-1];
        for i,r in enumerate(t.itertuples(index=False)):
            e=getattr(r,point);ax.errorbar(e,yy[i],xerr=[[max(0,e-r.CI95_low_pp)],[max(0,r.CI95_high_pp-e)]],fmt='o',color='#376994',capsize=3)
        ax.axvline(0,c='gray',ls='--');ax.set_yticks(yy,[f'{r.cohort.capitalize()} {r.contrast}' for r in t.itertuples()] if 'cohort' in t.columns else t.contrast.str.replace('early-minus-late ','').tolist());ax.set_title(lab,fontsize=10);ax.set_xlabel('Mean difference (percentage points)\n95% unadjusted Welch CI');ax.grid(axis='x',alpha=.2)
    for ext in ('png','svg'):fig.savefig(out/f'ORO_effect_sizes.{ext}',dpi=300,facecolor='white',bbox_inches='tight')
    plt.close(fig)

def run(h01,h02,h03a,out,check):
    f,a,report=load_blinded(h01,h02,h03a)
    if check:
        print(json.dumps(report,indent=2));print('PASS_BLINDED_VALIDATION; no private manifest read');return
    require(out is not None,'--out required for full analysis');out=out.resolve()
    require(not out.exists(),'Output exists; use NEW directory')
    require(not any(p.resolve()==out or p.resolve() in out.parents for p in (h01,h02,h03a)),'Output must be outside source directories')
    d,fd=unblind(h01,f,a,report);out.mkdir(parents=True);rev=out/'review';rev.mkdir()
    (rev/'analysis_plan.json').write_text(json.dumps(PLAN,indent=2)+'\n');d.to_csv(rev/'animal_metrics.csv',index=False);fd.to_csv(rev/'field_metrics.csv',index=False)
    primary=contrasts(d,200,PRIMARY);interaction=timing(d,200,PRIMARY)
    primary.to_csv(rev/'primary_contrasts.csv',index=False);interaction.to_csv(rev/'timing_contrasts.csv',index=False)
    alt=[];it=[];summary=[]
    for mag in (200,50):
        for k in RULES:
            for den in DENOMS:
                metric=f'{k}_{den}_pct';alt.append(contrasts(d,mag,metric));it.append(timing(d,mag,metric))
                for (c,g),v in d[d.mag==mag].groupby(['cohort','group']):
                    y=v[metric].to_numpy();summary.append(dict(mag=mag,endpoint=metric,cohort=c,group=g,n=len(y),mean=y.mean(),SD=y.std(ddof=1),SEM=y.std(ddof=1)/np.sqrt(len(y)),median=np.median(y),minimum=y.min(),maximum=y.max()))
    pd.concat(alt,ignore_index=True).to_csv(rev/'sensitivity_contrasts.csv',index=False);pd.concat(it,ignore_index=True).to_csv(rev/'sensitivity_timing.csv',index=False);pd.DataFrame(summary).to_csv(rev/'group_summary.csv',index=False)
    figures(d,primary,interaction,rev)
    report.update(status='PASS_ANIMAL_LEVEL_REANALYSIS_REVIEW_REQUIRED',version=VERSION,script_sha256=sha(Path(__file__)),primary=PRIMARY,supporting_50X=SUPPORT,field_exclusions=0,group_n={c:{g:len(EXPECTED[(c,g)]) for g in GROUPS} for c in COHORTS},primary_contrasts=json.loads(primary.to_json(orient='records')),timing_contrasts=json.loads(interaction.to_json(orient='records')))
    (rev/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');(out/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    (rev/'README.txt').write_text('Review version. Primary: 200X fixed-frame HSV_S40, locked from blinded QC. 50X exterior-only supportive. Dots=mice; black bars=means. Holm correction across four primary treatment contrasts, two timing contrasts separately. Sensitivity p values descriptive; not additional discoveries. H&E not analyzed. No paths in public outputs. See analysis_plan.json.\n')
    with zipfile.ZipFile(out/'H04_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(rev.iterdir()):z.write(p,p.name)
    print(primary[['cohort','contrast','mean_diff_pp','CI95_low_pp','CI95_high_pp','exact_rank_p','holm_within_endpoint_4']].to_string(index=False));print(interaction.to_string(index=False));print('Upload:',out/'H04_review.zip')

def self_test():
    u,p,rb,n=exact_rank([1,2,3,4],[5,6,7,8]);require(u==0 and abs(p-2/70)<1e-12 and rb==-1 and n==70,'Exact rank test failed')
    u,p,rb,n=exact_rank([1,1],[1,1]);require(p==1 and rb==0,'Ties test failed')
    require(np.allclose(holm([.01,.04,.03,.4]),[.04,.09,.09,.4]),'Holm test failed')
    e,lo,hi,df,p,se=welch_linear([[1,2,3],[4,5,6]],[1,-1]);r=stats.ttest_ind([1,2,3],[4,5,6],equal_var=False);require(abs(p-r.pvalue)<1e-12 and lo<e<hi,'Welch test failed')
    e,*_=welch_linear([[1,2,3],[4,5,6],[2,3,4],[3,4,5]],[1,-1,-1,1]);require(e==-2,'Timing contrast failed')
    print('PASS self-test: exact ranks with ties, Holm, Welch, difference of contrasts')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--h01-dir',type=Path);p.add_argument('--h02-dir',type=Path);p.add_argument('--h03a-dir',type=Path);p.add_argument('--out',type=Path);p.add_argument('--check-blinded',action='store_true');p.add_argument('--self-test',action='store_true');a=p.parse_args()
    if a.self_test:self_test();return
    if not all((a.h01_dir,a.h02_dir,a.h03a_dir)):p.error('Specify --h01-dir, --h02-dir and --h03a-dir')
    if not a.check_blinded and a.out is None:p.error('Full analysis requires --out')
    run(a.h01_dir,a.h02_dir,a.h03a_dir,a.out,a.check_blinded)
if __name__=='__main__':main()
