#!/usr/bin/env python3
"""Independent panel-content renderings; approved PNGs/PPTX remain authoritative artwork."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow
from scipy.special import gammaln
from scipy import stats

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data'; F=D/'figures'; P=F/'panel_inputs'; S=D/'supplementary'; R=ROOT/'results'
GROUPS=['HH','CH','NH']; LABELS=dict(zip(GROUPS,['HFD-IgG','chow-IgG','PBS'])); COLORS=dict(zip(GROUPS,['#305D80','#B17E37','#85878A']))
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.alpha':.20,'axes.axisbelow':True,'figure.dpi':120})
def read(p): return pd.read_csv(p,sep='\t' if p.suffix=='.tsv' else ',')
def group(x):return str(x)[-2:]
def normgroup(x):return {'HFD-IgG':'HH','chow-IgG':'CH','PBS':'NH'}.get(x,x)
def panel(ax,title,y=None):
    ax.set_title(title,loc='left',fontweight='bold',fontsize=11)
    if y:ax.set_ylabel(y)
def points(ax,d,g,y,positions=None,open_=False):
    positions=range(3) if positions is None else positions
    for i,k in zip(positions,GROUPS):
        v=d.loc[d[g].eq(k),y].dropna().to_numpy(float); assert len(v)
        x=i+np.linspace(-.07,.07,len(v));ax.scatter(x,v,s=30,edgecolors=COLORS[k],facecolors='none' if open_ else COLORS[k],zorder=3)
        ax.hlines(v.mean(),i-.13,i+.13,color=COLORS[k],lw=2)
def longitudinal(ax,d,g,x,y,mouse=None,sem=False):
    for k in GROUPS:
        z=d[d[g].eq(k)]
        if z.empty:continue
        if mouse:
            for _,v in z.groupby(mouse):ax.plot(v[x],v[y],color=COLORS[k],alpha=.23,lw=.8)
        v=z.groupby(x)[y].agg(['mean','sem']).sort_index()
        ax.errorbar(v.index,v['mean'],yerr=v['sem'] if sem else None,marker='o',lw=1.6,color=COLORS[k],label=LABELS[k])
def save(fig,name,out):
    fig.suptitle(name+' — independent content replay',fontweight='bold');fig.savefig(out/(name.replace(' ','_')+'.png'),dpi=180,bbox_inches='tight');plt.close(fig)
def check_repo_sources():
    # Publication runs must cross-check the compact plotting inputs with original committed data.
    f=D/'microbiome'/'figure1'; m=read(P/'figure1_model_summary.tsv');c=read(P/'figure1_concordance.tsv')
    if f.exists():
        w=read(f/'reference_wild.tsv');s=read(f/'reference_scalar.tsv');q=read(f/'reference_concordance.tsv').iloc[:2]
        np.testing.assert_allclose(m.partial_R2,w.original_partial_R2,rtol=0,atol=1e-12);np.testing.assert_allclose(m.wild_holm,w.Holm_two_native_wild,rtol=0,atol=1e-12)
        np.testing.assert_allclose(m[['estimate','CI95_low','CI95_high']],s[['estimate','CI95_low','CI95_high']],rtol=0,atol=1e-12)
        np.testing.assert_allclose(c[['estimate','CI95_low','CI95_high']],q[['estimate','CI95_low','CI95_high']],rtol=0,atol=1e-12)
    f=D/'microbiome'/'figure3'; q=read(P/'figure3_richness.tsv').set_index('mouse')
    if f.exists():
        def richness(v):
            N=v.sum();n=13084;k=v[v>0];a=np.ones(len(k));ok=N-k>=n
            a[ok]=-np.expm1(gammaln(N-k[ok]+1)-gammaln(N-k[ok]-n+1)-gammaln(N+1)+gammaln(N-n+1));return a.sum()
        for label,file in [('bead','bead_counts.tsv'),('total','paired_total_counts.tsv')]:
            a=pd.read_csv(f/file,sep='\t',index_col=0).apply(lambda v:richness(v.to_numpy()))
            np.testing.assert_allclose(q[label],a.loc[q.index],rtol=0,atol=1e-7)
    return {'figure1_committed_reference_crosscheck':(D/'microbiome'/'figure1').exists(),'figure3_committed_counts_crosscheck':f.exists()}
def main(out, allow_staged=False):
    out.mkdir(parents=True,exist_ok=True);checks=check_repo_sources();
    if not allow_staged and not all(checks.values()): raise ValueError('Full checkout required; use --allow-staged only for standalone rendering smoke test.')
    m=read(P/'figure1_model_summary.tsv');c=read(P/'figure1_concordance.tsv');fig,ax=plt.subplots(1,3,figsize=(13,4),layout='constrained');y=np.arange(2)
    ax[0].barh(y,m.partial_R2*100,color=['#327F75','#305D80']);ax[0].set_yticks(y,m.matrix);ax[0].invert_yaxis();panel(ax[0],'A  Strain-by-diet interaction');ax[0].set_xlabel('Partial R² (%)')
    for i,r in m.iterrows():ax[0].text(r.partial_R2*100+.2,i,f'{r.partial_R2*100:.1f}%\nHolm P={r.wild_holm:g}',va='center',fontsize=8)
    ax[0].set_xlim(0,24);ax[1].errorbar(m.estimate,y,xerr=[m.estimate-m.CI95_low,m.CI95_high-m.estimate],fmt='o',color='#305D80');ax[1].axvline(0,color='gray',ls='--');ax[1].set_yticks(y,m.matrix);ax[1].invert_yaxis();panel(ax[1],'B  Community drift');ax[1].set_xlabel('Interaction contrast (Bray–Curtis)')
    ax[2].errorbar(c.week,c.estimate,yerr=[c.estimate-c.CI95_low,c.CI95_high-c.estimate],fmt='o-',color='#327F75');ax[2].set_xticks(c.week);panel(ax[2],'C  Cross-strain concordance','Spearman ρ');ax[2].set_xlabel('Weeks of HFD');save(fig,'Figure 1',out)
    a=read(S/'S1_serum_and_fecal_IgG.csv');a['group']=a.treatment.map(normgroup);fig,ax=plt.subplots(3,1,figsize=(9,9),layout='constrained',gridspec_kw={'height_ratios':[.7,1.5,1]});panel(ax[0],'A  Weekly dosing: HFD-IgG, chow-IgG or PBS')
    for i,(start,end,k) in enumerate([(0,8,'Early'),(6,14,'Delayed')]):ax[0].hlines(i,start,end,color='#80649B',lw=3);ax[0].scatter([start,end],[i,i],color='#80649B',s=12);ax[0].text(end+.2,i,'Sacrifice',va='center',fontsize=9)
    ax[0].set(yticks=[0,1],yticklabels=['Early','Delayed'],xlim=(-.3,15.5),xticks=range(0,15,2));ax[0].invert_yaxis();ax[0].set_xlabel('Weeks on HFD (schematic)')
    cols=[f'serum_IgG_week_{w}_ug_per_mL' for w in range(9)];b=a[(a.cohort=='early')&a.group.ne('NH')].melt(id_vars=['mouse_id','group'],value_vars=cols,var_name='time',value_name='value');b['week']=b.time.str.extract(r'week_(\d+)').astype(int);b=b.sort_values(['mouse_id','week']);longitudinal(ax[1],b,'group','week','value','mouse_id',True);panel(ax[1],'B  Longitudinal serum IgG','µg/mL');ax[1].legend()
    for j,k in enumerate(['early','delayed']):points(ax[2],a[a.cohort==k],'group','fecal_IgG_ng_per_mg_feces',np.arange(3)+j*4,open_=bool(j))
    ax[2].set_xticks([1,5],['Early: week 8','Delayed: week 14']);panel(ax[2],'C  Endpoint fecal IgG','ng/mg feces');save(fig,'Figure 2',out)
    r=read(P/'figure3_richness.tsv');r['group']=r.mouse.map(group);l=read(S/'S2_ASV_longitudinal.csv');l['g']=l.group.map(normgroup);a=read(S/'S3_mouse_matched.csv');a['group']=a['Treatment'].map(normgroup);fig,ax=plt.subplots(2,2,figsize=(9,8),layout='constrained');ax=ax.ravel();points(ax[0],r,'group','ratio');panel(ax[0],'A  Bead-to-total richness ratio','Expected richness ratio');points(ax[1],a,'group','Log2 bead-to-total representation');panel(ax[1],'B  Candidate ASV bead-to-total ratio','log₂ ratio')
    for j,k in enumerate(['C','D'],2):
        z=l[l.panel.eq(k)];
        for _,v in z.groupby('mouse'):ax[j].plot(v.week,v.rel_pct,'o-',lw=1,color=COLORS[v.g.iloc[0]],alpha=.7)
        panel(ax[j],f'{k}  '+('Delayed transfer: before IgG' if k=='C' else 'Early transfer: during treatment'),'Candidate ASV (%)');ax[j].set_xlabel('Weeks of HFD');ax[j].set_xticks(sorted(z.week.unique()))
    for q in ax[:2]:q.set_xticks(range(3),[LABELS[k] for k in GROUPS])
    save(fig,'Figure 3',out)
    # Figure 4: validated archived predictions, plus explicit qualitative genomic route evidence.
    f=read(D/'genome'/'Figure4A_comparison.tsv');av=read(D/'functional'/'marker_availability.tsv');tests=read(D/'functional'/'reference'/'figure4_tests.tsv');acid=read(D/'functional'/'reference'/'supplementary_figure2_tests.tsv');fig,ax=plt.subplots(2,2,figsize=(13,10),layout='constrained');ax=ax.ravel();
    order=['K00975','K00703','K00688','K16149','K00700','K22451','K00705','K02438'];f=f.set_index('ko').loc[order];tab=[[i,str(int(r.PICRUSt2_predicted_copies)),str(int(r.chromosome_threshold_passing_ORFs)) if r.chromosome_threshold_passing_ORFs else 'NC'] for i,r in f.iterrows()];tab.extend([['PTA–ACK','1','PTA-like + ACK'],['FRD (EC 1.3.5.4)','3','FRD + SDH-like']]);ax[0].axis('off');panel(ax[0],'A  Predicted and genome-based markers');t=ax[0].table(cellText=tab,colLabels=['Marker','Predicted copies','Chromosome evidence'],loc='center',cellLoc='center');t.auto_set_font_size(False);t.set_fontsize(9);t.scale(1,1.6)
    tab=[]
    for k in ['K16149','K00700','K22451','K00705']:
        q=av[(av.trait=='KO')&(av.marker==k)].set_index('cohort');tab.append([k]+[f'{int(q.loc[g,"positive_retained_ASVs"])}/{n}' for g,n in [('early',317),('late',290)]])
    ax[1].axis('off');panel(ax[1],'B  Positive predicted ASV carriers');t=ax[1].table(cellText=tab,colLabels=['Marker','Early','Delayed'],loc='center');t.scale(1,1.8)
    def bars(q,z,vertical=False,labels_pair=('Candidate ASV','Other ASVs')):
        labels=[];pos=[];lead=[];other=[]
        for i,r in z.reset_index(drop=True).iterrows():
            for j,w in enumerate(['W0','W6']):pos.append(i*3+j);lead.append(r['lead_'+w]);other.append(r['other_'+w]);labels.append(f'{r.marker} {w}' + (f' ({(r.community_W6/r.community_W0-1)*100:+.1f}%; adj. P={r.holm_p:.3g})' if w=='W6' else ''))
        if vertical:q.bar(pos,lead,color='#305D80',label=labels_pair[0]);q.bar(pos,other,bottom=lead,color='#BEC3CC',label=labels_pair[1]);q.set_xticks(pos,labels,rotation=30,ha='right');q.set_ylabel('Copies per genome equivalent');q.legend(fontsize=8)
        else:q.barh(pos,lead,color='#305D80',label=labels_pair[0]);q.barh(pos,other,left=lead,color='#BEC3CC',label=labels_pair[1]);q.set_yticks(pos,labels);q.invert_yaxis();q.set_xlabel('Copies per genome equivalent');q.legend(fontsize=8)
    bars(ax[2],tests[tests.trait.eq('KO')]);panel(ax[2],'C  Predicted α-glucan markers');bars(ax[3],tests[tests.trait.eq('EC')],labels_pair=('GH57-associated KO','Alternative KO'));panel(ax[3],'D  Predicted EC-level support');save(fig,'Figure 4',out)
    a=read(S/'S4_glycogen_full.csv');a['group']=a.treatment.map(normgroup);weeks=[0,1,2,3,5,7];cols=[f'week_{w}_baseline_normalized_ratio' for w in weeks];b=a.melt(id_vars=['mouse_id','group'],value_vars=cols,var_name='time',value_name='value');b['week']=b.time.str.extract(r'week_(\d+)').astype(int);b['value']*=100;np.testing.assert_allclose(np.sum((a[cols].to_numpy()[:,1:]+a[cols].to_numpy()[:,:-1])/2*np.diff(weeks),axis=1),a.normalized_AUC_ratio_times_week,rtol=0,atol=1e-10);fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained');longitudinal(ax[0],b[b.week>0].sort_values(['mouse_id','week']),'group','week','value','mouse_id',True);panel(ax[0],'A  Longitudinal fecal glycogen','% of baseline');ax[0].legend();ax[0].set_xlabel('Weeks after HFD initiation');points(ax[1],a,'group','normalized_AUC_ratio_times_week');ax[1].set_xticks(range(3),[LABELS[k] for k in GROUPS]);panel(ax[1],'B  Baseline-normalized AUC','Ratio × weeks');save(fig,'Figure 5',out)
    a=read(D/'histology'/'animal_metrics.csv');a=a[a.mag.eq(50)];fig=plt.figure(figsize=(10,12),layout='constrained');gs=fig.add_gridspec(5,6,height_ratios=[1.35,1,1,1,.12]);q=fig.add_subplot(gs[0,:]);panel(q,'A  Strong ORO-positive area at 50× (%)','ORO area (%)');
    for i,k in enumerate(['early','late']):points(q,a[a.cohort.eq(k)],'group','HSV_S40_outer_only_pct',np.arange(3)*2+i*.6,open_=bool(i))
    q.set_xticks(np.arange(3)*2+.3,[LABELS[k] for k in GROUPS]);q.text(.99,.98,'Filled: early; open: delayed',transform=q.transAxes,ha='right',va='top',fontsize=9)
    inner=gs[1:3,:].subgridspec(2,6,wspace=.03,hspace=.10)
    for i,k in enumerate('BCDE'):
        # 3 photos per panel, two adjacent panels per row.
        for j in range(3):
            q=fig.add_subplot(inner[i//2,(i%2)*3+j]);src=json.loads((D/'histology'/'representative'/'export_report.json').read_text()); name=next(r['export_png'] for r in src['panels'] if r['panel']==k+str(j+1));im=plt.imread(D/'histology'/'representative'/name);q.imshow(im);q.axis('off');q.set_title((k+'  ' if j==0 else '')+LABELS[GROUPS[j]],fontsize=8)
    a=read(S/'S3_mouse_matched.csv');a['group']=a.Treatment.map(normgroup);ys='ORO 50x area (%)';cols=['Bulk-fecal ASV relative abundance (%)','Bead-associated ASV relative abundance (%)','Log2 bead-to-total representation'];corr=read(D/'histology'/'reference_correlations.csv').iloc[:3]
    for i,x in enumerate(cols):
        q=fig.add_subplot(gs[3,i*2:i*2+2]);
        for k in GROUPS:
            z=a[a.group.eq(k)];q.scatter(z[x],z[ys],edgecolors=COLORS[k],facecolors='none' if k=='NH' else COLORS[k],s=25)
        panel(q,f'{"FGH"[i]}  ρ={corr.iloc[i].spearman_rho:.3f}; P={corr.iloc[i].p_exact:.4f}');q.set_xlabel(['Bulk-fecal ASV (%)','Bead-associated ASV (%)','log₂ bead/total'][i]);q.set_ylabel('ORO 50× (%)')
    fig.add_subplot(gs[4,:]).axis('off');fig.text(.5,-.018,'Original 50 µm annotations; physical calibration not independently verified.',ha='center',fontsize=8);save(fig,'Figure 6',out)
    a=read(R/'functional'/'supplementary_figure1_locus.tsv');fig,q=plt.subplots(figsize=(12,3),layout='constrained');panel(q,'Predicted ORFs 1042–1048 (genomic coordinates)');
    for _,r in a.iterrows():
        start,end=r.start,r.end;direction=1 if r.strand=='+' else -1;q.add_patch(FancyArrow(start if direction==1 else end,0,direction*(end-start),0,width=.4,head_width=.6,head_length=min(250,(end-start)/3),length_includes_head=True,color='#327F75' if pd.notna(r.KO_above_threshold) and str(r.KO_above_threshold).strip() else '#BFC3CC'));q.text((start+end)/2,.45,r.orf.split('_')[-1],ha='center',fontsize=8);q.text((start+end)/2,-.48,' / '.join([str(r.KO_above_threshold) if pd.notna(r.KO_above_threshold) else '', ', '.join(t.replace('.hmm','') for t in str(r.dbCAN_family_above_threshold).split(',') if 'GH57_' in t or 'GT5.' in t)]) .strip(' /'),ha='center',fontsize=8)
    q.set_xlim(a.start.min()-300,a.end.max()+300);q.set_ylim(-1,1);q.set_yticks([]);q.set_xlabel('Chromosome position (bp)');save(fig,'Supplementary Figure S1',out)
    fig,q=plt.subplots(figsize=(7,4),layout='constrained');bars(q,acid.set_index('marker').loc[['PTA-ACK','FRD']].reset_index(),True);panel(q,'Predicted organic-acid marker support');save(fig,'Supplementary Figure S2',out)
    a=read(D/'scfa'/'SCFA_raw.csv');a['sum_molar']=a.acetate/60.052+a.propionate/74.079+a.butyrate/88.106;fig,ax=plt.subplots(2,2,figsize=(9,7),layout='constrained');
    for i,(q,k) in enumerate(zip(ax.ravel(),['acetate','propionate','butyrate','sum_molar'])):longitudinal(q,a,'group','week',k);panel(q,f'{"ABCD"[i]}  '+('Total SCFAs' if k=='sum_molar' else k.capitalize()),'µmol/g dry feces' if k=='sum_molar' else 'µg/g dry feces');q.set_xticks([0,3,5,7]);q.set_xlabel('Weeks of HFD');q.legend(fontsize=8)
    save(fig,'Supplementary Figure S3',out)
    a=read(D/'histology'/'animal_metrics.csv');a=a[a.mag.eq(200)];fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained');q=ax[0,0];panel(q,'A  Strong ORO-positive area at 200× (%)','ORO area (%)')
    for i,k in enumerate(['early','late']):points(q,a[a.cohort.eq(k)],'group','HSV_S40_frame_pct',np.arange(3)*2+i*.6,open_=bool(i))
    q.set_xticks(np.arange(3)*2+.3,[LABELS[k] for k in GROUPS]);q.text(.99,.98,'Filled: early; open: delayed',transform=q.transAxes,ha='right',va='top',fontsize=8)
    a=read(S/'S3_mouse_matched.csv');a['group']=a.Treatment.map(normgroup);ys='ORO 200x fixed-frame area (%)';corr=read(D/'histology'/'reference_correlations.csv').iloc[3:]
    for i,(q,x) in enumerate(zip(ax.ravel()[1:],cols)):
        for k in GROUPS:
            z=a[a.group.eq(k)];q.scatter(z[x],z[ys],edgecolors=COLORS[k],facecolors='none' if k=='NH' else COLORS[k],s=25)
        panel(q,f'{"BCD"[i]}  ρ={corr.iloc[i].spearman_rho:.3f}; P={corr.iloc[i].p_exact:.4f}');q.set_xlabel(['Bulk-fecal ASV (%)','Bead-associated ASV (%)','log₂ bead/total'][i]);q.set_ylabel('ORO 200× (%)')
    save(fig,'Supplementary Figure S4',out)
    files=sorted(out.glob('*.png'));assert len(files)==10;checks.update({'status':'PASS_CONTENT_RENDER','figures':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files},'scope':'Independent content renderings; not pixel-identical approved artwork or independent inference.'});(out/'report.json').write_text(json.dumps(checks,indent=2)+'\n');print(json.dumps(checks,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,default=R/'figure_replay');p.add_argument('--allow-staged',action='store_true',help='Permit smoke test without committed model/count inputs');a=p.parse_args();main(a.out,a.allow_staged)
