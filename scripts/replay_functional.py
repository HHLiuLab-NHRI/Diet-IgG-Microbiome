#!/usr/bin/env python3
"""Replay processed functional predictions and targeted chromosome evidence."""
from pathlib import Path
from itertools import product
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.stats import binomtest
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data/functional'; G=ROOT/'data/genome'
OUT=ROOT/'results/functional'
LEAD='919e5f02e13f954c6d412316289030c7'
KO=['K00703','K00688','K16149','K00700','K22451','K00705']
EC=['2.4.1.18','2.4.1.25']
ACID={'L-LDH':['1.1.1.27'],'D-LDH':['1.1.1.28'],'PTA-ACK':['2.3.1.8','2.7.2.1'],'PFL-ACT':['2.3.1.54','1.97.1.4'],'FRD':['1.3.5.4'],'PTB-BUK':['2.3.1.19','2.7.2.7']}
def read(p,idx=None):return pd.read_csv(p,sep='\t',index_col=idx)
def need(cond,msg):
    if not cond: raise ValueError(msg)
def close(a,b,msg,atol=1e-10):need(np.allclose(a,b,rtol=1e-9,atol=atol,equal_nan=True),msg)
def holm(p):
    p=np.asarray(p);idx=np.argsort(p);v=np.minimum(1,np.maximum.accumulate(p[idx]*np.arange(len(p),0,-1)));out=np.empty(len(p));out[idx]=v;return out
def stats(v):
    v=np.asarray(v);need(len(v)==12,'Expected 12 paired mice');s=np.asarray(list(product([-1,1],repeat=len(v))));obs=abs(v.sum());p=np.mean(np.abs(s@v)>=obs-1e-12); nz=v[v!=0];return float(p),float(binomtest(int((nz>0).sum()),len(nz)).pvalue) if len(nz) else 1.0
def paired(df):
    w=df[df.week.isin([0,6])].pivot(index=['mouse','group'],columns='week',values=['community','lead','other']);need(w.shape==(12,6) and not w.isna().any().any(),'Invalid pairing');d=w['community'][6]-w['community'][0];p,sign=stats(d);return {'n_pairs':12,'community_W0':w['community'][0].mean(),'community_W6':w['community'][6].mean(),'lead_W0':w['lead'][0].mean(),'lead_W6':w['lead'][6].mean(),'other_W0':w['other'][0].mean(),'other_W6':w['other'][6].mean(),'p':p,'sign_p':sign}
def values(n,v,meta):
    need(n.index.is_unique and v.index.equals(n.index) and n.columns.is_unique and (n.sum()>0).all(),'Invalid normalized count axes');w=n.div(n.sum(),axis=1).mul(v,axis=0);z=pd.DataFrame({'community':w.sum(),'lead':w.loc[LEAD],'other':w.drop(index=LEAD).sum()});z=z.join(meta.rename(columns={'MouseID':'mouse','Week':'week'}));need(not z.isna().any().any(),'Metadata mismatch');return z.reset_index(names='sample')
def main():
    m=read(ROOT/'docs/functional-source-manifest.tsv')
    for r in m.itertuples():
        b=(ROOT/r.path).read_bytes();need(len(b)==r.bytes and hashlib.sha256(b).hexdigest()==r.sha256,'Checksum mismatch: '+r.path)
    avail=read(D/'marker_availability.tsv');carrier=read(D/'positive_ASV_carriers.tsv');ref=read(D/'sample_contributions.tsv');summary=read(D/'W0_W6_summary.tsv');records=[];results=[];acids=[];acid_samples=[]
    for cohort in ['early','late']:
        meta=read(D/f'{cohort}_metadata.tsv',0); matrices={t:read(D/f'{cohort}_{t}_normalized_ASVs.tsv',0) for t in ['KO','EC']};pred={}
        for r in avail[avail.cohort.eq(cohort)].itertuples():
            t=r.trait;marker=r.marker;n=matrices['EC' if t=='EC' else 'KO'];c=carrier[(carrier.cohort==cohort)&(carrier.trait==t)&(carrier.marker==marker)];need(r.available and len(c)==r.positive_retained_ASVs and c.ASV.is_unique and set(c.ASV)<=set(n.index),'Carrier availability mismatch');v=c.set_index('ASV').predicted_value.reindex(n.index,fill_value=0);need(v[LEAD]==r.lead_copies,'Lead prediction mismatch');pred[t,marker]=v
            z=values(n,v,meta);old=ref[(ref.cohort==cohort)&(ref.trait==t)&(ref.marker==marker)].set_index('sample').loc[z['sample']];close(z[['community','lead','other']],old[['community','lead','other']],f'Archived contributions {cohort} {marker}');z=z.assign(cohort=cohort,trait=t,marker=marker);records.append(z)
            if cohort=='late':
                q=paired(z);q.update(trait=t,marker=marker);old=summary[(summary.trait==t)&(summary.marker==marker)].iloc[0];close([q[k] for k in ['community_W0','community_W6','lead_W0','lead_W6','other_W0','other_W6']],[old[k] for k in ['community_W0','community_W6','lead_W0','lead_W6','other_W0','other_W6']],f'Archived means {marker}');results.append(q)
        for a,b,k in [('K16149','K00700','branching'),('K22451','K00705','chain_transfer')]:
            x=pred['KO',a];y=pred['KO',b];close(pred['KO_pair_sum',k+'_sum'],x+y,'KO sum');close(pred['KO_pair_max',k+'_max'],np.maximum(x,y),'KO max');close(pred['KO_pair_presence',k+'_presence'],((x+y)>0).astype(int),'KO presence')
        n=matrices['EC'];g=read(D/f'{cohort}_EC_panel_copies.tsv',0).loc[n.index];e=read(D/f'{cohort}_EC_community_panel.tsv',0);e.index=e.index.str.removeprefix('EC:');close((g.T@n).loc[e.index,e.columns],e,'Original EC community matrix reconstruction',1e-7)
        if cohort=='late':
            for label,cols in ACID.items():
                z=values(n,g[cols].min(axis=1),meta);z=z.assign(marker=label);acid_samples.append(z);q=paired(z);q['marker']=label;acids.append(q)
    res=pd.DataFrame(results);main=res.set_index(['trait','marker']).loc[[('KO',k) for k in KO]+[('EC',k) for k in EC]].reset_index();main['holm_p']=holm(main.p);close(main.p,[2,70,8,380,8,2,610,22]/np.array(4096),'Figure 4 raw P');close(main.holm_p,[16,210,48,760,48,16,760,88]/np.array(4096),'Figure 4 Holm P');acid=pd.DataFrame(acids);acid['holm_p']=holm(acid.p);acid['holm_sign_p']=holm(acid.sign_p);check=acid.set_index('marker').loc[['PTA-ACK','FRD']];close(check.p,[12,330]/np.array(4096),'S2 raw P');close(check.holm_p,[60,660]/np.array(4096),'S2 Holm P')
    # Counts from every reported HMMER hit, using archived adaptive thresholds and score type.
    comp=read(G/'Figure4A_comparison.tsv');profiles=read(G/'profile_manifest.tsv').set_index('ko');hits=read(G/'all_reported_hits.tsv');need(hits[['ko','orf']].duplicated().sum()==0,'Duplicate reported ORF');hitset={}
    for k,r in profiles.iterrows():
        h=hits[hits.ko==k];need(len(h)==r.reported_orfs,'Reported hit count mismatch');col='full_score' if r.score_type=='full' else 'domain_score';passed=set(h.loc[h[col]>=r.threshold,'orf']);need(len(passed)==r.passing_orfs,'Threshold count mismatch');hitset[k]=passed
        # Independently reconstruct passes from original domain-table rows.
        raw=[l.split() for l in (G/'hmmer'/f'{k}.domtblout').read_text().splitlines() if l.strip()];score_index=7 if r.score_type=='full' else 13;rawpass={l[0] for l in raw if float(l[score_index])>=r.threshold};need(rawpass==passed,'Raw HMMER threshold mismatch '+k)
    for r in comp.itertuples():
        need(len(hitset[r.ko])==r.chromosome_threshold_passing_ORFs,'Figure 4A genome count mismatch');need(len(hitset[r.ko])==r.PICRUSt2_predicted_copies,'Figure 4A copy count mismatch')
        for cohort in ['early','late']:
            a=avail[(avail.cohort==cohort)&(avail.trait=='KO')&(avail.marker==r.ko)];
            if len(a):need(a.iloc[0].lead_copies==r.PICRUSt2_predicted_copies,'Figure 4A ASV copy mismatch')
    seq=''.join(l.strip() for l in (G/'contig_1503.fna').read_text().splitlines() if not l.startswith('>'));need(len(seq)==2359927,'Chromosome length mismatch');proteins=sum(l.startswith('>') for l in (G/'contig_1503.prodigal.faa').read_text().splitlines());need(proteins==2158,'ORF count mismatch');focus=read(G/'focus_integrated.tsv');locus=focus[focus.orf.isin([f'contig_1503_{i}' for i in range(1042,1049)])];need(len(locus)==7 and locus.start.min()==1172095 and locus.end.max()==1183668,'Locus coordinates mismatch');db=read(G/'dbCAN_pass_hits.tsv');gh={i:set(db.loc[db.protein.eq(f'contig_1503_{i}'),'model']) for i in [1042,1046,1047]};need(all(any(f'GH57_{sub}' in x for x in gh[i]) for i,sub in [(1042,5),(1046,1),(1047,2)]),'GH57 subfamily support mismatch')
    OUT.mkdir(parents=True,exist_ok=True)
    for name,df in [('glucan_sample_contributions',pd.concat(records)),('glucan_summary',res),('figure4_tests',main),('organic_acid_sample_contributions',pd.concat(acid_samples)),('supplementary_figure2_tests',acid),('supplementary_figure1_locus',locus),('figure4a_comparison',comp)]:df.to_csv(OUT/f'{name}.tsv',sep='\t',index=False)
    print(main[['marker','p','holm_p']].to_string(index=False));print(acid[['marker','p','holm_p','holm_sign_p']].to_string(index=False));print('PASS: processed functional replay and archived HMM threshold audit')
if __name__=='__main__':main()
