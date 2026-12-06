#!/usr/bin/env python3
"""Replay blinded DSH04D point validation. No treatment key or parameter tuning."""
import argparse,csv,json,hashlib,math,zipfile,io
from pathlib import Path
from collections import Counter,defaultdict
ROOT=Path(__file__).resolve().parent.parent
STRATA={'green':4,'yellow':3,'small_pale':2,'remaining':3}
CLASSES=('vacuole','not_vacuole','nonparenchymal','uncertain')
MASKS=('eligible_reviewed','compact_reviewed','flagged_reviewed','raw_pale_reviewed','manual_exclusions')
def sha(b): return hashlib.sha256(b).hexdigest()
def canonical(d):return json.dumps(d,sort_keys=True,separators=(',',':')).encode()
def require(x,m):
    if not x:raise ValueError(m)
def rows(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def write(p,r):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
def main():
    p=argparse.ArgumentParser();p.add_argument('annotations',type=Path);p.add_argument('--points-dir',type=Path,default=ROOT/'results/DSH04D_5X_points');p.add_argument('--qc-zip',type=Path,default=ROOT/'results/DSH04C_5X_denominator_sensitivity/DSH04C_blinded_QC.zip');p.add_argument('--mask-dir',type=Path,default=ROOT/'results/DSH04C_5X_denominator_sensitivity/blinded_local/masks');p.add_argument('--output',type=Path,default=ROOT/'results/DSH04E_5X_point_validation');p.add_argument('--preview',action='store_true',help='Skip local mask-byte replay only for off-workstation preview');args=p.parse_args()
    d=args.points_dir;priv=d/'scoring_key_keep_local';ab=args.annotations.read_bytes();a=json.loads(ab);m=json.loads((d/'review_package/manifest.json').read_text());pr=json.loads((priv/'provenance.json').read_text());key=rows(priv/'point_scoring_key.csv');pop=rows(priv/'stratum_population.csv');rid=m['review_id'];require(sha(canonical({k:v for k,v in m.items() if k!='review_id'}))==rid==a['review_id']==pr['review_id'],'Review ID mismatch');require(a['schema']=='DSH04D_point_annotations_v1' and a['reviewer'].strip(),'Invalid annotations');require(pr['sampling']==STRATA,'Sampling counts changed');fields={f'L{i:02d}_5X_F01' for i in range(1,13)}
    points={r['id']:r for r in m['points']};answers=a['answers'];require(len(points)==len(key)==len(answers)==144 and set(points)==set(answers)=={r['id'] for r in key} and set(answers.values())<=set(CLASSES),'Incomplete or invalid points');require(len(pop)==48,'Population table length');pn={(r['field'],r['stratum']):(int(r['population_px']),int(r['sample_n'])) for r in pop};require(set(pn)=={(f,s) for f in fields for s in STRATA},'Population strata mismatch')
    with zipfile.ZipFile(args.qc_zip) as z:
        cb=z.read('blinded_5X_exclusion_QC.csv');ann=z.read('review_annotations.json');report=z.read('report.txt').decode();require('PASS_DSH04C_DENOMINATOR_SENSITIVITY' in report and 'Mode: EPYC authenticated original masks' in report,'Unauthenticated QC');require(sha(cb)==m['denominator_csv_sha256']==pr['denominator_csv_sha256'] and sha(ann)==m['source_annotation_sha256']==pr['annotation_sha256'],'Upstream hashes mismatch');qc={r['blind_field']:r for r in csv.DictReader(io.StringIO(cb.decode()))}
    for f in sorted(fields):
        r=qc[f];require(sha((d/'review_package/images'/f'{f}.png').read_bytes())==m['images'][f]==pr['mask_hashes'][f]['image'],f+' image hash mismatch');g=int(r['compact_after_px']);y=int(r['flagged_after_px']);raw=int(r['raw_pale_after_px']);e=int(r['reviewed_eligible_px']);require([pn[f,s][0] for s in STRATA]==[g,y,raw-g-y,e-raw],f+' population counts mismatch')
        if not args.preview:
            import numpy as np
            from PIL import Image
            ms={}
            for s in MASKS:
                path=args.mask_dir/f'{f}_{s}.png';require(sha(path.read_bytes())==pr['mask_hashes'][f][s],f+' '+s+' hash mismatch');v=np.asarray(Image.open(path));require(v.shape==(1200,1600) and np.isin(v,[0,255]).all(),'Invalid mask');ms[s]=v>0
            ee,gg,yy,rr,mm=(ms[s] for s in MASKS);strata={'green':gg,'yellow':yy,'small_pale':rr&~(gg|yy),'remaining':ee&~rr};require(not (mm&ee).any() and not ((rr|gg|yy)&~ee).any() and not (gg&yy).any() and not ((gg|yy)&~rr).any(),f+' mask partition mismatch')
            for s,v in strata.items():require(int(v.sum())==pn[f,s][0],f+' '+s+' population mismatch')
            for k in key:
                if k['field']==f:require(strata[k['stratum']][int(k['y']),int(k['x'])],k['id']+' stratum mismatch')
    seen=set();counts=Counter();ct=defaultdict(Counter);wt=defaultdict(Counter);joined=[]
    for r in key:
        i=r['id'];f=r['field'];s=r['stratum'];x=int(r['x']);y=int(r['y']);N,n=pn[f,s];w=N/n;require(points[i]==dict(id=i,field=f,x=x,y=y) and 0<=x<1600 and 0<=y<1200,'Coordinate mismatch');require((f,x,y) not in seen,'Duplicate coordinate');seen.add((f,x,y));require(n==STRATA[s]==int(r['sample_n']) and N==int(r['population_px']) and math.isclose(w,float(r['weight']),rel_tol=1e-12),'Weight mismatch');counts[f,s]+=1;v=answers[i];ct[s][v]+=1;wt[s][v]+=w;joined.append(dict(id=i,field=f,x=x,y=y,stratum=s,population_px=N,sample_n=n,weight=w,answer=v))
    require(all(counts[k]==n for k,(N,n) in pn.items()),'Unequal sampling')
    summary=[]
    for s in STRATA:
        n=sum(ct[s].values());N=sum(wt[s].values());summary.append(dict(stratum=s,sample_n=n,population_px=round(N),**{c:ct[s][c] for c in CLASSES},**{c+'_weighted_pct':100*wt[s][c]/N for c in CLASSES}))
    totals=Counter();
    for v in wt.values():totals.update(v)
    T=sum(totals.values());G=sum(wt['green'].values());Y=sum(wt['yellow'].values());TP=wt['green']['vacuole'];V=totals['vacuole'];U=totals['uncertain'];NP=totals['nonparenchymal'];R=wt['remaining']['vacuole'];require(T>0 and G>0 and V>0 and T>NP,'Zero denominator')
    metrics=dict(review_id=rid,reviewer=a['reviewer'],annotation_sha256=sha(ab),mode='preview_no_local_mask_replay' if args.preview else 'EPYC_mask_hash_and_point_replay',sample_n=len(joined),green_positive_predictive_value_unweighted=ct['green']['vacuole']/sum(ct['green'].values()),green_positive_predictive_value_area_weighted=TP/G,yellow_nonparenchymal_area_weighted=wt['yellow']['nonparenchymal']/Y,weighted_reference_vacuole_fraction_uncertain_as_nonvacuole=V/(T-NP),weighted_reference_vacuole_fraction_uncertain_as_vacuole=(V+U)/(T-NP),weighted_green_sensitivity_uncertain_as_nonvacuole=TP/V,weighted_green_sensitivity_uncertain_as_vacuole=TP/(V+U),remaining_stratum_weighted_vacuole_px=R,remaining_stratum_fraction_of_weighted_vacuole_px=R/V,pooled_method_A_fraction=G/(T-Y),warning='Area-weighted estimates are unstable with only three remaining-tissue points per field; not replacement mouse-level endpoints. Single reviewer, no lipid-specific stain. Green PPV is not sensitivity or specificity.')
    out=args.output;require(not out.exists(),f'Preserve existing output {out}');out.mkdir(parents=True);write(out/'point_classifications.csv',joined);write(out/'stratum_summary.csv',summary);(out/'metrics.json').write_text(json.dumps(metrics,indent=2)+'\n');(out/'review_annotations.json').write_bytes(ab);status='PASS_DSH04E_PREVIEW' if args.preview else 'PASS_DSH04E_BLINDED_POINT_REPLAY';(out/'report.txt').write_text(status+'\nNo treatment labels read. No biological acceptance gate implied.\n'+metrics['warning']+'\n');
    with zipfile.ZipFile(out/'DSH04E_blinded_QC.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
        for f in sorted(out.iterdir()):
            if f.suffix!='.zip':z.write(f,f.name)
    print(json.dumps(metrics,indent=2));print(status)
if __name__=='__main__':main()
