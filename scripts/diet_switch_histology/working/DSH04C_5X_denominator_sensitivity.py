#!/usr/bin/env python3
"""Compare three blinded 5X denominator definitions using identical green numerator.
B0 = manual-only bound; Blarge = unconfirmed large-object sensitivity proxy.
Neither confirms biological validity of the segmentation.
"""
import argparse, csv, hashlib, json, tempfile, zipfile, shutil
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageOps
from scipy import ndimage as ndi
from scipy.stats import spearmanr

ROOT=Path(__file__).resolve().parent.parent
RESULTS=ROOT/'results'
D2=RESULTS/'DSH02_tissue_segmentation'; D3=RESULTS/'DSH03_vacuole_candidates'
D4=RESULTS/'DSH04_blinded_review'; OUT=RESULTS/'DSH04C_5X_denominator_sensitivity'
EXPECTED={f'L{i:02d}_5X_F01' for i in range(1,13)}

def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read_csv(p):
    with p.open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))
def mask(p):
    with Image.open(p) as im:a=np.array(im)
    require(a.shape==(1200,1600) and np.isin(a,[0,255]).all(),str(p))
    return a>0
def save_mask(p,a):Image.fromarray(a.astype(np.uint8)*255).save(p)
def rgb_image(p):
    with Image.open(p) as im:
        require(im.size==(1600,1200) and im.mode=='RGB',str(p));return np.array(im)
def verify_review(m,a):
    core={k:v for k,v in m.items() if k!='review_id'}
    rid=hashlib.sha256(json.dumps(core,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    require(m['schema']=='DSH04_review_v1' and a['schema']=='DSH04_annotation_v1' and rid==m['review_id']==a['review_id'],'Review ID mismatch')
    require(bool(a['reviewer'].strip()),'Missing reviewer')
    fields={r['id']:r for r in m['fields']};require(len(fields)==48,'Unexpected field count')
    require({k for k,v in a['fields'].items() if v['complete'] and k in EXPECTED}==EXPECTED,'All 12 5X reviews required')
    require(set(a['fields'])<=set(fields),'Unknown field')
    for k in EXPECTED:
        for p in a['fields'][k]['polygons']:
            pts=p['points']; require(p['kind'] in {'vessel','artifact','envelope_error'} and len(pts)>=3 and all(len(v)==2 and all(type(x)==int for x in v) and 0<=v[0]<1600 and 0<=v[1]<1200 for v in pts),f'Invalid polygon: {k}')
    return fields

def analyze(code,rgb,eligible,raw,compact,flagged,record,stage):
    require(not ((raw|compact|flagged)&~eligible).any() and not (compact&flagged).any() and not ((compact|flagged)&~raw).any(),code+' invalid mask relationship')
    polygon=Image.new('L',(1600,1200),0); draw=ImageDraw.Draw(polygon)
    for p in record['polygons']:draw.polygon([tuple(x) for x in p['points']],fill=255)
    manual=np.array(polygon)>0; removed=manual&eligible; final=eligible&~manual
    den=int(final.sum()); before=int(eligible.sum());require(den>0,code+' empty eligible area')
    local=stage/'blinded_local'; qc=stage/'blinded_QC'
    for name,arr in [('manual_exclusions',manual),('eligible_reviewed',final),('raw_pale_reviewed',raw&final),('compact_reviewed',compact&final),('flagged_reviewed',flagged&final)]:save_mask(local/'masks'/f'{code}_{name}.png',arr)
    # Original plus reviewer outlines; second overlay retains existing DSH03 classes.
    im=Image.fromarray(rgb); outline=im.copy(); pen=ImageDraw.Draw(outline)
    for p in record['polygons']:
        pts=[tuple(x) for x in p['points']];pen.line(pts+[pts[0]],fill=(0,225,255),width=3)
    outline.save(qc/'overlays'/f'{code}_exclusions.jpg',quality=95,subsampling=0)
    arr=rgb.astype(np.float32)
    for m,c,alpha in [(~eligible,[65,100,180],.45),(flagged&final,[255,145,0],.60),(compact&final,[0,205,105],.60),(removed,[0,180,255],.65)]:arr[m]=arr[m]*(1-alpha)+np.array(c)*alpha
    Image.fromarray(np.clip(arr,0,255).astype(np.uint8)).save(qc/'overlays'/f'{code}_reviewed_candidates.jpg',quality=95,subsampling=0)
    lo=rgb.min(2);ch=rgb.max(2)-lo
    r=dict(blind_field=code,blind_mouse=code.split('_')[0],polygons=len(record['polygons']),provisional_eligible_px=before,manual_polygon_px=int(manual.sum()),manual_excluded_eligible_px=int(removed.sum()),reviewed_eligible_px=den,excluded_pct=100*removed.sum()/before)
    for n,m in [('raw_pale',raw),('compact',compact),('flagged',flagged)]:
        r.update({n+'_before_px':int(m.sum()),n+'_removed_px':int((m&removed).sum()),n+'_after_px':int((m&final).sum()),n+'_before_pct':100*m.sum()/before,n+'_after_pct':100*(m&final).sum()/den})
    for n,l,c in [('liberal',165,45),('strict',185,35)]:r[n+'_raw_after_pct']=100*((lo>=l)&(ch<=c)&final).sum()/den
    # Verify original pale and flagged masks; use 8-connectivity as in DSH03.
    require(np.array_equal(raw,(lo>=175)&(ch<=40)&eligible),code+' raw threshold mismatch')
    lab,_=ndi.label(raw,structure=np.ones((3,3),bool))
    keep=np.bincount(lab.ravel())>=8;keep[0]=False
    require(np.array_equal(flagged,keep[lab]&~compact),code+' flagged mask mismatch')
    flab,_=ndi.label(flagged,structure=np.ones((3,3),bool))
    big=np.bincount(flab.ravel())>=2000;big[0]=False
    large=big[flab]
    # B0 is the manual-only bound; Blarge is an unconfirmed proxy.
    masks={'A_all_yellow_excluded':final&~flagged,'B0_manual_only':final,'Blarge_proxy':final&~large}
    n=int((compact&final).sum())
    for k,m in masks.items():
        require(m.sum()>0 and not ((compact&final)&~m).any(),code+' invalid '+k)
        r[k+'_denominator_px']=int(m.sum());r[k+'_pct']=100*n/int(m.sum())
        save_mask(local/'masks'/f'{code}_eligible_{k}.png',m)
    r['large_flagged_objects']=int(big.sum())
    r['large_flagged_remaining_px']=int((large&final).sum())
    r['A_minus_B0_pp']=r['A_all_yellow_excluded_pct']-r['B0_manual_only_pct']
    return r

def finish(stage,rows,annotation,manifest,mode):
    qc=stage/'blinded_QC'
    with (qc/'blinded_5X_exclusion_QC.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for i in range(0,12,4):
        sheet=Image.new('RGB',(1320,530*4),'white');d=ImageDraw.Draw(sheet)
        for j,r in enumerate(rows[i:i+4]):
            code=r['blind_field'];y=j*530
            for x,suf,label in [(0,'exclusions','Manual outlines'),(660,'reviewed_candidates','Reviewed candidate overlay')]:
                d.text((x+10,y+8),f'{code} | {label}',fill='black')
                with Image.open(qc/'overlays'/f'{code}_{suf}.jpg') as im:
                    thumb=ImageOps.contain(im,(650,495));sheet.paste(thumb,(x+(660-thumb.width)//2,y+26))
        sheet.save(qc/f'5X_exclusions_{i//4+1:02d}.jpg',quality=92,subsampling=0)
    shutil.copyfile(annotation,qc/'review_annotations.json')
    A=[r['A_all_yellow_excluded_pct'] for r in rows]; B=[r['B0_manual_only_pct'] for r in rows]; L=[r['Blarge_proxy_pct'] for r in rows]
    summary=dict(n_mice=len(rows),large_threshold_px=2000,large_objects=sum(r['large_flagged_objects'] for r in rows),spearman_A_vs_B0=float(spearmanr(A,B).statistic),spearman_A_vs_Blarge=float(spearmanr(A,L).statistic),max_A_minus_B0_pp=max(r['A_minus_B0_pp'] for r in rows),median_A_minus_B0_pp=float(np.median([r['A_minus_B0_pp'] for r in rows])),note='All three use the same clipped green numerator. B0 is manual only, Blarge is an unconfirmed large-object proxy, not anatomically validated. No group comparisons.')
    (qc/'sensitivity_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (qc/'report.txt').write_text('Denominator sensitivity only; no biological validation.\n'+json.dumps(summary,indent=2)+'\n'+f'Mode: {mode}\nReview ID: {manifest["review_id"]}\nAnnotation SHA256: {sha(annotation)}\n12/12 5X completed; {sum(r["polygons"] for r in rows)} polygons\nDSH03 classes clipped, not reclassified.\nNo 20X quantification or group comparisons.\nVascular exclusions reviewed; residual pale structures NOT validated as hepatocellular vacuoles.\nPASS_DSH04C_DENOMINATOR_SENSITIVITY\n')
    with zipfile.ZipFile(stage/'DSH04C_blinded_QC.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(qc.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(qc))
    print((qc/'report.txt').read_text())

def main():
    parser=argparse.ArgumentParser();parser.add_argument('annotations',type=Path);args=parser.parse_args()
    require(not OUT.exists(),f'Preserve existing output: {OUT}')
    a=json.loads(args.annotations.read_text());m=json.loads((D4/'review_package'/'manifest.json').read_text());fields=verify_review(m,a)
    inv={r['blind_field']:r for r in read_csv(RESULTS/'DSH01_inventory'/'private_keep_on_EPYC'/'image_manifest.csv')}
    q={r['blind_field']:r for r in read_csv(D3/'blinded_QC'/'blinded_candidate_QC.csv')}
    with tempfile.TemporaryDirectory(prefix='.DSH04C_',dir=RESULTS) as tmp:
        stage=Path(tmp)/OUT.name
        for p in [stage/'blinded_QC'/'overlays',stage/'blinded_local'/'masks']:p.mkdir(parents=True)
        rows=[]
        for code in sorted(EXPECTED):
            f=fields[code];r=inv[code]; source=ROOT/'data'/'MSTHN2 HE stain'/r['source_filename'];require(sha(source)==r['sha256']==f['source_sha256']==q[code]['source_sha256'],code+' TIFF hash mismatch')
            ip=D4/'review_package'/'images'/f'{code}.png';ep=D2/'blinded_local'/'masks'/f'{code}_eligible_provisional.png';cp=D3/'blinded_local'/'masks'/f'{code}_compact_candidate.png'
            require(sha(ip)==f['image_sha256'] and sha(ep)==f['eligible_sha256'] and sha(cp)==f['compact_sha256'],code+' review input mismatch')
            rgb=rgb_image(ip); require(np.array_equal(rgb,rgb_image(source)),code+' source RGB mismatch')
            eligible=mask(ep);raw=mask(D3/'blinded_local'/'masks'/f'{code}_raw_pale.png');compact=mask(cp);flagged=mask(D3/'blinded_local'/'masks'/f'{code}_flagged.png')
            for name,arr in [('provisional_eligible_px',eligible),('raw_pale_px',raw),('compact_candidate_px',compact),('flagged_px',flagged)]:require(int(arr.sum())==int(q[code][name]),code+' '+name+' mismatch')
            rows.append(analyze(code,rgb,eligible,raw,compact,flagged,a['fields'][code],stage))
        finish(stage,rows,args.annotations,m,'EPYC authenticated original masks');stage.rename(OUT)
    print(OUT/'DSH04C_blinded_QC.zip')
if __name__=='__main__':main()
