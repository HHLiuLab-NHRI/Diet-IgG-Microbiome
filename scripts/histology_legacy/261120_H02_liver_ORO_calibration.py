#!/usr/bin/env python3
"""H02: blinded ORO threshold calibration, not final histomorphometry.
Uses H01 private manifest unchanged; no group comparison or treatment labels exported.
Candidate values use scale-bar-excluded FRAME area, not tissue area. 50X is exploratory.
"""
import argparse, csv, hashlib, json, zipfile, math
from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from PIL import Image, ImageDraw
from skimage.color import rgb2hsv, rgb2lab

CANDIDATES = ('HSV_S20','HSV_S30','HSV_S40','LAB_A15')

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def writecsv(p,rows,cols):
    with open(p,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore');w.writeheader();w.writerows(rows)

def readcsv(p):
    with open(p,newline='',encoding='utf-8') as f:return list(csv.DictReader(f))

def rgb(r):
    p=Path(r['path'])
    if sha(p)!=r['sha256']:raise ValueError(f"Input changed: {r['blind_id']}")
    with Image.open(p) as im:
        if im.size!=(int(r['width']),int(r['height'])) or im.size!=(1600,1200) or im.mode!='RGB' or getattr(im,'n_frames',1)!=1:
            raise ValueError(f"Unexpected image format: {r['blind_id']}")
        return np.asarray(im).copy()

def masks(im):
    h,w=im.shape[:2]
    # Fixed corner exclusion encompasses the burned-in scale-bar and text.
    roi=np.ones((h,w),bool);roi[math.floor(.90*h):,math.floor(.85*w):]=False
    # Red/orange gate, not a validated lipid-specific classifier.
    x=im.astype(np.float32)/255
    hsv=rgb2hsv(x); red=((hsv[...,0]<=.11)|(hsv[...,0]>=.95))&(hsv[...,2]>=.15)&(x[...,0]>x[...,1])&(x[...,0]>x[...,2])&roi
    lab=rgb2lab(x)
    m={f'HSV_S{int(t*100)}':red&(hsv[...,1]>=t) for t in (.20,.30,.40)}
    m['LAB_A15']=red&(lab[...,1]>=15)
    return roi,m

def measure(r):
    im=rgb(r); roi,m=masks(im);n=int(roi.sum()); d={k:r[k] for k in ('blind_id','blind_mouse','mag')};d['frame_pixels']=n
    for k,v in m.items():d[k+'_pixels']=int(v.sum());d[k+'_frame_pct']=round(100*v.sum()/n,8)
    d['gray_mean_H01']=r['gray_mean'];return d

def overlay(im,mask,roi):
    out=im.copy();out[mask]=np.rint(.45*out[mask]+.55*np.array([0,225,240])).astype(np.uint8)
    out[~roi]=np.rint(.30*out[~roi]+.70*np.array([70,70,70])).astype(np.uint8)
    return out

def pilot_sheet(r,out):
    im=rgb(r);roi,m=masks(im);h,w=im.shape[:2]
    panels=[im]+[overlay(im,m[k],roi) for k in CANDIDATES]
    # Full field and a fixed 512x512 crop, same coordinates for every image.
    x,y=w//4,h//4; box=(x,y,x+512,y+512)
    sheet=Image.new('RGB',(5*400,760),'white');d=ImageDraw.Draw(sheet)
    d.text((10,8),f"{r['blind_id']} / {r['blind_mouse']} | ORO {r['mag']}X | cyan = candidate red mask; dark corner = excluded | REVIEW ONLY",fill='black')
    for j,(name,arr) in enumerate(zip(('ORIGINAL',)+CANDIDATES,panels)):
        pic=Image.fromarray(arr); d.text((j*400+8,32),name,fill='black')
        sheet.paste(pic.resize((400,300),Image.Resampling.LANCZOS),(400*j,55))
        sheet.paste(pic.crop(box).resize((400,400),Image.Resampling.LANCZOS),(400*j,360))
    sheet.save(out/f"{r['blind_id']}_ORO{r['mag']}X.jpg",quality=91,subsampling=0)

def choose(rows, measures, mag, count):
    # Select across range of intermediate threshold, one field per blinded mouse where possible.
    a=sorted([r for r in rows if r['mag']==str(mag)],key=lambda r:(measures[r['blind_id']]['HSV_S30_frame_pct'],r['blind_id']))
    targets=np.linspace(0,len(a)-1,count); chosen=[]; seen=set()
    for t in targets:
        candidates=sorted(range(len(a)),key=lambda i:(abs(i-t),i))
        for i in candidates:
            r=a[i]
            if r['blind_mouse'] not in seen:
                chosen.append(r);seen.add(r['blind_mouse']);break
    return chosen

def duplicate_sheet(rows, pairs,out):
    for p in pairs:
        a,b=(rows[p[k]] for k in ('id1','id2'))
        # Full fields plus fixed central crop, same coordinates, no color normalization.
        sheet=Image.new('RGB',(1600,1220),'white');d=ImageDraw.Draw(sheet)
        d.text((10,5),f"{a['blind_id']} / {a['blind_mouse']} vs {b['blind_id']} / {b['blind_mouse']} | similarity only",fill='black')
        for i,r in enumerate((a,b)):
            pic=Image.fromarray(rgb(r));sheet.paste(pic.resize((800,600),Image.Resampling.LANCZOS),(800*i,20));sheet.paste(pic.crop((400,300,1200,900)),(800*i,620))
        sheet.save(out/f"{a['blind_id']}_{b['blind_id']}.jpg",quality=90,subsampling=0)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--h01-dir',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--workers',type=int,default=4);a=ap.parse_args()
    h01=a.h01_dir.resolve();out=a.out.resolve();man=h01/'private_keep_on_EPYC/image_manifest.csv';review=h01/'review';s=json.loads((review/'summary.json').read_text());rs=readcsv(man)
    if not (s['images']==268 and s['primary_images']==201 and s['primary_mice']==23 and s['identity_issues_count']==0 and s['decode_review_count']==0 and s['exact_RGB_duplicate_pairs']==0):raise SystemExit('H01 intake changed; review required')
    if len(rs)!=268 or len({r['blind_id'] for r in rs})!=268 or any(r['status']!='OK' for r in rs):raise SystemExit('Invalid H01 manifest')
    # Refuse to overwrite and never write inside the original file directories or H01 output.
    if out.exists() or out==h01 or h01 in out.parents or any(Path(r['path']).resolve().parent in (out,*out.parents) for r in rs):raise SystemExit('Choose a new output directory outside H01 and image directories')
    pubrows=readcsv(review/'blinded_qc.csv');keys=('blind_id','blind_mouse','stain','mag','control','width','height','status')
    if sorted(tuple(r[k] for k in keys) for r in rs)!=sorted(tuple(r[k] for k in keys) for r in pubrows):raise SystemExit('H01 public/private manifest mismatch')
    prim=[r for r in rs if r['stain']=='ORO' and r['control']=='False']
    if Counter(r['mag'] for r in prim)!=Counter({'200':69,'50':23}) or len({r['blind_mouse'] for r in prim})!=23:raise SystemExit('Unexpected ORO counts')
    per=Counter((r['blind_mouse'],r['mag']) for r in prim)
    if any(n!=(3 if mag=='200' else 1) for (_,mag),n in per.items()):raise SystemExit('Unbalanced ORO fields')
    out.mkdir(parents=True);p=out/'review';p.mkdir();pil=p/'pilot_overlays';pil.mkdir();dup=p/'duplicate_review';dup.mkdir()
    with ThreadPoolExecutor(max_workers=max(1,min(a.workers,8))) as pool: data=list(pool.map(measure,prim))
    dd={r['blind_id']:r for r in data};data.sort(key=lambda r:(r['mag'],r['blind_id']));writecsv(p/'candidate_field_metrics.csv',data,['blind_id','blind_mouse','mag','frame_pixels','gray_mean_H01']+[k+s for k in CANDIDATES for s in ('_pixels','_frame_pct')])
    chosen=choose(prim,dd,200,16)+choose(prim,dd,50,8)
    for r in chosen:pilot_sheet(r,pil)
    writecsv(p/'pilot_review_template.csv',[dict(blind_id=r['blind_id'],blind_mouse=r['blind_mouse'],mag=r['mag'],preferred_candidate='',tissue_roi_review='',artifact_review='',notes='') for r in chosen],['blind_id','blind_mouse','mag','preferred_candidate','tissue_roi_review','artifact_review','notes'])
    pairs=readcsv(review/'duplicate_candidates.csv');duplicate_sheet({r['blind_id']:r for r in rs},pairs,dup)
    writecsv(p/'duplicate_review_template.csv',[dict(**r,decision='',notes='') for r in pairs],['id1','id2','reason','decision','notes'])
    summary={'status':'CALIBRATION_REVIEW_REQUIRED','source_H01_manifest_sha256':sha(man),'source_blinded_qc_sha256':sha(review/'blinded_qc.csv'),'primary_ORO_fields':len(prim),'ORO_200X':69,'ORO_50X':23,'pilot_200X':sum(r['mag']=='200' for r in chosen),'pilot_50X':sum(r['mag']=='50' for r in chosen),'duplicate_pairs':len(pairs),'candidate_definitions':{'red_gate':'H <= 0.11 or H >= 0.95, V >= 0.15, R > G, R > B; HSV normalized to [0,1]','HSV_S20':'red gate and S >= 0.20','HSV_S30':'red gate and S >= 0.30','HSV_S40':'red gate and S >= 0.40','LAB_A15':'red gate and CIELAB a* >= 15 (RGB assumed sRGB)'},'scale_bar_exclusion':'bottom-right 15% width x 10% height, fixed across fields','denominator':'frame minus fixed annotation corner; NOT validated tissue ROI','limitations':['No tissue or vascular lumen segmentation yet; no claims of actual lipid area.','No normalization or adaptive per-image thresholds. No group labels or treatment statistics.','50X is independent exploratory calibration; no pooling with 200X.','No duplicate automatically excluded.','No positive control images used for calibration.'],'next_gate':'Visual review of original/overlay images; select one primary segmentation rule before unblinding, agree on ROI/exclusions and then quantify.'}
    (p/'summary.json').write_text(json.dumps(summary,indent=2)+'\n'); (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    with zipfile.ZipFile(out/'H02_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for f in sorted(p.rglob('*')):
            if f.is_file():z.write(f,f.relative_to(p))
    print(json.dumps(summary,indent=2));print('Upload:',out/'H02_review.zip')

if __name__=='__main__':main()
