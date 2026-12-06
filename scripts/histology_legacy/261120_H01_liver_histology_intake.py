#!/usr/bin/env python3
"""H01: read-only inventory and blinded visual QC; no segmentation or hypothesis tests."""
import argparse, csv, hashlib, itertools, json, re, secrets, sys, warnings, zipfile
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from PIL import Image, ImageDraw, ImageStat

PAT = re.compile(r'^SCID IgG(?P<batch>[23])-(?P<mouse>\d+)(?P<group>HH|CH|NH|PTC|Balbc)-Liver-(?P<stain>HE|ORO)(?P<mag>50|200)X(?:-(?P<field>\d+))?\.tiff?$', re.I)
EXPECTED = {'early': {'HH': set(range(1,5)), 'CH': set(range(5,9)), 'NH': set(range(9,12)), 'PTC': set(range(13,17))}, 'late': {'HH': set(range(21,25)), 'CH': set(range(25,29)), 'NH': set(range(29,33)), 'BALBC': set(range(33,37))}}

def csvwrite(p, rows, cols):
    with p.open('w', newline='', encoding='utf-8') as f:
        w=csv.DictWriter(f, fieldnames=cols, extrasaction='ignore'); w.writeheader(); w.writerows(rows)

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def process(r, thumbs):
    p=Path(r['path']); res=dict(r)
    try:
        res['bytes']=p.stat().st_size; res['sha256']=sha(p)
        with Image.open(p) as im:
            res.update(width=im.width,height=im.height,mode=im.mode,frames=getattr(im,'n_frames',1))
            tags=getattr(im,'tag_v2',{})
            for code,name in ((258,'bits_per_sample'),(262,'photometric'),(274,'orientation'),(282,'x_resolution'),(283,'y_resolution'),(296,'resolution_unit')):
                res[name]=str(tags.get(code,''))
            res['icc_profile_present']=bool(im.info.get('icc_profile'))
            if res['frames']!=1 or im.mode not in ('RGB','RGBA'):
                raise ValueError('not a single-frame RGB/RGBA TIFF; requires review')
            if im.mode=='RGBA' and im.getchannel('A').getextrema()!=(255,255):
                raise ValueError('non-opaque alpha; requires review')
            if tags.get(274,1)!=1:
                raise ValueError('nonstandard TIFF orientation; requires review')
            rgb=im.convert('RGB'); h=hashlib.sha256(); h.update(f'{rgb.width}x{rgb.height}:RGB:'.encode()); h.update(rgb.tobytes()); res['rgb_sha256']=h.hexdigest()
            gray=rgb.convert('L'); res['gray_mean']=round(ImageStat.Stat(gray).mean[0],4); hist=gray.histogram(); n=gray.width*gray.height
            res['near_white_pct']=round(100*sum(hist[250:])/n,4); res['near_black_pct']=round(100*sum(hist[:6])/n,4)
            # dHash flags potential similar fields, not proof of overlap/duplication.
            tiny=gray.resize((9,8),Image.Resampling.LANCZOS); px=list(tiny.getdata()); val=0
            for yy in range(8):
                for xx in range(8):val=(val<<1)|int(px[yy*9+xx]>px[yy*9+xx+1])
            res['dhash']=f'{val:016x}'
            rgb.thumbnail((640,440),Image.Resampling.LANCZOS); rgb.save(thumbs/(r['blind_id']+'.jpg'),quality=88,subsampling=0)
        res['status']='OK'
    except Exception as e:res['status']='REVIEW';res['error']=str(e)
    return res

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--early-dir',type=Path,required=True);ap.add_argument('--late-dir',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--workers',type=int,default=8);a=ap.parse_args()
    roots={'early':a.early_dir.resolve(),'late':a.late_dir.resolve()};out=a.out.resolve()
    if roots['early']==roots['late'] or any(not v.is_dir() for v in roots.values()):ap.error('use two distinct existing image directories')
    if any(out==v or v in out.parents for v in roots.values()):ap.error('output must be outside the image directories')
    if out.exists():ap.error('output already exists; choose a new directory')
    out.mkdir(parents=True);priv=out/'private_keep_on_EPYC';pub=out/'review';thumbs=pub/'thumbnails';thumbs.mkdir(parents=True);priv.mkdir();
    rows=[];issues=[]; seen=set(); keycounts=Counter(); rng=secrets.SystemRandom()
    for cohort,root in roots.items():
        for p in sorted(root.rglob('*')):
            if not p.is_file() or p.suffix.lower() not in ('.tif','.tiff'):continue
            m=PAT.fullmatch(p.name)
            if not m:issues.append({'type':'unparsed_TIFF','detail':str(p)});continue
            d=m.groupdict(); mouse=int(d['mouse']);g=d['group'].upper(); st=d['stain'].upper();mag=int(d['mag']);field=d['field'] or 'base'; batch=int(d['batch']);k=(cohort,mouse,g,st,mag,field)
            if batch!=(2 if cohort=='early' else 3) or mouse not in EXPECTED[cohort].get(g,set()):issues.append({'type':'unexpected_identity','detail':str(p)});continue
            if k in seen:issues.append({'type':'duplicate_filename_key','detail':str(p)})
            seen.add(k);keycounts[(cohort,mouse,g,st,mag)]+=1
            rows.append(dict(cohort=cohort,mouse=mouse,group=g,stain=st,mag=mag,field=field,control=g in ('PTC','BALBC'),path=str(p),filename=p.name))
    for c,groups in EXPECTED.items():
        for g,ids in groups.items():
            for mouse in sorted(ids):
                for st,mag in itertools.product(('HE','ORO'),(50,200)):
                    n=keycounts[(c,mouse,g,st,mag)];expected=1 if mag==50 else 3
                    if (st=='HE' and mag==200 and c=='late' and n<3) or (not(st=='HE' and mag==200 and c=='late') and n!=expected):
                        issues.append({'type':'field_count','detail':f'{c} {g} {mouse} {st} {mag}: {n}, expected {expected}'+(' or more' if st=='HE' and mag==200 and c=='late' else '')})
    rng.shuffle(rows)
    mousekeys=sorted({(r['cohort'],r['mouse']) for r in rows});rng.shuffle(mousekeys);mids={k:f'M{i+1:03d}' for i,k in enumerate(mousekeys)}
    for i,r in enumerate(rows):r['blind_id']=f'I{i+1:04d}';r['blind_mouse']=mids[(r['cohort'],r['mouse'])]
    with ThreadPoolExecutor(max_workers=max(1,min(a.workers,24))) as pool:results=list(pool.map(lambda r:process(r,thumbs),rows))
    cols=['blind_id','blind_mouse','cohort','mouse','group','control','stain','mag','field','filename','path','bytes','sha256','rgb_sha256','width','height','mode','frames','bits_per_sample','photometric','orientation','x_resolution','y_resolution','resolution_unit','icc_profile_present','gray_mean','near_white_pct','near_black_pct','dhash','status','error']
    csvwrite(priv/'image_manifest.csv',results,cols);csvwrite(priv/'identity_issues.csv',issues,['type','detail'])
    ok=[r for r in results if r['status']=='OK'];dup=[]
    for a1,b1 in itertools.combinations(ok,2):
        if a1['rgb_sha256']==b1['rgb_sha256']:reason='exact_RGB_duplicate'
        elif a1['stain']==b1['stain'] and a1['mag']==b1['mag'] and (int(a1['dhash'],16)^int(b1['dhash'],16)).bit_count()<=4:reason='similar_dHash_review_only'
        else:continue
        dup.append({'id1':a1['blind_id'],'id2':b1['blind_id'],'reason':reason})
    csvwrite(pub/'duplicate_candidates.csv',dup,['id1','id2','reason'])
    # treatment and cohort labels are kept out of the review archive. Controls are separated from primary images.
    reviewcols=['blind_id','blind_mouse','stain','mag','control','width','height','mode','frames','bits_per_sample','photometric','orientation','x_resolution','y_resolution','resolution_unit','icc_profile_present','gray_mean','near_white_pct','near_black_pct','status']
    csvwrite(pub/'blinded_qc.csv',results,reviewcols)
    csvwrite(pub/'manual_qc_template.csv',[dict(blind_id=r['blind_id'],decision='REVIEW' if r['status']!='OK' else '',reason='',notes='') for r in results],['blind_id','decision','reason','notes'])
    for (st,mag,ctrl), rs in itertools.groupby(sorted(ok,key=lambda r:(r['stain'],r['mag'],r['control'],r['blind_id'])),key=lambda r:(r['stain'],r['mag'],r['control'])):
        rs=list(rs);category='controls' if ctrl else 'primary'
        for j in range(0,len(rs),16):
            part=rs[j:j+16];sheet=Image.new('RGB',(1280,4*240+36),'white');draw=ImageDraw.Draw(sheet);draw.text((12,10),f'{st} {mag}X | {category} | page {j//16+1} | inspect fields, not quantitative',fill='black')
            for i,r in enumerate(part):
                with Image.open(thumbs/(r['blind_id']+'.jpg')) as im:
                    im.thumbnail((310,208)); x=(i%4)*320;y=(i//4)*240+36;sheet.paste(im,(x+(320-im.width)//2,y+18)); draw.text((x+5,y+3),r['blind_id']+' / '+r['blind_mouse'],fill='black')
            sheet.save(pub/f'{st}_{mag}X_{category}_{j//16+1:02d}.jpg',quality=88,subsampling=0)
    counts=Counter((r['cohort'],r['group'],r['stain'],r['mag']) for r in results)
    csvwrite(priv/'group_inventory.csv',[dict(cohort=c,group=g,stain=s,mag=m,count=n) for (c,g,s,m),n in sorted(counts.items())],['cohort','group','stain','mag','count'])
    summary={'status':'REVIEW_REQUIRED','images':len(results),'expected_images_from_listing':268,'primary_images':sum(not r['control'] for r in results),'control_images':sum(r['control'] for r in results),'mice':len(mousekeys),'primary_mice':len({(r['cohort'],r['mouse']) for r in results if not r['control']}),'identity_issues_count':len(issues),'decode_review_count':len(results)-len(ok),'exact_RGB_duplicate_pairs':sum(r['reason']=='exact_RGB_duplicate' for r in dup),'similar_dHash_pairs':sum(r['reason']=='similar_dHash_review_only' for r in dup),'notes':['No segmentation, pixel calibration, exclusions, or statistics performed.','Resolution tags are not automatically interpreted as specimen micrometers.','Similarity flags are review-only; no automatic deletion.','Original files not modified.','Blind IDs are random per new run; preserve private manifest.']}
    (pub/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');(priv/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    # small archive contains contact sheets and review tables only, not individual thumbnails or identifying paths.
    with zipfile.ZipFile(out/'H01_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(pub.iterdir()):
            if p.is_file():z.write(p,p.name)
    print(json.dumps(summary,indent=2));print('Upload:',out/'H01_review.zip');print('Keep privately:',priv/'image_manifest.csv')

if __name__=='__main__':main()
