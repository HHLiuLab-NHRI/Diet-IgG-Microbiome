#!/usr/bin/env python3
"""Median-based illustrative H&E selection; no change to the locked DSH05 endpoint."""
import argparse, csv, hashlib, io, json, statistics, zipfile
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
ROOT=Path(__file__).resolve().parent.parent
GROUPS=('PBS','hGL','MSTHN')
def sha(b): return hashlib.sha256(b).hexdigest()
def need(ok,msg):
    if not ok: raise ValueError(msg)
def rows(b): return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def main():
    p=argparse.ArgumentParser();p.add_argument('--preview-review-zip',type=Path);p.add_argument('--results-zip',type=Path);p.add_argument('--out',type=Path);a=p.parse_args()
    R=ROOT/'results'; zpath=a.results_zip or R/'DSH05_5X_unblinded/DSH05_unblinded_results.zip';out=a.out or R/'DSH06_representative_HE';need(not out.exists(),f'Preserve existing output: {out}')
    with zipfile.ZipFile(zpath) as z:
        lock=json.loads(z.read('endpoint_lock.json'));prov=json.loads(z.read('provenance.json'));need(sha(z.read('endpoint_lock.json'))==prov['endpoint_lock_sha256'],'Endpoint lock hash');data=rows(z.read('mouse_level.csv'));need(z.read('report.txt').startswith(b'PASS_DSH05'),'DSH05 not passed')
    need(len(data)==12 and len({r['blind_mouse'] for r in data})==12,'Mouse count')
    chosen=[]
    for g in GROUPS:
        rr=sorted([r for r in data if r['group']==g],key=lambda r:(float(r['A_pct']),int(r['original_mouse_number'])))
        need(len(rr)==4,'Group count'); med=statistics.median(float(r['A_pct']) for r in rr)
        mid=rr[1:3];primary=min(mid,key=lambda r:int(r['original_mouse_number']))
        for r in mid: chosen.append((r,med,r is primary))
    preview=a.preview_review_zip is not None
    if preview:
        zz=zipfile.ZipFile(a.preview_review_zip);mm={r['id']:r for r in json.loads(zz.read('manifest.json'))['fields']}
        def load(f):
            q=mm[f];b=zz.read('images/'+f+'.png');need(sha(b)==q['image_sha256'],'PNG hash '+f);return Image.open(io.BytesIO(b)).convert('RGB'),q['source_sha256'],sha(b),'review PNG'
    else:
        m=R/'DSH01_inventory/private_keep_on_EPYC/image_manifest.csv';mb=m.read_bytes();need(sha(mb)==prov['private_manifest_sha256'],'Private manifest hash');mm={r['blind_field']:r for r in rows(mb)}
        d3=(R/'DSH03_vacuole_candidates/blinded_QC/blinded_candidate_QC.csv').read_bytes();need(sha(d3)==lock['pinned_D3'],'DSH03 QC hash');qc={r['blind_field']:r for r in rows(d3)}
        def load(f):
            q=mm[f];b=(ROOT/'data'/'MSTHN2 HE stain'/q['source_filename']).read_bytes();h=sha(b);need(h==q['sha256']==qc[f]['source_sha256'],'Original TIFF hash '+f);return Image.open(io.BytesIO(b)).convert('RGB'),h,h,q['source_filename']
    out.mkdir(parents=True);(out/'images').mkdir();log=[];cache={}
    for r,med,primary in chosen:
        for suffix in ['5X_F01','20X_F01','20X_F02','20X_F03']:
            f=r['blind_mouse']+'_'+suffix;im,h,ih,name=load(f);need(im.size==(1600,1200),'Image dimensions '+f)
            if suffix=='5X_F01':need(h==r['source_sha256'],'DSH05 source hash '+f)
            path=out/'images'/f"{r['group']}_{r['original_mouse_number']}_{suffix}.png";im.save(path);cache[f]=im
            log.append(dict(group=r['group'],original_mouse_number=r['original_mouse_number'],blind_field=f,A_pct=r['A_pct'],group_median_pct=med,main_mouse=primary,main_field=primary and suffix in ('5X_F01','20X_F01'),source_sha256=h,input_sha256=ih,input_name=name,output_name=str(path.relative_to(out)),output_sha256=sha(path.read_bytes())))
    # Each column is a single selected mouse; high-power F01 is a separate acquired field, not necessarily a zoom-in.
    def montage(items,suffixes,name):
        W,H=640,480;label=48;canvas=Image.new('RGB',(W*len(items),len(suffixes)*(H+label)), 'white');d=ImageDraw.Draw(canvas)
        try: font=ImageFont.truetype('DejaVuSans.ttf',23)
        except OSError: font=ImageFont.load_default()
        for i,(r,med,primary) in enumerate(items):
            for j,s in enumerate(suffixes):
                y=j*(H+label);d.text((i*W+12,y+9),f"{r['group']} {r['original_mouse_number']} | {s} | A={float(r['A_pct']):.3f}%",fill='black',font=font);canvas.paste(cache[r['blind_mouse']+'_'+s].resize((W,H),Image.Resampling.LANCZOS),(i*W,y+label))
        canvas.save(out/name)
    montage([x for x in chosen if x[2]],['5X_F01','20X_F01'],'main_candidate_montage.png')
    montage(chosen,['5X_F01'],'middle_mice_5X.png')
    for g in GROUPS: montage([x for x in chosen if x[0]['group']==g],['20X_F01','20X_F02','20X_F03'],g+'_middle_mice_20X.png')
    with (out/'selection_manifest.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(log[0]));w.writeheader();w.writerows(log)
    (out/'report.txt').write_text(('PREVIEW_ONLY' if preview else 'PASS_DSH06_REPRESENTATIVE_SELECTION')+'\nBoth middle-ranked mice per group retained. Main mouse: lower original mouse number of the two middle-ranked mice. Main 20X field: F01 (original unsuffixed field), not selected by appearance. All 3 high-power fields retained for both middle mice. 20X fields are separate acquisitions; no spatial correspondence to 5X claimed. No new morphometric analysis. Original embedded scale bars retained; physical calibration not independently confirmed.\nDSH05 archive SHA256 '+sha(zpath.read_bytes())+'\n')
    with zipfile.ZipFile(out/'DSH06_representative_QC.zip','w',zipfile.ZIP_DEFLATED) as z:
        for f in sorted(out.glob('*')):
            if f.is_file() and f.suffix in ('.png','.csv','.txt'):z.write(f,f.name)
    print((out/'report.txt').read_text())
if __name__=='__main__':main()
