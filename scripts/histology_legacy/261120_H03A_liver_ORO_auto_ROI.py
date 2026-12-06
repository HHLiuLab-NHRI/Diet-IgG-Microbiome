#!/usr/bin/env python3
"""H03A: blinded automatic ORO anatomical ROI proposals + provisional morphometry.
Requires original H03 script in same directory, H01/H02 original run, and liver-histo env.
No JSON annotation needed. No unblinding or treatment statistics. Masks must pass visual QC.
"""
import argparse, csv, importlib.util, json, hashlib, zipfile, sys
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict, Counter
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ndi

P=Path(__file__).with_name('261120_H03_liver_ORO_ROI.py')
if not P.is_file(): raise SystemExit('Place the original 261120_H03_liver_ORO_ROI.py alongside H03A.')
spec=importlib.util.spec_from_file_location('h03_base',P); H=importlib.util.module_from_spec(spec);spec.loader.exec_module(H)
H02_SHA='bd2155a42c2b33f97402d56a7e2a122e6059a74c1a3f789e945156d889bc6c71'
VERSION='H03A-v1'
# 4x spatial reduction ONLY for anatomical proposals. Stain counts use original RGB pixels.
FACTOR=4
CONFIG={'downsample':4,'bright_min_rgb':145,'neutral_seed_chroma':10,'neutral_grow_chroma':16,
 'seed_texture_sd':2.5,'grow_texture_sd':4.5,'relaxed_chroma':29,'relaxed_texture_sd':8.,
 'minimum_border_component_fraction':.001,'minimum_internal_component_fraction':.0015,
 'interior_core_radius_reduced_px':3,'manual_review_large_exclusion_fraction':.04,
 'manual_review_disagreement_fraction':.015,'minimum_evaluable_fraction':.40,'200X_maximum_auto_exterior_fraction':.15,'relaxed_min_rgb':135,'texture_window_reduced_px':5}
STRUCT=np.ones((3,3),bool)

def components(b, min_size, edge_only=False, interior_only=False, core_radius=0, seed=None):
    """Connectivity and area constraints; an actual image edge, never the annotation corner, seeds exterior."""
    lab,n=ndi.label(b,structure=STRUCT); sizes=np.bincount(lab.ravel(),minlength=n+1)
    edge=np.unique(np.concatenate([lab[0],lab[-1],lab[:,0],lab[:,-1]])); edge=edge[edge!=0]
    keep=sizes>=min_size; keep[0]=False
    if edge_only: keep &= np.isin(np.arange(n+1),edge)
    if interior_only: keep[edge]=False
    if seed is not None: keep &= np.isin(np.arange(n+1),np.unique(lab[seed]));keep[0]=False
    if core_radius:
        core=ndi.distance_transform_edt(b)>=core_radius
        keep &= np.isin(np.arange(n+1),np.unique(lab[core]));keep[0]=False
    return keep[lab]

def proposals(im):
    if im.shape!=(1200,1600,3): raise ValueError('Expected 1600x1200 RGB')
    f=H.frame(); h,w=f.shape; q=im.astype(np.float32).reshape(h//4,4,w//4,4,3).mean(axis=(1,3))
    valid=f.reshape(h//4,4,w//4,4).all(axis=(1,3)); nn=int(valid.sum())
    # Texture is local variability in luminance, not red-positive pixel count.
    lum=q.mean(axis=2); mn=q.min(axis=2); chroma=q.max(axis=2)-mn
    mu=ndi.uniform_filter(lum,size=5,mode='nearest'); sd=np.sqrt(np.maximum(0,ndi.uniform_filter(lum*lum,size=5,mode='nearest')-mu*mu))
    bright=mn>=CONFIG['bright_min_rgb']; seed=bright&(chroma<=CONFIG['neutral_seed_chroma'])&(sd<=CONFIG['seed_texture_sd'])&valid
    grow=bright&(chroma<=CONFIG['neutral_grow_chroma'])&(sd<=CONFIG['grow_texture_sd'])&valid
    loose=(mn>=135)&(chroma<=CONFIG['relaxed_chroma'])&(sd<=CONFIG['relaxed_texture_sd'])&valid
    # Grow only connected smooth, near-neutral regions containing stricter seeds.
    boundary=components(grow,int(nn*.001),edge_only=True,seed=seed,core_radius=2)
    broad=components(loose,int(nn*.001),edge_only=True,seed=seed,core_radius=2)
    # Only large, smooth, near-neutral non-edge components can be proposed as large lumens.
    # This does NOT identify every vascular lumen. Pale cells and small sinusoids are retained.
    lumen=components(grow & ~boundary,int(nn*.0015),interior_only=True,seed=seed,core_radius=3)
    # Components artificially cut by the annotation corner should not be labeled internal vessels.
    near_corner=ndi.binary_dilation(~valid,structure=STRUCT,iterations=2)
    ll,n=ndi.label(lumen,structure=STRUCT); bad=np.unique(ll[near_corner]);bad=bad[bad>0]
    lumen &= ~np.isin(ll,bad)
    # Broader candidate mask used ONLY to flag uncertainty, never as primary denominator.
    possible=components(loose & ~broad,int(nn*.0015),interior_only=True,seed=seed,core_radius=3) & ~lumen
    def up(b):return np.repeat(np.repeat(b,4,axis=0),4,axis=1)&f
    b,l,bl,pp=map(up,(boundary,lumen,broad,possible))
    return f&~b&~l,f&~b,b,l,bl,pp

def get_overrides(path, ids):
    if path is None:return {}
    rows=H.readcsv(path); out={}; seen=set()
    for r in rows:
        i=r['blind_id']; a=r.get('action','').strip(); note=r.get('reason','').strip()
        if i not in ids or i in seen:raise ValueError('Unknown or duplicate override ID: '+i)
        seen.add(i)
        if a in ('','auto'): # optionally document explicit approval
            if note:out[i]=('auto',note)
            continue
        if a not in ('proposed','outer_only','frame','reject') or not note:raise ValueError('Override needs action and reason: '+i)
        out[i]=(a,note)
    return out

def preview(im, mask, proposed, outer, lumen, flags, i, mag):
    def tinted(b, colors):
        a=im.copy()
        for m,c in colors:a[m]=np.rint(.37*a[m]+.63*np.array(c)).astype(np.uint8)
        return Image.fromarray(a).resize((640,480),Image.Resampling.LANCZOS)
    f=H.frame(); orig=Image.fromarray(im).resize((640,480),Image.Resampling.LANCZOS)
    anatomical=tinted(im,[(outer,(240,190,20)),(lumen,(205,45,190)),(~f,(70,70,70))])
    stain=tinted(im,[(mask&proposed,(0,225,240)),(~proposed,(85,85,85))])
    canvas=Image.new('RGB',(1920,530),'white');d=ImageDraw.Draw(canvas)
    for j,(a,t) in enumerate([(orig,'Original'),(anatomical,'Proposed exclusions: yellow exterior / magenta lumen'),(stain,'HSV_S40 within selected ROI (cyan)')]):
        canvas.paste(a,(640*j,38));d.text((640*j+8,20),t,fill='black')
    d.text((8,3),f'{i} | {mag}X | '+('; '.join(flags) if flags else 'NO AUTOMATED FLAGS'),fill='black')
    return canvas

def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--h01-dir',type=Path,required=True);a.add_argument('--h02-dir',type=Path,required=True);a.add_argument('--out',type=Path,required=True);a.add_argument('--workers',type=int,default=8);a.add_argument('--overrides',type=Path,help='Optional blinded CSV: blind_id,action,reason; actions auto, proposed, outer_only, frame, reject');v=a.parse_args()
    h1,h2,out=v.h01_dir.resolve(),v.h02_dir.resolve(),v.out.resolve();rs,by,allr=H.load(h1,h2);source=H.review_source(h2)
    if source!=H02_SHA:raise SystemExit('H02 metrics differ from the reviewed archive')
    if out.exists() or any(x in (out,*out.parents) for x in [h1,h2]+[Path(r['path']).resolve().parent for r in allr]):raise SystemExit('Use NEW output directory outside source directories.')
    overrides=get_overrides(v.overrides,{r['blind_id'] for r in rs});out.mkdir(parents=True);rev=out/'review';rev.mkdir();ov=rev/'overlays';ov.mkdir();masksdir=out/'masks';masksdir.mkdir()
    def one(r):
        i=r['blind_id'];mag=r['mag'];im=H.rgb(r);ms=H.masks(im);H.authenticate(r,by,ms);f=H.frame();total=int(f.sum());auto,outer_roi,outer,lumen,broad,possible=proposals(im)
        action,note=overrides.get(i,('auto',''));flags=[]
        # Fail conservative: do not remove large portions of a pale field automatically.
        fallback=(auto.sum()/total<.40 or (mag=='200' and outer.sum()/total>.15))
        default=f if fallback else auto
        if fallback:flags.append('CONSERVATIVE_FRAME_FALLBACK')
        roi={'auto':default,'proposed':auto,'outer_only':outer_roi,'frame':f,'reject':np.zeros_like(f)}[action]; n=int(roi.sum())
        if outer.sum()/total>CONFIG['manual_review_large_exclusion_fraction']:flags.append('LARGE_EXTERIOR')
        if lumen.any():flags.append('PROPOSED_LUMEN')
        if (broad&~outer).sum()/total>CONFIG['manual_review_disagreement_fraction']:flags.append('EXTERIOR_UNCERTAIN')
        if possible.sum()/total>.0015:flags.append('POSSIBLE_LUMEN')
        if auto.sum()/total<.40:flags.append('LOW_TISSUE_FRACTION')
        if (ms['HSV_S40']&~auto&f).sum()>max(100,.01*ms['HSV_S40'].sum()):flags.append('POSITIVE_PIXELS_EXCLUDED')
        if action!='auto': flags.append('OVERRIDE_'+action.upper())
        # Quality flags are proposals, not automatic field exclusions.
        row=dict(blind_id=i,blind_mouse=r['blind_mouse'],mag=mag,decision='reject' if action=='reject' else 'provisional_accept',action=action,reason=note,flags=';'.join(flags),frame_pixels=total,auto_roi_pixels=int(auto.sum()),outer_roi_pixels=int(outer_roi.sum()),roi_pixels=n,roi_frame_pct=100*n/total,exterior_pct=100*outer.sum()/total,lumen_pct=100*lumen.sum()/total,extra_relaxed_exterior_pct=100*(broad&~outer).sum()/total,possible_lumen_pct=100*possible.sum()/total)
        for k in H.RULES:
            m=ms[k]; count=int((m&roi).sum());row[k+'_roi_pixels']=count if n else '';row[k+'_roi_pct']=100*count/n if n else '';row[k+'_frame_pct']=100*m.sum()/total;row[k+'_outer_only_pct']=100*(m&outer_roi).sum()/outer_roi.sum() if outer_roi.any() else '';row[k+'_auto_pct']=100*(m&auto).sum()/auto.sum() if auto.any() else ''
            row[k+'_outer_pixels']=int((m&outer_roi).sum());row[k+'_frame_positive_pixels']=int(m.sum())
        for name,b in [('auto',auto),('outer_only',outer_roi),('selected',roi)]:Image.fromarray(b.astype(np.uint8)*255).save(masksdir/f'{i}_{name}.png')
        preview(im,ms['HSV_S40'],roi,outer,lumen,flags,i,mag).save(ov/f'{i}.jpg',quality=86,subsampling=0)
        return row
    with ThreadPoolExecutor(max_workers=max(1,min(v.workers,8))) as pool:
        rows=[]
        for j,r in enumerate(pool.map(one,rs),1):
            rows.append(r)
            if j%10==0 or j==len(rs):print(f'H03A: {j}/{len(rs)} fields',flush=True)
    H.writecsv(rev/'blinded_field_metrics.csv',rows)
    groups=defaultdict(list)
    for r in rows:groups[(r['blind_mouse'],r['mag'])].append(r)
    mr=[]
    for (mid,mag),rr in sorted(groups.items()):
        ok=[x for x in rr if x['roi_pixels']>0];n=sum(x['roi_pixels'] for x in ok);outer=sum(x['outer_roi_pixels'] for x in ok);frame=sum(x['frame_pixels'] for x in ok)
        x=dict(blind_mouse=mid,mag=mag,expected_fields=len(rr),accepted_fields=len(ok),roi_pixels=n,status='provisional_complete' if len(rr)==len(ok) else 'incomplete_review_required',flagged_fields=sum(bool(r['flags']) for r in rr))
        for k in H.RULES:
            x[k+'_roi_pct']=100*sum(r[k+'_roi_pixels'] for r in ok)/n if n else '';x[k+'_outer_only_pct']=100*sum(r[k+'_outer_pixels'] for r in ok)/outer if outer else '';x[k+'_frame_pct']=100*sum(r[k+'_frame_positive_pixels'] for r in ok)/frame if frame else '';x[k+'_mean_field_pct']=float(np.mean([r[k+'_roi_pct'] for r in ok])) if ok else ''
        mr.append(x)
    H.writecsv(rev/'blinded_mouse_metrics.csv',mr)
    # Flagged fields first. All fields are available; no case selection by treatment group.
    rank=sorted(rows,key=lambda r:(not bool(r['flags']),-int(r['mag']),-r['extra_relaxed_exterior_pct'],r['blind_id']))
    H.writecsv(rev/'QC_priority.csv',[{k:r[k] for k in ('blind_id','mag','flags','roi_frame_pct','exterior_pct','lumen_pct','extra_relaxed_exterior_pct','possible_lumen_pct','action')} for r in rank])
    H.writecsv(rev/'override_template.csv',[dict(blind_id=r['blind_id'],action='',reason='') for r in rank])
    # Contact sheets for rapid visual screening (3 rows per sheet, original + ROI + stain).
    sheets=rev/'contact_sheets';sheets.mkdir()
    for j in range(0,len(rank),3):
        batch=rank[j:j+3];sheet=Image.new('RGB',(1440,398*len(batch)),'white')
        for k,r in enumerate(batch):
            with Image.open(ov/f"{r['blind_id']}.jpg") as p:sheet.paste(p.resize((1440,398),Image.Resampling.LANCZOS),(0,k*398))
        sheet.save(sheets/f'QC_{j//3+1:02d}.jpg',quality=85)
    summary=dict(status='AUTO_ROI_PROVISIONAL_BLINDED_QC_REQUIRED',version=VERSION,source_H02_metrics_sha256=source,source_H03_script_sha256=H.sha(P),script_sha256=H.sha(Path(__file__)),config=CONFIG,fields=len(rows),mice=len({r['blind_mouse'] for r in rows}),flagged_fields=sum(bool(r['flags']) for r in rows),flag_counts=dict(Counter(k for r in rows for k in r['flags'].split(';') if k)),excluded_fields=sum(r['decision']=='reject' for r in rows),primary='200X HSV_S40; strong ORO-positive pixel fraction in proposed anatomical ROI',sensitivity=['HSV_S30','LAB_A15','outer-only ROI','fixed frame','50X separately'],limitations=['All automatic ROIs provisional. Inspect contact sheets, especially flagged fields, before unblinding.','Neutral smooth regions are proposed anatomical exclusions, not validated tissue or vessel segmentation. Pale cells, folds, artifacts and non-neutral lumens can be misclassified.','No automatic rejection; explicit override requires reason. Large 200X exterior exclusions (>15%) or total ROI <40% use conservative frame fallback pending review.','No treatment labels or statistics. No physical droplet size or intracellular lipid specificity.','Scale-bar rectangle inherited from H02.'])
    (rev/'summary.json').write_text(json.dumps(summary,indent=2));(out/'summary.json').write_text(json.dumps(summary,indent=2));(rev/'README.txt').write_text('Review QC_priority.csv, contact_sheets and per-field overlays. Yellow=proposed exterior, magenta=proposed lumen, cyan=strong ORO within selected ROI; gray=excluded. If needed edit override_template.csv with auto/proposed/outer_only/frame/reject and reasons, rerun into NEW output directory. Do not unblind until masks validated. Full-resolution masks remain local.\n')
    with zipfile.ZipFile(out/'H03A_review.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(rev.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(rev))
    print(json.dumps(summary,indent=2));print('Upload:',out/'H03A_review.zip')
if __name__=='__main__':main()
