#!/usr/bin/env python3
"""Blinded H&E pale-space candidate segmentation. NOT a validated steatosis measurement."""
import csv, hashlib, json, tempfile, zipfile, platform
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageOps
from scipy import ndimage as ndi
from skimage.measure import label, regionprops
import skimage

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / 'results'
PREV = RESULTS / 'DSH02_tissue_segmentation'
INV = RESULTS / 'DSH01_inventory' / 'private_keep_on_EPYC' / 'image_manifest.csv'
SOURCE = ROOT / 'data' / 'MSTHN2 HE stain'
OUT = RESULTS / 'DSH03_vacuole_candidates'
# Approximate scales from embedded bars; NOT independently calibrated.
UM_PER_PX = {5: 200/150, 20: 50/150}
PARAM = {'minimum_RGB':175,'maximum_chroma':40,
         'minimum_component_px':8,'compact_min_diameter_um':4.0,
         'compact_max_diameter_um':30.0,'compact_min_circularity':0.60,
         'compact_min_solidity':0.85,'compact_max_axis_ratio':2.0,
         'alternative_thresholds':{'liberal':[165,45],'strict':[185,35]},
         'nominal_um_per_px':UM_PER_PX,
         'physical_calibration':'UNVERIFIED',
         'note':'All thresholds are provisional, not a biological classifier. Small/irregular/large/boundary objects require review.'}

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()

def read_csv(p):
    with p.open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))

def write_csv(p, rows, fields=None):
    with p.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)

def read_mask(p):
    with Image.open(p) as im:a=np.array(im)
    assert a.shape==(1200,1600) and np.isin(a,[0,255]).all(), p
    return a>0

def candidates(rgb,eligible,mag):
    lo=rgb.min(2); chroma=rgb.max(2)-lo
    raw=(lo>=PARAM['minimum_RGB'])&(chroma<=PARAM['maximum_chroma'])&eligible
    lab=label(raw,connectivity=2)
    # Do not close, fill, or split objects: retain exact threshold pixels.
    boundary=eligible&~ndi.binary_erosion(eligible,structure=np.ones((3,3),bool),border_value=0)
    areas=np.bincount(lab.ravel()); small=areas<PARAM['minimum_component_px'];small[0]=False
    lut=np.zeros(len(areas),np.uint8); rows=[]
    scale=UM_PER_PX[mag]
    for r in regionprops(lab):
        if r.area<PARAM['minimum_component_px']:continue
        diam=float(r.equivalent_diameter_area*scale)
        circ=float(min(1,4*np.pi*r.area/max(r.perimeter_crofton**2,1e-12)))
        ratio=float(r.axis_major_length/max(r.axis_minor_length,1e-12))
        solidity=float(r.solidity)
        edge=bool(boundary[r.slice][r.image].any())
        flags=[]
        if diam<PARAM['compact_min_diameter_um']:flags.append('small')
        if diam>PARAM['compact_max_diameter_um']:flags.append('large')
        if circ<PARAM['compact_min_circularity']:flags.append('irregular')
        if solidity<PARAM['compact_min_solidity']:flags.append('low_solidity')
        if ratio>PARAM['compact_max_axis_ratio']:flags.append('elongated')
        if edge:flags.append('boundary')
        lut[r.label]=2 if flags else 1
        rows.append(dict(object_id=int(r.label),area_px=int(r.area),equivalent_diameter_um_nominal=round(diam,4),
                         circularity=round(circ,4),solidity=round(solidity,4),axis_ratio=round(ratio,4),
                         centroid_x=round(r.centroid[1],2),centroid_y=round(r.centroid[0],2),
                         bbox_x0=r.bbox[1],bbox_y0=r.bbox[0],bbox_x1=r.bbox[3],bbox_y1=r.bbox[2],
                         review_class='flagged' if flags else 'compact_candidate',flags=';'.join(flags)))
    classes=lut[lab]
    alt={}
    for name,(l,c) in PARAM['alternative_thresholds'].items():
        alt[name]=int(((lo>=l)&(chroma<=c)&eligible).sum())
    return raw,lab,classes,rows,alt

def make_overlay(rgb,eligible,classes):
    a=rgb.astype(np.float32).copy()
    for mask,col,alpha in [(~eligible,[65,100,180],.45),(classes==1,[0,205,105],.58),(classes==2,[255,145,0],.63)]:
        a[mask]=a[mask]*(1-alpha)+np.array(col)*alpha
    return Image.fromarray(np.clip(a,0,255).astype(np.uint8))

def save_mask(p,m): Image.fromarray(m.astype(np.uint8)*255).save(p)

def main():
    if OUT.exists():raise FileExistsError(f'Preserve existing output: {OUT}')
    inv=read_csv(INV); qc=read_csv(PREV/'blinded_QC'/'blinded_tissue_QC.csv')
    assert len(inv)==len(qc)==48
    assert len({r['blind_field'] for r in inv})==len({r['blind_field'] for r in qc})==48
    qmap={r['blind_field']:r for r in qc}; assert set(qmap)=={r['blind_field'] for r in inv}
    expected={(f'L{i:02d}',m,f) for i in range(1,13) for m,n in [(5,1),(20,3)] for f in range(1,n+1)}
    assert {(r['blind_mouse'],int(r['magnification_label']),int(r['field'])) for r in inv}==expected
    inv.sort(key=lambda r:(int(r['magnification_label']),r['blind_mouse'],int(r['field'])))
    # Authenticate originals before output. No group labels are exported.
    for r in inv:
        p=SOURCE/r['source_filename']; assert p.parent==SOURCE
        assert sha(p)==r['sha256']==qmap[r['blind_field']]['source_sha256'], r['blind_field']
    with tempfile.TemporaryDirectory(prefix='.DSH03_',dir=RESULTS) as tmp:
        stage=Path(tmp)/OUT.name; review=stage/'blinded_QC'; local=stage/'blinded_local'
        for d in [review/'contact_sheets',review/'full_resolution_examples',local/'masks',local/'labels',local/'overlays']:
            d.mkdir(parents=True)
        summary=[]; objects=[]
        for r in inv:
            code=r['blind_field'];mag=int(r['magnification_label']);q=qmap[code]
            with Image.open(SOURCE/r['source_filename']) as im:
                assert im.mode=='RGB' and im.size==(1600,1200) and im.n_frames==1
                rgb=np.array(im)
            with Image.open(PREV/'blinded_local'/'images'/f'{code}.png') as im:
                assert np.array_equal(rgb,np.array(im)), f'DSH02 image mismatch {code}'
            mpath=PREV/'blinded_local'/'masks'
            env=read_mask(mpath/f'{code}_envelope.png');ann=read_mask(mpath/f'{code}_annotation.png');elig=read_mask(mpath/f'{code}_eligible_provisional.png')
            assert np.array_equal(elig,env&~ann) and int(elig.sum())==int(q['provisional_eligible_px'])
            assert int(env.sum())==int(q['envelope_px']) and int(ann.sum())==int(q['annotation_px'])
            raw,lab,classes,rows,alt=candidates(rgb,elig,mag)
            for name,m in [('raw_pale',raw),('compact_candidate',classes==1),('flagged',classes==2)]:save_mask(local/'masks'/f'{code}_{name}.png',m)
            np.savez_compressed(local/'labels'/f'{code}_labels.npz',labels=lab,classes=classes)
            ov=make_overlay(rgb,elig,classes);ov.save(local/'overlays'/f'{code}.jpg',quality=93,subsampling=0)
            if r['blind_mouse'] in {'L01','L02','L03'} and int(r['field'])==1:ov.save(review/'full_resolution_examples'/f'{code}_overlay.png')
            for row in rows:objects.append(dict(blind_field=code,**row))
            den=int(elig.sum());compact=int((classes==1).sum());flagged=int((classes==2).sum());raw_count=int(raw.sum())
            assert compact+flagged<=raw_count
            assert sum(o['area_px'] for o in rows)==compact+flagged
            summary.append(dict(blind_field=code,blind_mouse=r['blind_mouse'],magnification_label=mag,field=r['field'],source_sha256=r['sha256'],
                provisional_eligible_px=den,raw_pale_px=raw_count,compact_candidate_px=compact,flagged_px=flagged,subminimum_px=raw_count-compact-flagged,
                raw_pale_pct=round(100*raw_count/den,6),compact_candidate_pct=round(100*compact/den,6),flagged_pct=round(100*flagged/den,6),
                raw_liberal_pct=round(100*alt['liberal']/den,6),raw_strict_pct=round(100*alt['strict']/den,6),
                compact_objects=sum(o['review_class']=='compact_candidate' for o in rows),flagged_objects=sum(o['review_class']=='flagged' for o in rows),review_status='PENDING'))
            print('Generated',code,flush=True)
        write_csv(review/'blinded_candidate_QC.csv',summary)
        write_csv(review/'blinded_objects.csv',objects)
        (review/'parameters.json').write_text(json.dumps(PARAM,indent=2)+'\n')
        for mag in [5,20]:
            selected=[r for r in summary if r['magnification_label']==mag]
            for k in range(0,len(selected),4):
                batch=selected[k:k+4];canvas=Image.new('RGB',(1320,530*len(batch)),'white');draw=ImageDraw.Draw(canvas)
                for i,r in enumerate(batch):
                    code=r['blind_field']; y=i*530
                    draw.text((10,y+8),f'{code} | original',fill='black');draw.text((670,y+8),f'{code} | green compact / orange flagged',fill='black')
                    for x,p in [(0,PREV/'blinded_local'/'images'/f'{code}.png'),(660,local/'overlays'/f'{code}.jpg')]:
                        with Image.open(p) as im:
                            thumb=ImageOps.contain(im,(650,495),Image.Resampling.LANCZOS);canvas.paste(thumb,(x+(660-thumb.width)//2,y+26))
                canvas.save(review/'contact_sheets'/f'HE_{mag}X_candidates_{k//4+1:02d}.jpg',quality=90,subsampling=0)
        report=('DSH03: blinded candidate segmentation (NOT validated steatosis)\n'
                'Authenticated source TIFFs: 48/48; DSH02 RGB and mask-count checks: 48/48\n'
                'Green = compact pale candidates; orange = flagged pale objects; blue = outside provisional eligible mask.\n'
                'Raw pale fractions and compact candidate fractions are provisional QC metrics only.\n'
                'Vessels (including blood-filled vessels), artifacts and false-positive compact objects require review.\n'
                'No treatment comparisons; all fields retained. Physical calibration unverified.\n'
                f'Python {platform.python_version()}; numpy {np.__version__}; scikit-image {skimage.__version__}\n'
                'PASS_DSH03_GENERATION\n')
        (review/'report.txt').write_text(report)
        archive=stage/'DSH03_blinded_QC.zip'
        with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
            for p in sorted(review.rglob('*')):
                if p.is_file():z.write(p,p.relative_to(review))
        stage.rename(OUT)
    print(report);print('Upload:',OUT/'DSH03_blinded_QC.zip')

if __name__=='__main__':main()
