#!/usr/bin/env python3
"""Export authenticated 200x H&E/ORO full fields for both transfer cohorts.
Read-only inputs; no publication artwork or physical calibration changes.
"""
import argparse,csv,hashlib,io,json,platform,statistics,zipfile
from pathlib import Path
from PIL import Image,ImageDraw,ImageFont,__version__ as pillow_version
MANIFEST_SHA='08090cdd92f34386a8b446a11016751121b0885eb875404965bf63e90b3982da'
ANIMAL='data/histology/animal_metrics.csv'
QC='data/histology/archive/H01/review/blinded_qc.csv'
PIN={ANIMAL:'2aa4da95d40674accaebf3a8d400eed9a5297204a7baccf2d3ca5160d18b5759',QC:'aa4859d88f8029d72d129b04ef60ae16010648a45cc2cd63e6d71ab331621f51'}
FIELD='data/histology/field_metrics.csv'
PIN[FIELD]='34ae14067c91393a499652734e5e6a0e471efdc1d13c6595ff36ef6ad02ef29b'
GROUPS=[('HH','HFD-IgG'),('CH','Chow-IgG'),('NH','PBS')]
METRIC='HSV_S40_outer_only_pct'
TIE_TOL=1e-10

def sha(b): return hashlib.sha256(b).hexdigest()
def require(ok,msg):
    if not ok: raise ValueError(msg)
def read_csv(p,digest):
    blob=p.read_bytes();require(sha(blob)==digest,'Checksum mismatch: '+p.name)
    return list(csv.DictReader(io.StringIO(blob.decode('utf-8-sig'))))
def font(n,bold=False):
    for name in (['DejaVuSans-Bold.ttf','LiberationSans-Bold.ttf'] if bold else ['DejaVuSans.ttf','LiberationSans-Regular.ttf']):
        try:return ImageFont.truetype(name,n)
        except OSError:pass
    return ImageFont.load_default()

def select(animals,qc,fields):
    panels=[];groups=[]
    for cohort,letters,n_expected in [('early','BC',11),('late','DE',12)]:
        subset=[r for r in animals if r['cohort']==cohort and r['mag']=='50']
        require(len(subset)==n_expected and len({r['blind_mouse'] for r in subset})==n_expected,'Unexpected cohort counts: '+cohort)
        for j,(code,name) in enumerate(GROUPS,1):
            vals=sorted((float(r[METRIC]),r['blind_mouse']) for r in subset if r['group']==code)
            require(len(vals)==(3 if cohort=='early' and code=='NH' else 4),'Unexpected group counts')
            median=statistics.median(v for v,m in vals);d=min(abs(v-median) for v,m in vals)
            tied=sorted((m,v) for v,m in vals if abs(abs(v-median)-d)<=TIE_TOL)
            mouse,value=tied[0]
            groups.append(dict(cohort=cohort,group=name,n=len(vals),group_median_pct=median,selected_mouse=mouse,selected_mouse_pct=value,all_mouse_values=[dict(blind_mouse=m,oro_pct=v) for v,m in vals],equidistant_candidates=[m for m,v in tied]))
            a200=[r for r in animals if r['blind_mouse']==mouse and r['mag']=='200']
            require(len(a200)==1,'Missing 200x animal endpoint '+mouse)
            aggregate=float(a200[0]['HSV_S40_frame_pct'])
            oro=[r for r in fields if r['blind_mouse']==mouse and r['mag']=='200']
            require(len(oro)==3 and len({r['blind_id'] for r in oro})==3,'Expected three quantitative 200x ORO fields '+mouse)
            d200=min(abs(float(r['HSV_S40_frame_pct'])-aggregate) for r in oro)
            chosen=min((r for r in oro if abs(abs(float(r['HSV_S40_frame_pct'])-aggregate)-d200)<=TIE_TOL),key=lambda r:r['blind_id'])
            for st,letter in zip(('HE','ORO'),letters):
                hits=sorted((r for r in qc if r['blind_mouse']==mouse and r['stain']==st and r['mag']=='200' and r['control']=='False' and r['status']=='OK'),key=lambda r:r['blind_id'])
                require(hits,'No QC-passing 200x field: '+mouse+' '+st)
                if st=='ORO':
                    hits=[r for r in hits if r['blind_id']==chosen['blind_id']]
                    require(len(hits)==1,'Selected ORO field failed QC '+mouse)
                panels.append(dict(panel=letter+str(j),cohort=cohort,group_code=code,group=name,stain=st,blind_mouse=mouse,blind_id=hits[0]['blind_id'],nominal_magnification=200,group_median_oro_pct=median,mouse_oro_pct=value,mouse_200x_pooled_pct=aggregate,selected_field_200x_pct=float(chosen['HSV_S40_frame_pct']) if st=='ORO' else None))
    require(len(panels)==12 and len({r['blind_id'] for r in panels})==12,'Unexpected panel IDs')
    return sorted(panels,key=lambda r:r['panel']),groups

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('repo','private-manifest','image-root','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();root=a.image_root.resolve();out=a.out.resolve();repo=a.repo.resolve()
    require(root.is_dir(),'Missing TIFF root');require(not out.exists() and out!=root and root not in out.parents and out!=repo and repo not in out.parents,'Choose new output outside TIFF tree and repo')
    rows=read_csv(a.private_manifest,MANIFEST_SHA);byid={r['blind_id']:r for r in rows};require(len(rows)==len(byid)==268,'Unexpected manifest inventory')
    panels,groups=select(read_csv(repo/ANIMAL,PIN[ANIMAL]),read_csv(repo/QC,PIN[QC]),read_csv(repo/FIELD,PIN[FIELD]))
    paths={byid[r['blind_id']]['filename']:[] for r in panels}
    for pth in root.rglob('*'):
        if pth.is_file() and pth.name in paths:paths[pth.name].append(pth)
    images={}
    for meta in panels:
        bid=meta['blind_id'];r=byid[bid]
        require((r['cohort'],r['group'],r['stain'],r['blind_mouse'],r['mag'],r['control'],r['status'])==(meta['cohort'],meta['group_code'],meta['stain'],meta['blind_mouse'],'200','False','OK'),'Label/QC mismatch '+bid)
        choices=paths[r['filename']];orig=Path(r['path'])
        if orig.is_file() and orig not in choices:choices.append(orig)
        valid=[]
        for pth in choices:
            if pth.stat().st_size==int(r['bytes']):
                b=pth.read_bytes()
                if sha(b)==r['sha256']:valid.append(b)
        require(valid,'No authenticated TIFF '+bid)
        with Image.open(io.BytesIO(valid[0])) as im:
            require(im.format=='TIFF' and im.mode=='RGB' and im.size==(1600,1200) and getattr(im,'n_frames',1)==1 and im.tag_v2.get(274,1)==1,'Unexpected TIFF format '+bid)
            rgb=im.copy()
        require(sha(b'1600x1200:RGB:'+rgb.tobytes())==r['rgb_sha256'],'Decoded RGB mismatch '+bid)
        images[bid]=rgb
        meta.update(tiff_sha256=r['sha256'],rgb_sha256=r['rgb_sha256'],field=r['field'],full_box=[0,0,1600,1200],candidate_crop_box=[0,0,1600,1100],physical_calibration='UNVERIFIED')
        print('PASS',meta['panel'],bid,flush=True)
    out.mkdir(parents=True)
    for meta in panels:
        im=images[meta['blind_id']]
        name=meta['panel']+'_'+meta['blind_id']+'_200x.png'
        pth=out/name
        im.save(pth,format='PNG',compress_level=6)
        with Image.open(pth) as decoded:
            require(decoded.mode=='RGB' and decoded.size==(1600,1200) and decoded.tobytes()==im.tobytes(),'PNG pixel mismatch '+name)
        meta.update(export_png=name,export_png_sha256=sha(pth.read_bytes()),export_rgb_sha256=sha(b'1600x1200:RGB:'+im.tobytes()),export_box=[0,0,1600,1200],annotation='Original embedded annotation preserved; no newly drawn scale bar')
    report=dict(status='AUTHENTICATED_EXPORT_FOR_AUTHOR_REVIEW',authenticated_tiffs=len(images),private_manifest_sha256=MANIFEST_SHA,selection_input_sha256=PIN,python=platform.python_version(),pillow=pillow_version,selection_rule='Closest to cohort-by-treatment median of HSV_S40_outer_only_pct at 50x; absolute distance ties within 1e-10 percentage points broken by lower blinded mouse ID; 200x ORO field closest to pooled three-field fixed-frame value (ties by lower blinded field ID); 200x HE field with lowest blinded image ID from same mouse; H01 QC OK required; no appearance-based substitution.',groups=groups,panels=panels,limitations=['Retrospective illustrative selection; not a new inferential analysis.','No biological mask review or physical calibration performed.','Exported full fields retain original annotations; no crop or intensity transformation applied.','Review only; no publication artwork or archived measurements altered.'])
    manifest=out/'histology_200x_export_report.json'
    manifest.write_text(json.dumps(report,indent=2)+'\n')
    with zipfile.ZipFile(out/'histology_200x_full_fields.zip','w',compression=zipfile.ZIP_STORED) as z:
        for meta in panels:
            z.write(out/meta['export_png'],meta['export_png'])
        z.write(manifest,manifest.name)
    print('PASS 12 authenticated full-field PNG exports; original annotations retained; physical calibration unverified')
if __name__=='__main__':main()
