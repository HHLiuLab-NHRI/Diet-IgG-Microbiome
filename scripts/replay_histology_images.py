#!/usr/bin/env python3
"""Audit archived histology provenance; optionally reproduce pixels from original TIFFs."""
import argparse, csv, hashlib, importlib.util, json, subprocess, sys
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
ARCH=ROOT/'data/histology/archive'
LEGACY=ROOT/'scripts/histology_legacy'

def require(cond,msg):
    if not cond: raise ValueError(msg)

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''): h.update(b)
    return h.hexdigest()

def rows(p,delimiter=','):
    with p.open(newline='',encoding='utf-8') as f: return list(csv.DictReader(f,delimiter=delimiter))

def load(p):
    spec=importlib.util.spec_from_file_location(p.stem,p)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--private-manifest',type=Path,help='Original H01 private manifest; never publish it')
    p.add_argument('--image-root',type=Path,help='Optional directory containing relocated original TIFFs; match by filename AND SHA-256')
    a=p.parse_args()
    if a.image_root and not a.private_manifest:p.error('--image-root needs --private-manifest')
    for r in rows(ROOT/'docs/histology-source-manifest.tsv','\t'):
        f=ROOT/r['path'];require(f.stat().st_size==int(r['bytes']) and sha(f)==r['sha256'],'Source digest differs: '+r['path'])
    summary=json.loads((ARCH/'H03A/review/summary.json').read_text())
    report=json.loads((ARCH/'H04/review/summary.json').read_text())
    require(sha(LEGACY/'261120_H03_liver_ORO_ROI.py')==summary['source_H03_script_sha256'],'H03 source differs')
    require(sha(LEGACY/'261120_H03A_liver_ORO_auto_ROI.py')==summary['script_sha256'],'H03A source differs')
    require(sha(LEGACY/'261120_H04_liver_ORO_animal_statistics.py')==report['script_sha256'],'H04 source differs')
    subprocess.run([sys.executable,str(LEGACY/'261120_H04_liver_ORO_animal_statistics.py'),'--h01-dir',str(ARCH/'H01'),'--h02-dir',str(ARCH/'H02'),'--h03a-dir',str(ARCH/'H03A'),'--check-blinded'],check=True)
    subprocess.run([sys.executable,str(ROOT/'scripts/verify_representative_images.py')],check=True)
    if not a.private_manifest:
        print('PASS_ARCHIVED_HISTOLOGY; raw TIFF replay NOT EXECUTED; physical calibration UNVERIFIED');return
    require(sha(a.private_manifest)==report['provenance']['h01_manifest'],'Original private manifest digest differs')
    H=load(LEGACY/'261120_H03_liver_ORO_ROI.py'); A=load(LEGACY/'261120_H03A_liver_ORO_auto_ROI.py')
    original=[r for r in rows(a.private_manifest) if r['stain']=='ORO' and r['control']=='False']
    expected={r['blind_id']:r for r in rows(ARCH/'H03A/review/blinded_field_metrics.csv')}
    h02={r['blind_id']:r for r in rows(ARCH/'H02/review/candidate_field_metrics.csv')}
    require(len(original)==92 and len({r['blind_id'] for r in original})==92 and {r['blind_id'] for r in original}==set(expected)==set(h02),'Field identity mismatch')
    candidates={}
    if a.image_root:
        for f in a.image_root.rglob('*'):
            if f.is_file() and f.suffix.lower() in ('.tif','.tiff'): candidates.setdefault(f.name,[]).append(f)
    for r in original:
        i=r['blind_id'];e=expected[i];require((r['blind_mouse'],r['mag'])==(e['blind_mouse'],e['mag']),'Field labels differ '+i)
        if a.image_root:
            matches=[f for f in candidates.get(r['filename'],[]) if sha(f)==r['sha256']]
            require(len(matches)==1,'Cannot uniquely relocate TIFF '+i);r=dict(r,path=str(matches[0]))
        im=H.rgb(r); masks=H.masks(im);H.authenticate(r,h02,masks)
        auto,outer_roi,outer,lumen,broad,possible=A.proposals(im);f=H.frame();total=int(f.sum())
        require(e['action']=='auto' and e['decision']=='provisional_accept','Unexpected historical override '+i)
        roi=f if auto.sum()/total<.4 or (r['mag']=='200' and outer.sum()/total>.15) else auto
        actual=dict(frame_pixels=total,auto_roi_pixels=int(auto.sum()),outer_roi_pixels=int(outer_roi.sum()),roi_pixels=int(roi.sum()))
        for k,m in masks.items():
            actual.update({k+'_roi_pixels':int((m&roi).sum()),k+'_outer_pixels':int((m&outer_roi).sum()),k+'_frame_positive_pixels':int(m.sum())})
        for k,v in actual.items():require(v==int(e[k]),'Pixel mismatch '+i+' '+k)
        print('PASS TIFF',i,flush=True)
    print('PASS_RAW_92_FIELDS; physical calibration still UNVERIFIED')

if __name__=='__main__': main()
