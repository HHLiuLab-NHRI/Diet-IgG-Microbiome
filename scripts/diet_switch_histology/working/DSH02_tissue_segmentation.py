#!/usr/bin/env python3
"""Blinded H&E tissue-envelope QC; no lipid/vacuole quantification."""
import csv
import hashlib
import json
import re
import tempfile
import zipfile
from pathlib import Path
from collections import Counter

import numpy as np
from PIL import Image, ImageDraw, ImageOps
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / 'data' / 'MSTHN2 HE stain'
RESULTS = ROOT / 'results'
INVENTORY = RESULTS / 'DSH01_inventory' / 'private_keep_on_EPYC' / 'image_manifest.csv'
OUT = RESULTS / 'DSH02_tissue_segmentation'
PARAM = dict(chroma_min=40, gaussian_sigma_px={'5':4,'20':6},
             local_stain_fraction=0.15, minimum_component_px=1000,
             annotation_width_px=240, annotation_height_px=120)


def sha256(path):
    with path.open('rb') as f:
        h = hashlib.sha256()
        for chunk in iter(lambda: f.read(1024*1024), b''):
            h.update(chunk)
        return h.hexdigest()


def masks(rgb, mag):
    # Chromatic pixels act only as seeds for a tissue envelope.
    # Internal holes are retained within the envelope: they may include
    # steatotic vacuoles, vessels, sinusoids or artifacts.
    chroma = rgb.max(axis=2) - rgb.min(axis=2)
    stain = chroma >= PARAM['chroma_min']
    support = ndi.gaussian_filter(stain.astype(np.float32),
        sigma=PARAM['gaussian_sigma_px'][str(mag)], mode='nearest') >= PARAM['local_stain_fraction']
    labels, _ = ndi.label(support)
    counts = np.bincount(labels.ravel())
    keep = counts >= PARAM['minimum_component_px']
    keep[0] = False
    envelope = ndi.binary_fill_holes(keep[labels])
    annotation = np.zeros(envelope.shape, bool)
    annotation[-PARAM['annotation_height_px']:, -PARAM['annotation_width_px']:] = True
    eligible = envelope & ~annotation
    return envelope, annotation, eligible


def overlay(rgb, envelope, annotation):
    # Blue shade = exterior/non-envelope. Gold shade = fixed annotation
    # rectangle. Green contour = tissue envelope, NOT a vacuole mask.
    a = rgb.astype(np.float32)
    a[~envelope] = 0.55*a[~envelope] + 0.45*np.array([35,90,190])
    border = envelope & ~ndi.binary_erosion(envelope, iterations=2, border_value=1)
    a[border] = [0,240,80]
    a[annotation] = 0.45*a[annotation] + 0.55*np.array([245,180,25])
    return Image.fromarray(np.clip(a,0,255).astype(np.uint8))


def write_csv(path, records):
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]))
        w.writeheader(); w.writerows(records)


def main():
    if OUT.exists():
        raise FileExistsError(f'Preserve existing output: {OUT}')
    with INVENTORY.open(newline='', encoding='utf-8') as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 48
    assert len({r['blind_field'] for r in rows}) == 48
    expected = {(f'L{i:02d}',m,f) for i in range(1,13)
                for m,n in [(5,1),(20,3)] for f in range(1,n+1)}
    assert {(r['blind_mouse'],int(r['magnification_label']),int(r['field'])) for r in rows} == expected
    rows.sort(key=lambda r:(int(r['magnification_label']),r['blind_mouse'],int(r['field'])))
    # Validate all originals before writing any analysis output.
    for r in rows:
        assert re.fullmatch(r'L\d{2}_(5|20)X_F0[123]',r['blind_field'])
        p = SOURCE / r['source_filename']
        assert p.parent == SOURCE and p.is_file()
        assert p.stat().st_size == int(r['file_bytes']), f'Size mismatch: {r["blind_field"]}'
        assert sha256(p) == r['sha256'], f'Hash mismatch: {r["blind_field"]}'
    RESULTS.mkdir(exist_ok=True)
    # Staging folder avoids incomplete final results after failures.
    with tempfile.TemporaryDirectory(prefix='.DSH02_',dir=RESULTS) as temp:
        stage=Path(temp)/OUT.name
        qc=stage/'blinded_QC'; local=stage/'blinded_local'
        for d in [qc/'contact_sheets',qc/'full_resolution_examples',local/'images',local/'masks',local/'overlays']:
            d.mkdir(parents=True)
        results=[]
        for r in rows:
            code=r['blind_field']; mag=int(r['magnification_label'])
            with Image.open(SOURCE/r['source_filename']) as im:
                assert im.size == (int(r['width']),int(r['height'])) == (1600,1200)
                assert im.mode == 'RGB' and im.n_frames == 1
                rgb=np.asarray(im.convert('RGB'))
            env,ann,elig=masks(rgb,mag)
            Image.fromarray(rgb).save(local/'images'/f'{code}.png')
            for name,mask in [('envelope',env),('annotation',ann),('eligible_provisional',elig)]:
                Image.fromarray(mask.astype(np.uint8)*255).save(local/'masks'/f'{code}_{name}.png')
            ov=overlay(rgb,env,ann)
            ov.save(local/'overlays'/f'{code}.jpg',quality=93,subsampling=0)
            if r['blind_mouse'] in {'L01','L02','L03'} and r['field']=='1':
                ov.save(qc/'full_resolution_examples'/f'{code}_overlay.png')
            results.append(dict(blind_field=code,blind_mouse=r['blind_mouse'],magnification_label=mag,
                field=r['field'],source_sha256=r['sha256'],frame_px=rgb.shape[0]*rgb.shape[1],
                envelope_px=int(env.sum()),annotation_px=int(ann.sum()),
                provisional_eligible_px=int(elig.sum()),
                envelope_percent=round(100*env.mean(),4),
                review_status='PENDING',qc_note='LOW_COVERAGE_REVIEW' if env.mean()<0.5 else ''))
        write_csv(qc/'blinded_tissue_QC.csv',results)
        (qc/'parameters.json').write_text(json.dumps(PARAM,indent=2)+'\n')
        for mag in [5,20]:
            rs=[r for r in results if r['magnification_label']==mag]
            for k in range(0,len(rs),4):
                batch=rs[k:k+4]
                canvas=Image.new('RGB',(1320, len(batch)*530),'white'); draw=ImageDraw.Draw(canvas)
                for i,r in enumerate(batch):
                    code=r['blind_field']; y=i*530
                    draw.text((10,y+8),f'{code} | original',fill='black')
                    draw.text((670,y+8),f'{code} | envelope {r["envelope_percent"]:.1f}% | overlay',fill='black')
                    for x,p in [(0,local/'images'/f'{code}.png'),(660,local/'overlays'/f'{code}.jpg')]:
                        with Image.open(p) as im:
                            thumb=ImageOps.contain(im,(650,495),Image.Resampling.LANCZOS)
                            canvas.paste(thumb,(x+(660-thumb.width)//2,y+26))
                canvas.save(qc/'contact_sheets'/f'HE_{mag}X_QC_{k//4+1:02d}.jpg',quality=90,subsampling=0)
        report=(f'DSH02: provisional tissue-envelope QC\nVerified source TIFF SHA256: {len(rows)}/48\n'
                f'Fields: {dict(Counter(r["magnification_label"] for r in results))}\n'
                'Green: envelope boundary; blue: non-envelope; gold: annotation rectangle.\n'
                'Internal vascular lumens, vacuoles and tears NOT classified or excluded by this step.\n'
                'No physical calibration or treatment comparisons. All fields retained.\n'
                'Visual review pending; PASS_DSH02_GENERATION is not biological validation.\n'
                'PASS_DSH02_GENERATION\n')
        (qc/'report.txt').write_text(report)
        archive=stage/'DSH02_blinded_QC.zip'
        with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
            for p in sorted(qc.rglob('*')):
                if p.is_file(): z.write(p,p.relative_to(qc))
        stage.rename(OUT)
    print(report)
    print('Upload:',OUT/'DSH02_blinded_QC.zip')


if __name__=='__main__':
    main()
