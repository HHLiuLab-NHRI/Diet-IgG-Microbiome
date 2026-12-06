#!/usr/bin/env python3
"""Check archived integrated-paper inputs, Lumit workbook and H&E locked endpoint."""
import ast
import csv
import hashlib
import json
import math
import zipfile
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
NS = {'s': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def require(ok, message):
    if not ok:
        raise ValueError(message)

def table(p, delimiter=','):
    with p.open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f, delimiter=delimiter))

def main():
    root = ROOT
    manifest = table(root / 'docs/integrated-source-manifest.tsv', '\t')
    require(len(manifest)==22, 'Unexpected number of integrated public-candidate source entries')
    paths = set()
    for row in manifest:
        rel=Path(row['path']); p=root/rel
        require(not rel.is_absolute() and '..' not in rel.parts and rel not in paths and p.is_file() and p.resolve().is_relative_to(root), f'Invalid path: {rel}')
        require(p.stat().st_size==int(row['bytes']) and sha(p)==row['sha256'], f'Input mismatch: {rel}')
        paths.add(rel)
    receptor=root/'data/diet_switch/receptor'; wells=table(receptor/'S5_wells.csv')
    require(len(wells)==80 and Counter(r['panel'] for r in wells)=={'A':24,'B':24,'C':32}, 'Unexpected well count')
    require(len({(r['panel'],r['well']) for r in wells})==80, 'Duplicate well')
    # Public candidate uses the exact cached numeric source cells, without workbook links.
    rows=table(receptor/'source_cells.tsv', '\t')
    require(len(rows)==160 and len({(r['sheet'],r['cell']) for r in rows})==160, 'Unexpected source-cell count')
    raw={}
    for r in rows:
        raw.setdefault(r['sheet'], {})[r['cell']]=float(r['value'])
    require(set(raw)=={'FcRn','FcγR'}, 'Unexpected worksheet labels')
    original=receptor/'2025_Lumit_original.xlsx'
    if original.is_file():
        require(sha(original)=='372d8639c48663e758e4f66b28e51d969da4fe692c86231f33a9731414140f04', 'Original workbook hash mismatch')
        with zipfile.ZipFile(original) as z:
            def cells(name):
                x=ET.fromstring(z.read(name))
                return {c.attrib['r']:float(v.text) for c in x.findall('.//s:c',NS) if c.attrib.get('t','n')=='n' and (v:=c.find('s:v',NS)) is not None and v.text is not None}
            orig={'FcRn':cells('xl/worksheets/sheet1.xml'),'FcγR':cells('xl/worksheets/sheet2.xml')}
        require(all(v==orig[s][c] for s,cellmap in raw.items() for c,v in cellmap.items()), 'Source-cell export differs from original workbook')
        print('PASS: original private workbook matches all 160 exported source cells')
    else:
        print('Public scope: original workbook retained privately; cached source-cell export verified')
    artwork=root/'data/figures/reference/All_Figures.pptx'
    with zipfile.ZipFile(artwork) as z:
        slides=[n for n in z.namelist() if n.startswith('ppt/slides/slide') and n.endswith('.xml') and n[len('ppt/slides/slide'):-4].isdigit()]
        require(len(slides)==14, 'Unexpected integrated artwork slide count')
    print('PASS: final integrated artwork digest and 14-slide inventory')
    for row in wells:
        d=raw[row['sheet']]; c=float(row['concentration_ug_ml']); rlu=int(row['raw_RLU'])
        require(c>0 and rlu>0 and math.isclose(c,d[row['concentration_cell']],rel_tol=1e-13) and rlu==d[row['RLU_cell']], f'Well mismatch: {row}')
    require(Counter((r['panel'],r['reagent']) for r in wells)=={(p,g):8 for p in 'ABC' for g in (['Standard','GL','MSTHN','WT'] if p=='C' else ['Standard','GL','MSTHN'])}, 'Unexpected assay groups')
    print('PASS: 80 raw receptor wells and concentrations match archived source cells')
    working=root/'scripts/diet_switch_histology/working'; hist=root/'data/diet_switch/histology_locked'
    lock=json.loads((hist/'endpoint_lock.json').read_text()); prov=json.loads((hist/'provenance.json').read_text())
    require(sha(hist/'endpoint_lock.json')==prov['endpoint_lock_sha256'], 'Endpoint-lock mismatch')
    require(sha(working/'DSH05_unblind_5X.py')==lock['script_sha256'], 'Unblinding-script mismatch')
    require(sha(working/'DSH04D_points_HHL.json')==lock['pinned_E']['review_annotations.json'], 'Point-review hash mismatch')
    annotations=json.loads((working/'DSH04_annotations_HHL.json').read_text()); fields=annotations['fields']; overview={k:v for k,v in fields.items() if '_5X_' in k}
    require(len(fields)==48 and len(overview)==12 and all(v['complete'] for v in overview.values()) and sum(len(v['polygons']) for v in overview.values())==23, 'Blinded polygon inventory mismatch')
    points=json.loads((working/'DSH04D_points_HHL.json').read_text())['answers']; require(len(points)==144 and Counter(points.values())=={'vacuole':55,'not_vacuole':49,'nonparenchymal':33,'uncertain':7}, 'Point-answer inventory mismatch')
    for p in working.glob('*.py'): ast.parse(p.read_text(), filename=str(p))
    m=table(hist/'mouse_level.csv'); require(len(m)==12 and {int(r['original_mouse_number']) for r in m}==set(range(1,13)), 'Mouse inventory mismatch')
    for r in m:
        n=int(r['compact_px']); a=int(r['A_denominator_px']); b=int(r['B0_denominator_px']);require(0<=n<=a<=b and a>0, 'Invalid mask counts')
        require(math.isclose(100*n/a,float(r['A_pct']),abs_tol=1e-12) and math.isclose(100*n/b,float(r['B0_pct']),abs_tol=1e-12), 'H&E endpoint mismatch')
    # The original locked CSV and the normalized endpoint input must represent identical rows.
    require(m==table(root/'data/diet_switch/he_mouse_level.csv'), 'Archived and normalized H&E endpoints differ')
    print('PASS: H&E endpoint lock, script and point-review hashes; 23 polygons, 144 answers, 12 mouse-level endpoints')
    print('Scope: processed-source and endpoint replay; original TIFFs, point-stratum sampling key and frozen intermediate masks required for full historical image replay.')

if __name__=='__main__':main()
