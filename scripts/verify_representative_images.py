#!/usr/bin/env python3
"""Recompute the retrospective selection and authenticate lossless display/embedded images."""
import hashlib, json, zipfile, posixpath
from pathlib import Path
from xml.etree import ElementTree as ET
from PIL import Image
from export_histology_200x_full_fields import select, read_csv, PIN, ANIMAL, QC, FIELD, MANIFEST_SHA, require
ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'data/histology/representative'; F=ROOT/'data/figures/reference'
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
    j=json.loads((R/'export_report.json').read_text()); a=json.loads((R/'artwork_provenance.json').read_text())
    require(j['authenticated_tiffs']==12 and j['private_manifest_sha256']==MANIFEST_SHA and j['selection_input_sha256']==PIN,'Historical authentication metadata mismatch')
    panels, groups=select(*[read_csv(ROOT/x,PIN[x]) for x in [ANIMAL,QC,FIELD]])
    require(groups==j['groups'],'Recomputed group selection differs')
    reported={r['panel']:r for r in j['panels']}; require(len(reported)==12,'Panel count')
    require(len({r['blind_id'] for r in reported.values()})==12,'Unique fields')
    ap={r['panel']:r for r in a['selection_report']['panels']}
    files={}
    for m in panels:
        r=reported[m['panel']];require(all(r[k]==v for k,v in m.items()),'Selection mismatch '+m['panel'])
        require(all(ap[m['panel']][k]==v for k,v in r.items()),'Artwork report mismatch '+m['panel'])
        p=R/r['export_png']; data=p.read_bytes();require(sha(data)==r['export_png_sha256'],'PNG file identity '+m['panel'])
        with Image.open(p) as im:
            require(im.mode=='RGB' and im.size==(1600,1200),'PNG geometry')
            require(sha(b'1600x1200:RGB:'+im.tobytes())==r['rgb_sha256']==r['export_rgb_sha256'],'RGB identity '+m['panel'])
        require(r['export_box']==[0,0,1600,1200] and r['physical_calibration']=='UNVERIFIED','Export transform/calibration status')
        files[m['panel']]=data
    deck=F/'historical/Reference_Figures.pptx';fig=F/'historical/Figure6.png'
    require(sha(deck.read_bytes())==a['repository_artwork_sha256'][deck.name] and sha(fig.read_bytes())==a['sha256'][fig.name],'Final artwork checksum')
    ns={'p':'http://schemas.openxmlformats.org/presentationml/2006/main','a':'http://schemas.openxmlformats.org/drawingml/2006/main','r':'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}
    with zipfile.ZipFile(deck) as z:
        doc=ET.fromstring(z.read('ppt/slides/slide6.xml')); rel=ET.fromstring(z.read('ppt/slides/_rels/slide6.xml.rels')); targets={x.attrib['Id']:x.attrib['Target'] for x in rel};pics=doc.findall('.//p:pic',ns);require(len(pics)==12,'Figure 6 picture count');seen=set()
        for pic in pics:
            name=pic.find('p:nvPicPr/p:cNvPr',ns).attrib['name'];panel=name.split()[-1];require(panel in files and panel not in seen,'Unexpected picture name');seen.add(panel)
            blip=pic.find('.//a:blip',ns);target=targets[blip.attrib['{'+ns['r']+'}embed']];target=target.lstrip('/') if target.startswith('/') else posixpath.normpath(posixpath.join('ppt/slides',target));require(z.read(target)==files[panel],'Embedded PNG mismatch '+panel)
            crop=pic.find('.//a:srcRect',ns);require(crop is None or all(int(v)==0 for v in crop.attrib.values()),'Nonzero crop '+panel)
            ext=pic.find('p:spPr/a:xfrm/a:ext',ns);require(abs(int(ext.attrib['cx'])/int(ext.attrib['cy'])-4/3)<1e-5,'Picture aspect ratio '+panel)
        require(seen==set(files),'Missing panels')
    print('PASS 12/12 retrospective selection, lossless source PNGs and embedded artwork; original annotations retained, physical calibration UNVERIFIED')
if __name__=='__main__':main()
