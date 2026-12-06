#!/usr/bin/env python3
"""Create a blinded 5X reference review from the authenticated DSH04/04C packages.
No treatment key or candidate overlay is read. Existing files are not overwritten.
"""
import argparse,csv,hashlib,io,json,random,re,zipfile,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
SEED=2026113004

def digest(b): return hashlib.sha256(b).hexdigest()
def identity(m): return digest(json.dumps(m,sort_keys=True,separators=(',',':')).encode())
def require(test,msg):
    if not test: raise ValueError(msg)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--review-zip',type=Path,default=ROOT/'results/DSH04_blinded_review/DSH04_review_package.zip')
    p.add_argument('--qc-zip',type=Path,default=ROOT/'results/DSH04C_5X_denominator_sensitivity/DSH04C_blinded_QC.zip')
    p.add_argument('--output',type=Path,default=ROOT/'results/DSH04D_5X_reference')
    args=p.parse_args();out=args.output
    require(not out.exists(),f'Preserve existing output: {out}')
    out.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(args.review_zip) as z,zipfile.ZipFile(args.qc_zip) as q:
        old=json.loads(z.read('manifest.json'));rid=old['review_id']
        require(identity({k:v for k,v in old.items() if k!='review_id'})==rid,'Review manifest hash mismatch')
        a=q.read('review_annotations.json');ann=json.loads(a);report=q.read('report.txt').decode()
        require(ann['review_id']==rid and 'PASS_DSH04C_DENOMINATOR_SENSITIVITY' in report and 'Mode: EPYC authenticated original masks' in report and digest(a) in report,'DSH04C provenance mismatch')
        fields=sorted((r for r in old['fields'] if r['mag']==5),key=lambda r:r['id'])
        expected={f'L{i:02d}_5X_F01' for i in range(1,13)}
        require(len(fields)==12 and {r['id'] for r in fields}==expected and all(ann['fields'][r]['complete'] for r in expected),'Missing completed 5X reviews')
        csvbytes=q.read('blinded_5X_exclusion_QC.csv'); rows=list(csv.DictReader(io.StringIO(csvbytes.decode())))
        require(len(rows)==12 and {r['blind_field'] for r in rows}==expected,'DSH04C CSV inventory mismatch')
        rng=random.Random(SEED);tiles=[];reserve=[]
        for f in fields:
            grid=[(x,y) for y in range(0,1200,400) for x in range(0,1600,400)]
            x,y=grid.pop(rng.randrange(len(grid)));x2,y2=grid[rng.randrange(len(grid))]
            for dest,suffix,xx,yy in [(tiles,'T1',x,y),(reserve,'T2',x2,y2)]:
                dest.append(dict(id=f['id']+'_'+suffix,field=f['id'],x=xx,y=yy,w=400,h=400))
        rng.shuffle(tiles)
        m=dict(schema='DSH04D_5X_reference_v1',seed=SEED,fields=fields,tiles=tiles,parent_review_id=rid,exclusion_annotation_sha256=digest(a),denominator_csv_sha256=digest(csvbytes))
        m['review_id']=identity(m)
        # Reuse the original, previously delivered offline interface in tile-only mode.
        html=z.read('review.html').decode()
        html,n=re.subn(r'const M=.*?, F=Object\.fromEntries',lambda _: 'const M='+json.dumps(m,separators=(',',':'))+', F=Object.fromEntries',html,count=1,flags=re.S)
        require(n==1,'Unexpected HTML template')
        replacements={"DSH04 • Blinded histology review":"DSH04D • 5X reference vacuoles", "mode='fields', idx=0":"mode='tiles', idx=0", "DSH04_annotation_v1":"DSH04D_reference_annotation_v1", "DSH04_annotations_":"DSH04D_annotations_", "<button id=\"fields\">1. Field exclusions</button>":"<button id=\"fields\" style=\"display:none\">Field exclusions</button>", "<button id=\"tiles\">2. Reference tiles</button>":"<button id=\"tiles\" style=\"display:none\">Reference tiles</button>", "Fields ${a}/48 • Tiles ${b}/36":"Reference tiles ${b}/12", "Trace all visually identifiable hepatocellular vacuoles on the original tile, not just round white spaces. Use uncertain for genuinely ambiguous regions. Do not trace vessels.":"Trace identifiable hepatocellular vacuoles on the original 5X tile. Use uncertain for unresolved structures or regions. Do not guess. Mark complete even if no vacuoles are identifiable. Use whole-field context if helpful."}
        for before,after in replacements.items():
            require(before in html,'Template mismatch: '+before);html=html.replace(before,after)
        with tempfile.TemporaryDirectory(prefix='.DSH04D_',dir=out.parent) as tmp:
            stage=Path(tmp)/out.name; pack=stage/'review_package';pack.mkdir(parents=True);(pack/'images').mkdir()
            for f in fields:
                name='images/'+f['id']+'.png';b=z.read(name);require(digest(b)==f['image_sha256'],name+' hash mismatch');(pack/name).write_bytes(b)
            (pack/'manifest.json').write_text(json.dumps(m,indent=2)+'\n')
            (pack/'review.html').write_text(html,encoding='utf-8')
            (pack/'README.txt').write_text('DSH04D: 12 blinded 5X reference tiles, one per mouse. Extract all files and open review.html. Outline only confidently identifiable hepatocellular vacuoles on the original image. Mark uncertain structures/regions as uncertain, and note if a tile cannot be interpreted at 5X. Do not annotate vascular lumens or artifacts as vacuoles. Mark each tile reviewed even if no vacuoles are present. Previous field exclusions remain unchanged and will be applied during scoring; no need to repeat them. Export checkpoint JSON with reviewer ID. No group comparisons. If the algorithm is tuned on these tiles, evaluate a separate reserved set. Biological validity is not assumed.\n')
            (stage/'reserved_tiles.json').write_text(json.dumps({'review_id':m['review_id'],'tiles':reserve},indent=2)+'\n')
            with zipfile.ZipFile(stage/'DSH04D_5X_reference_review.zip','w',compression=zipfile.ZIP_STORED) as dest:
                for f in sorted(pack.rglob('*')):
                    if f.is_file(): dest.write(f,f.relative_to(pack))
            (stage/'report.txt').write_text(f'Review ID: {m["review_id"]}\n12 5X reference tiles; 12 disjoint reserved tiles. No candidate overlays or treatment assignments.\nPASS_DSH04D_PREPARATION\n')
            stage.rename(out)
    print((out/'report.txt').read_text());print(out/'DSH04D_5X_reference_review.zip')
if __name__=='__main__':main()
