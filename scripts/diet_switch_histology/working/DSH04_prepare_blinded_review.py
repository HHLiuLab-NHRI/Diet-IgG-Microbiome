#!/usr/bin/env python3
"""Prepare an offline, blinded H&E review package. No treatment comparisons."""
import csv, hashlib, json, random, shutil, tempfile, zipfile
from pathlib import Path
import numpy as np
from PIL import Image

ROOT=Path(__file__).resolve().parent.parent
RESULTS=ROOT/'results'
D2=RESULTS/'DSH02_tissue_segmentation'
D3=RESULTS/'DSH03_vacuole_candidates'
OUT=RESULTS/'DSH04_blinded_review'
SEED=20261130

def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b)
    return h.hexdigest()
def read_csv(p):
    with p.open(newline='',encoding='utf-8') as f: return list(csv.DictReader(f))
def mask(p):
    with Image.open(p) as im: a=np.array(im)
    require(a.shape==(1200,1600) and np.isin(a,[0,255]).all(),str(p))
    return a>0

def main():
    require(not OUT.exists(),f'Preserve existing output: {OUT}')
    a=read_csv(D2/'blinded_QC'/'blinded_tissue_QC.csv')
    b=read_csv(D3/'blinded_QC'/'blinded_candidate_QC.csv')
    expected={f'L{i:02d}_{m}X_F{f:02d}' for i in range(1,13) for m,n in [(5,1),(20,3)] for f in range(1,n+1)}
    require(len(a)==len(b)==48 and {r['blind_field'] for r in a}=={r['blind_field'] for r in b}==expected,'Unexpected field inventory')
    a={r['blind_field']:r for r in a}; b={r['blind_field']:r for r in b}
    # Review order and tile selection independent of treatment and segmentation.
    rng=random.Random(SEED); codes=sorted(expected); rng.shuffle(codes)
    with tempfile.TemporaryDirectory(prefix='.DSH04_',dir=RESULTS) as tmp:
        stage=Path(tmp)/OUT.name; pack=stage/'review_package'; images=pack/'images'; images.mkdir(parents=True)
        fields=[]; tiles=[]; reserve=[]
        for code in codes:
            q=b[code]; p=a[code]; mag=int(q['magnification_label'])
            require(q['source_sha256']==p['source_sha256'] and q['provisional_eligible_px']==p['provisional_eligible_px'],code+' provenance mismatch')
            src=D2/'blinded_local'/'images'/f'{code}.png'; ov=D3/'blinded_local'/'overlays'/f'{code}.jpg'
            eligp=D2/'blinded_local'/'masks'/f'{code}_eligible_provisional.png'; elig=mask(eligp)
            require(int(elig.sum())==int(q['provisional_eligible_px']),code+' eligible count mismatch')
            for suffix,key in [('raw_pale','raw_pale_px'),('compact_candidate','compact_candidate_px'),('flagged','flagged_px')]:
                mp=D3/'blinded_local'/'masks'/f'{code}_{suffix}.png'; mm=mask(mp)
                require(int(mm.sum())==int(q[key]) and not (mm&~elig).any(),code+' candidate mask mismatch: '+suffix)
            with Image.open(src) as im:
                require(im.mode=='RGB' and im.size==(1600,1200),code+' RGB format')
                # Re-encode decoded RGB without metadata (lossless).
                Image.fromarray(np.array(im)).save(images/f'{code}.png')
            with Image.open(ov) as im:
                require(im.size==(1600,1200),code+' overlay format')
                Image.fromarray(np.array(im.convert('RGB'))).save(images/f'{code}_overlay.jpg',quality=95,subsampling=0)
            fields.append(dict(id=code,mouse=q['blind_mouse'],mag=mag,width=1600,height=1200,
                source_sha256=q['source_sha256'],image_sha256=sha(images/f'{code}.png'),
                eligible_sha256=sha(eligp),compact_sha256=sha(D3/'blinded_local'/'masks'/f'{code}_compact_candidate.png')))
            if mag==20:
                # 12 nonoverlapping 400-pixel tiles. Sample one uniformly; reserve a second
                # for future validation if the screening algorithm needs tuning.
                grid=[(x,y) for y in range(0,1200,400) for x in range(0,1600,400)]
                x,y=grid.pop(rng.randrange(len(grid))); x2,y2=grid[rng.randrange(len(grid))]
                tiles.append(dict(id=code+'_T1',field=code,x=x,y=y,w=400,h=400))
                reserve.append(dict(id=code+'_T2',field=code,x=x2,y=y2,w=400,h=400))
        rng.shuffle(tiles)
        manifest=dict(schema='DSH04_review_v1',seed=SEED,fields=fields,tiles=tiles)
        identity=hashlib.sha256(json.dumps(manifest,sort_keys=True,separators=(',',':')).encode()).hexdigest()
        manifest['review_id']=identity
        (pack/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
        (stage/'reserved_tiles_not_for_initial_review.json').write_text(json.dumps({'review_id':identity,'tiles':reserve},indent=2)+'\n')
        (pack/'review.html').write_text(HTML.replace('__MANIFEST__',json.dumps(manifest,separators=(',',':'))),encoding='utf-8')
        (pack/'README.txt').write_text(README,encoding='utf-8')
        with zipfile.ZipFile(stage/'DSH04_review_package.zip','w',compression=zipfile.ZIP_STORED) as z:
            for p in sorted(pack.rglob('*')):
                if p.is_file(): z.write(p,p.relative_to(pack))
        (stage/'report.txt').write_text(f'Review ID: {identity}\nFields: {len(fields)}\nReference tiles: {len(tiles)}\nReserved tiles: {len(reserve)}\nNo group comparisons. Review pending.\nPASS_DSH04_PREPARATION\n')
        stage.rename(OUT)
    print((OUT/'report.txt').read_text());print('Open:',OUT/'review_package'/'review.html');print('Portable package:',OUT/'DSH04_review_package.zip')

README='''DSH04: blinded H&E review (not a final quantification)
Open review.html in a modern desktop browser after extracting the ENTIRE folder.
Do not open the treatment key. Review original images first. Field review: mark
major vascular lumens/portal nonparenchymal structures (including blood-filled
lumens), obvious tears/folds/artifact, and obvious envelope errors requiring
EXCLUSION. Do not exclude normal sinusoidal network or plausible steatotic
hepatocytes. Do not exclude tissue for looking fatty. Draw polygons by clicking
vertices; close the polygon with the button. A reviewed field may have zero
polygons; explicitly mark each field complete. Record any uncertainty in notes.
Reference tiles: draw ALL visually identifiable hepatocellular vacuoles in the
400x400 tile on the original image, including those the algorithm might miss.
Use uncertain polygons where interpretation is genuinely indeterminate. Do not
trace vessels or sinusoids as vacuoles. Partial vacuoles at tile boundaries may
be clipped to the tile. Major exclusions from field review are applied later.
Context button shows the whole original field with the tile location. No
candidate overlay is available in reference mode. Use an experienced histology
reviewer, ideally with pathologist adjudication if needed. No group information
is in the review pack. Save a JSON checkpoint regularly; resume by importing it.
Final JSON must contain explicit completion of all 48 fields and 36 tiles.
Do not modify the JSON manually. Upload ONLY the completed JSON to the analyst.
This is an initial independent reference assessment, not a validated clinical
steatosis classifier. If thresholds are tuned using these tiles, use a separate
reserved set for confirmation. Retain originals and versioned review records.
'''

HTML=r'''<!DOCTYPE html><html><head><meta charset="utf-8"><title>DSH04 blinded review</title><style>
body{font-family:system-ui,sans-serif;margin:16px;background:#f2f4f7;color:#1d2731}button,select,input,textarea{font:inherit;margin:3px;padding:5px}button{cursor:pointer}textarea{width:96%;height:55px}#panel{display:flex;gap:14px;align-items:flex-start}#side{width:330px;flex-shrink:0}#viewport{overflow:auto;max-width:calc(100vw - 390px);max-height:77vh;background:#222}canvas{display:block;cursor:crosshair}#status{font-weight:bold}small{color:#4b5563}.active{background:#d5e7f0}#note{color:#8b3e18}#context{max-width:100%;display:none}h2{margin:0 0 8px}label{display:block}</style></head><body>
<h2>DSH04 • Blinded histology review</h2><div id="status"></div><div><label style="display:inline">Reviewer <input id="reviewer" placeholder="Reviewer ID"></label><button id="save">Export checkpoint JSON</button><label style="display:inline">Resume <input id="load" type="file" accept=".json"></label></div>
<div><button id="fields">1. Field exclusions</button><button id="tiles">2. Reference tiles</button><button id="prev">Previous</button><button id="next">Next</button><select id="jump"></select><button id="zoomOut">− zoom</button><button id="zoomIn">+ zoom</button><button id="toggle">Show candidate overlay</button></div>
<div id="panel"><div id="viewport"><canvas id="canvas"></canvas></div><div id="side"><p id="instruction"></p><label>Polygon class <select id="kind"></select></label><button id="close">Close polygon</button><button id="undoVertex">Undo vertex</button><button id="cancel">Cancel draft</button><button id="undoPoly">Undo last polygon</button><button id="clear">Clear all polygons</button><p><small>Click vertices along the structure. Close with at least three points. No automatic classification.</small></p><label>Notes <textarea id="notes"></textarea></label><button id="complete">Mark reviewed & next</button><button id="contextBtn">Show whole-field context</button><canvas id="context"></canvas><p id="note"></p><p><small>Export checkpoints frequently. Closing this page does not guarantee preservation of unsaved work.</small></p></div></div>
<script>"use strict";
const M=__MANIFEST__, F=Object.fromEntries(M.fields.map(x=>[x.id,x])), T=Object.fromEntries(M.tiles.map(x=>[x.id,x]));
const $=id=>document.getElementById(id), C=$('canvas'), ctx=C.getContext('2d');
let S={schema:'DSH04_annotation_v1',review_id:M.review_id,reviewer:'',fields:{},tiles:{}}, mode='fields', idx=0, draft=[], zoom=1, overlay=false, current=null, image=null, imgToken=0;
const list=()=>M[mode]; const item=()=>list()[idx]; const record=()=>S[mode][item().id]||(S[mode][item().id]={polygons:[],notes:'',complete:false});
const geom=()=>mode==='fields'?{field:item().id,x:0,y:0,w:1600,h:1200}:item();
const colors={vessel:'#28b4ff',artifact:'#ed9d22',envelope_error:'#9e72e6',vacuole:'#00c96a',uncertain:'#eeb52e'};
function msg(t){$('note').textContent=t}function changed(){record().complete=false;status()}
function status(){let a=Object.values(S.fields).filter(r=>r.complete).length,b=Object.values(S.tiles).filter(r=>r.complete).length;$('status').textContent=`${mode==='fields'?'Field':'Tile'} ${idx+1}/${list().length}: ${item().id} | ${record().complete?'REVIEWED':'PENDING'} | Fields ${a}/48 • Tiles ${b}/36`;}
function draw(){if(!image||!image.complete||!image.naturalWidth)return;const g=geom();C.width=g.w;C.height=g.h;C.style.width=(g.w*zoom)+'px';C.style.height=(g.h*zoom)+'px';ctx.drawImage(image,g.x,g.y,g.w,g.h,0,0,g.w,g.h);
 function poly(p,closed){if(!p.points.length)return;ctx.beginPath();p.points.forEach(([x,y],i)=>i?ctx.lineTo(x-g.x,y-g.y):ctx.moveTo(x-g.x,y-g.y));ctx.strokeStyle=colors[p.kind]||'#fff';ctx.lineWidth=2/zoom;if(closed){ctx.closePath();ctx.fillStyle=(colors[p.kind]||'#ffffff')+'38';ctx.fill()}ctx.stroke();if(!closed){ctx.fillStyle=ctx.strokeStyle;for(const [x,y] of p.points){ctx.beginPath();ctx.arc(x-g.x,y-g.y,3/zoom,0,Math.PI*2);ctx.fill()}}}
 for(const p of record().polygons)poly(p,true);poly({kind:$('kind').value,points:draft},false);
}
function loadImage(){let token=++imgToken,g=geom(), im=new Image();image=null;ctx.clearRect(0,0,C.width,C.height);im.onload=()=>{if(token!==imgToken)return;image=im;draw()};im.onerror=()=>msg('Cannot load image. Extract the entire review package.');im.src='images/'+g.field+(mode==='fields'&&overlay?'_overlay.jpg':'.png')}
function refresh(){draft=[];overlay=false;$('context').style.display='none';$('contextBtn').style.display=mode==='tiles'?'inline-block':'none';$('toggle').style.display=mode==='fields'?'inline-block':'none';$('toggle').textContent='Show candidate overlay';$('kind').innerHTML=(mode==='fields'?['vessel','artifact','envelope_error']:['vacuole','uncertain']).map(k=>`<option value="${k}">${k.replaceAll('_',' ')}</option>`).join('');$('instruction').textContent=mode==='fields'?'Outline major vessel lumens (even blood-filled), nonparenchymal portal structures, and obvious artifacts or envelope errors. Keep normal sinusoidal spaces and plausible hepatocytes.':'Trace all visually identifiable hepatocellular vacuoles on the original tile, not just round white spaces. Use uncertain for genuinely ambiguous regions. Do not trace vessels.';$('notes').value=record().notes;$('jump').innerHTML=list().map((r,i)=>`<option value="${i}">${r.id}</option>`).join('');$('jump').value=idx;zoom=mode==='fields'?Math.min(1,Math.max(.4,(window.innerWidth-410)/1600)):1.6;status();msg('');loadImage()}
function nav(m,i){if(draft.length&&!confirm('Discard unfinished polygon?'))return;mode=m;idx=Math.max(0,Math.min(i,list().length-1));refresh()}
$('fields').onclick=()=>nav('fields',0);$('tiles').onclick=()=>{if(Object.values(S.fields).filter(r=>r.complete).length<48&&!confirm('Field exclusions are not all complete. Continue to tiles?'))return;nav('tiles',0)};$('prev').onclick=()=>nav(mode,idx-1);$('next').onclick=()=>nav(mode,idx+1);$('jump').onchange=e=>nav(mode,+e.target.value);
$('zoomIn').onclick=()=>{zoom=Math.min(4,zoom*1.25);draw()};$('zoomOut').onclick=()=>{zoom=Math.max(.25,zoom/1.25);draw()};$('toggle').onclick=()=>{overlay=!overlay;$('toggle').textContent=overlay?'Show original':'Show candidate overlay';loadImage()};
C.onclick=e=>{if(!image)return;const r=C.getBoundingClientRect(),g=geom();draft.push([Math.round(Math.max(0,Math.min(g.w-1,(e.clientX-r.left)*g.w/r.width)))+g.x,Math.round(Math.max(0,Math.min(g.h-1,(e.clientY-r.top)*g.h/r.height)))+g.y]);draw()};
$('close').onclick=()=>{if(draft.length<3){msg('Use at least 3 vertices.');return}record().polygons.push({kind:$('kind').value,points:draft});draft=[];changed();draw();msg('Polygon saved in session.')};$('undoVertex').onclick=()=>{draft.pop();draw()};$('cancel').onclick=()=>{draft=[];draw()};$('undoPoly').onclick=()=>{record().polygons.pop();changed();draw()};$('clear').onclick=()=>{if(confirm('Remove all polygons for this item?')){draft=[];record().polygons=[];changed();draw()}};$('notes').oninput=()=>{record().notes=$('notes').value;changed()};$('kind').onchange=()=>{if(draft.length){msg('Finish or cancel the current polygon before changing class.');}draw()};
$('complete').onclick=()=>{if(draft.length){msg('Close or cancel the draft polygon first.');return}record().complete=true;status();if(idx<list().length-1)nav(mode,idx+1);else msg('Last item reached. Export checkpoint JSON.')};
$('contextBtn').onclick=()=>{if(mode!=='tiles')return;const t=item(),im=new Image(),c=$('context');im.onload=()=>{if(mode!=='tiles'||item().id!==t.id)return;c.width=320;c.height=240;c.style.display='block';let x=c.getContext('2d');x.drawImage(im,0,0,320,240);x.strokeStyle='#00ffff';x.lineWidth=2;x.strokeRect(t.x/5,t.y/5,t.w/5,t.h/5)};im.src='images/'+t.field+'.png'};
$('save').onclick=()=>{if(draft.length){msg('Close or cancel draft polygon before exporting.');return}S.reviewer=$('reviewer').value.trim();if(!S.reviewer){msg('Enter reviewer ID first.');return}let b=new Blob([JSON.stringify(S,null,2)+'\n'],{type:'application/json'}),u=URL.createObjectURL(b),a=document.createElement('a');a.href=u;a.download='DSH04_annotations_'+S.reviewer.replace(/[^a-zA-Z0-9_-]/g,'_')+'.json';a.click();setTimeout(()=>URL.revokeObjectURL(u),1000);msg('Checkpoint exported. Keep previous versions.')};
$('load').onchange=async e=>{try{let s=JSON.parse(await e.target.files[0].text());if(s.schema!=='DSH04_annotation_v1'||s.review_id!==M.review_id)throw Error('Wrong review package');for(const [k,lookup,allowed] of [['fields',F,['vessel','artifact','envelope_error']],['tiles',T,['vacuole','uncertain']]]){if(!s[k]||typeof s[k]!=='object')throw Error('Invalid records');for(const [id,r] of Object.entries(s[k])){if(!lookup[id]||!Array.isArray(r.polygons)||typeof r.complete!=='boolean'||typeof r.notes!=='string')throw Error('Invalid item '+id);let g=k==='fields'?{x:0,y:0,w:1600,h:1200}:lookup[id];for(const p of r.polygons){if(!allowed.includes(p.kind)||!Array.isArray(p.points)||p.points.length<3||p.points.some(v=>!Array.isArray(v)||v.length!==2||!v.every(Number.isInteger)||v[0]<g.x||v[0]>=g.x+g.w||v[1]<g.y||v[1]>=g.y+g.h))throw Error('Invalid polygon '+id)}}}S=s;$('reviewer').value=s.reviewer||'';refresh();msg('Checkpoint imported.');}catch(err){msg(err.message)}finally{e.target.value=''}};
refresh();</script></body></html>'''
if __name__=='__main__':main()
