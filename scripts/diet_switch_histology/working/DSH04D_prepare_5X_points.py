#!/usr/bin/env python3
"""DSH04D replacement: stratified blinded pixel reference review, 12/mouse.
Default inputs are the authenticated DSH04/04C results on EPYC. No treatment key.
The scoring key is retained outside the reviewer ZIP. All points sampled without
replacement within strata. No segmentation changes or group comparisons.
"""
import argparse,csv,hashlib,io,json,random,tempfile,zipfile
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw
ROOT=Path(__file__).resolve().parent.parent
SEED=2026113005
COUNTS={'green':4,'yellow':3,'small_pale':2,'remaining':3}
def sha(b):return hashlib.sha256(b).hexdigest()
def canonical(x):return json.dumps(x,sort_keys=True,separators=(',',':')).encode()
def require(ok,msg):
    if not ok:raise ValueError(msg)
def mask(p):
    with Image.open(p) as im:a=np.array(im)
    require(a.shape==(1200,1600) and np.isin(a,[0,255]).all(),str(p)+' invalid mask')
    return a>0
HTML=r'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>DSH04D • Point review</title>
<style>
*{box-sizing:border-box}body{font:16px system-ui,sans-serif;background:#f2f4f7;color:#182333;margin:0}main{max-width:1100px;margin:auto;padding:18px}h1{font-size:23px;margin:0 0 8px}p{margin:8px 0;line-height:1.45}header,.panel{background:white;border:1px solid #d5dbe3;border-radius:12px;padding:14px;margin-bottom:12px}button,input,select{font:inherit;padding:9px 13px;border:1px solid #bbc5d2;border-radius:8px;background:white;color:#182333}button{cursor:pointer}button:hover{background:#e7eef7}button:disabled{opacity:.45;cursor:default}button.selected{outline:3px solid #1765ae;background:#e5f0ff}button.primary{background:#155d9e;color:white}button.primary:hover{background:#10497c}#choices{display:grid;grid-template-columns:repeat(4,1fr);gap:8px;margin-top:10px}#choices button{min-height:60px;text-align:left}#view{display:flex;gap:16px;align-items:center;justify-content:center;flex-wrap:wrap}canvas{max-width:100%;image-rendering:pixelated;background:#ddd;border:1px solid #bbc5d2;display:block}#detail{width:min(100%,540px);height:auto}#context{width:320px;height:auto}label{font-size:14px} .line{display:flex;gap:8px;align-items:center;flex-wrap:wrap}#status{font-weight:600}progress{width:100%;height:12px}#msg{color:#8c4b00;font-size:14px}small{color:#506075} @media(max-width:700px){#choices{grid-template-columns:1fr 1fr}#context{width:220px}}
</style><main><header><h1>DSH04D — Blinded 5X point review</h1><p>Classify <b>only the pixel at the exact centre of the crosshair</b>, using the surrounding morphology. Do not classify the nearest object if the target is outside it. No polygons. If uncertain, choose Uncertain.</p><div class="line"><label>Reviewer ID <input id="reviewer" placeholder="e.g. HHL" size="12"></label><button id="export" class="primary">Export checkpoint JSON</button><button id="import">Import checkpoint</button><input id="file" type="file" accept=".json,application/json" hidden></div><p id="status"></p><progress id="progress" max="144" value="0"></progress><div id="msg" role="status"></div></header>
<section class="panel"><div class="line"><button id="prev">← Previous</button><button id="next">Next →</button><button id="pending">Next unanswered</button><label>Crop size <select id="zoom"><option value="120">120 px (close)</option><option value="180" selected>180 px</option><option value="300">300 px (wide)</option></select></label><label><input type="checkbox" id="cross" checked> Crosshair</label></div><p id="point"></p><div id="view"><div><canvas id="detail" width="540" height="540"></canvas><small>Original 5X image enlarged digitally; not additional optical detail.</small></div><div><canvas id="context" width="320" height="240"></canvas><small>Whole field — target marked.</small></div></div><div id="choices"><button data-value="vacuole">1 · Vacuole<br><small>Target inside a recognizable hepatocellular vacuole</small></button><button data-value="not_vacuole">2 · Not vacuole<br><small>Other tissue or non-vacuolar space</small></button><button data-value="uncertain">3 · Uncertain<br><small>Cannot confidently distinguish at 5X</small></button><button data-value="nonparenchymal">4 · Vessel / artifact<br><small>Target within vessel lumen or obvious artifact</small></button></div><p><small>Keys 1–4 classify and advance; ←/→ navigate. A checkpoint may be exported at any time. Do not consult earlier overlays.</small></p></section></main>
<script>
const M=__MANIFEST__, P=M.points, allowed=['vacuole','not_vacuole','uncertain','nonparenchymal'], $=id=>document.getElementById(id), key='DSH04D_points_'+M.review_id;
let answers={},idx=0,serial=0,ready=false;const cache=new Map();
function valid(d){return d&&d.schema==='DSH04D_point_annotations_v1'&&d.review_id===M.review_id&&typeof d.reviewer==='string'&&d.answers&&typeof d.answers==='object'&&!Array.isArray(d.answers)&&Object.entries(d.answers).every(([k,v])=>P.some(p=>p.id===k)&&allowed.includes(v))}
function data(){return {schema:'DSH04D_point_annotations_v1',review_id:M.review_id,reviewer:$('reviewer').value.trim(),answers:{...answers}}}
function save(){try{localStorage.setItem(key,JSON.stringify(data()))}catch(e){$('msg').textContent='Browser storage unavailable. Export checkpoints manually.'}}
function load(d){if(!valid(d))throw Error('Checkpoint does not match this review');answers={...d.answers};$('reviewer').value=d.reviewer;const k=P.findIndex(p=>!answers[p.id]);idx=k<0?0:k;save();render()}
function getImage(f){if(!cache.has(f)){cache.set(f,new Promise((resolve,reject)=>{const im=new Image();im.onload=()=>resolve(im);im.onerror=()=>reject(Error('Cannot open original image '+f+'. Extract the entire ZIP.'));im.src='images/'+f+'.png'}))}return cache.get(f)}
function cross(ctx,x,y){ctx.lineWidth=3;for(const color of ['#ffffff','#101820']){ctx.strokeStyle=color;ctx.lineWidth=color==='#ffffff'?5:2;ctx.beginPath();for(const [a,b,c,d] of [[-22,0,-5,0],[5,0,22,0],[0,-22,0,-5],[0,5,0,22]]){ctx.moveTo(x+a,y+b);ctx.lineTo(x+c,y+d)}ctx.stroke()}}
function state(){const n=Object.keys(answers).length;$('status').textContent=`Completed ${n}/${P.length} · ${P.length-n} remaining`;$('progress').max=P.length;$('progress').value=n;$('prev').disabled=idx===0;$('next').disabled=idx===P.length-1;$('pending').disabled=n===P.length;for(const b of document.querySelectorAll('[data-value]')){b.disabled=!ready;b.classList.toggle('selected',answers[P[idx].id]===b.dataset.value)}$('point').textContent=`Point ${idx+1} of ${P.length} · ${P[idx].id} · ${answers[P[idx].id]||'unanswered'}`}
async function render(){const token=++serial,p=P[idx];ready=false;state();try{const im=await getImage(p.field);if(token!==serial)return;const c=$('detail'),ctx=c.getContext('2d'),s=Number($('zoom').value),factor=c.width/s;ctx.imageSmoothingEnabled=false;ctx.fillStyle='#ddd';ctx.fillRect(0,0,c.width,c.height);ctx.drawImage(im,(s/2-p.x-.5)*factor,(s/2-p.y-.5)*factor,im.width*factor,im.height*factor);if($('cross').checked)cross(ctx,c.width/2,c.height/2);const w=$('context'),wc=w.getContext('2d');wc.imageSmoothingEnabled=true;wc.drawImage(im,0,0,w.width,w.height);if($('cross').checked)cross(wc,(p.x+.5)*w.width/im.width,(p.y+.5)*w.height/im.height);ready=true;state()}catch(e){if(token===serial)$('msg').textContent=e.message}}
function go(i){idx=Math.min(P.length-1,Math.max(0,i));render()}
function nextPending(){for(let j=1;j<=P.length;j++){const i=(idx+j)%P.length;if(!answers[P[i].id]){go(i);return}}state();$('msg').textContent='All points reviewed. Export the final JSON.'}
function classify(v){if(!ready)return;answers[P[idx].id]=v;save();nextPending()}
for(const b of document.querySelectorAll('[data-value]'))b.onclick=()=>classify(b.dataset.value);
$('prev').onclick=()=>go(idx-1);$('next').onclick=()=>go(idx+1);$('pending').onclick=nextPending;$('zoom').onchange=render;$('cross').onchange=render;$('reviewer').oninput=save;
$('export').onclick=()=>{const d=data();if(!d.reviewer){$('msg').textContent='Enter a reviewer ID first.';$('reviewer').focus();return}const url=URL.createObjectURL(new Blob([JSON.stringify(d,null,2)+'\n'],{type:'application/json'}));const a=document.createElement('a');a.href=url;a.download='DSH04D_points_'+d.reviewer.replace(/[^a-zA-Z0-9_-]/g,'_')+'.json';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);$('msg').textContent='Checkpoint exported. Keep the file.'};
$('import').onclick=()=>$('file').click();$('file').onchange=async()=>{try{const f=$('file').files[0];if(f)load(JSON.parse(await f.text()))}catch(e){$('msg').textContent=e.message}$('file').value=''};
document.addEventListener('keydown',e=>{if(['INPUT','SELECT','TEXTAREA','BUTTON'].includes(document.activeElement.tagName)||e.ctrlKey||e.altKey||e.metaKey)return;if(['1','2','3','4'].includes(e.key)){e.preventDefault();classify(allowed[Number(e.key)-1])}else if(e.key==='ArrowLeft'){e.preventDefault();go(idx-1)}else if(e.key==='ArrowRight'){e.preventDefault();go(idx+1)}});
try{const s=localStorage.getItem(key);if(s){const d=JSON.parse(s);if(valid(d)){answers=d.answers;$('reviewer').value=d.reviewer;const i=P.findIndex(p=>!answers[p.id]);idx=i<0?0:i}}}catch(e){}render();
</script></html>'''

def main():
    p=argparse.ArgumentParser();p.add_argument('--review-zip',type=Path,default=ROOT/'results/DSH04_blinded_review/DSH04_review_package.zip');p.add_argument('--qc-zip',type=Path,default=ROOT/'results/DSH04C_5X_denominator_sensitivity/DSH04C_blinded_QC.zip');p.add_argument('--mask-dir',type=Path,default=ROOT/'results/DSH04C_5X_denominator_sensitivity/blinded_local/masks');p.add_argument('--output',type=Path,default=ROOT/'results/DSH04D_5X_points');args=p.parse_args();out=args.output
    require(not out.exists(),f'Preserve existing output: {out}');out.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(args.review_zip) as z,zipfile.ZipFile(args.qc_zip) as q,tempfile.TemporaryDirectory(prefix='.DSH04D_points_',dir=out.parent) as tmp:
        m=json.loads(z.read('manifest.json'));rid=m['review_id'];require(sha(canonical({k:v for k,v in m.items() if k!='review_id'}))==rid,'Parent manifest mismatch')
        a=q.read('review_annotations.json');ann=json.loads(a);report=q.read('report.txt').decode();require(ann['review_id']==rid and rid in report and sha(a) in report and 'PASS_DSH04C_DENOMINATOR_SENSITIVITY' in report and 'Mode: EPYC authenticated original masks' in report,'DSH04C provenance mismatch')
        cb=q.read('blinded_5X_exclusion_QC.csv');rows={r['blind_field']:r for r in csv.DictReader(io.StringIO(cb.decode()))};fields={r['id']:r for r in m['fields'] if r['mag']==5};expected={f'L{i:02d}_5X_F01' for i in range(1,13)};require(set(fields)==set(rows)==expected and all(ann['fields'][f]['complete'] for f in fields),'Expected 12 completed 5X reviews')
        stage=Path(tmp)/out.name;pack=stage/'review_package';(pack/'images').mkdir(parents=True);private=stage/'scoring_key_keep_local';private.mkdir();rng=random.Random(SEED);records=[];hashes={};pop=[]
        for f in sorted(fields):
            row=rows[f];b=z.read('images/'+f+'.png');require(sha(b)==fields[f]['image_sha256'],f+' image hash mismatch');(pack/'images'/f'{f}.png').write_bytes(b)
            paths={s:args.mask_dir/f'{f}_{s}.png' for s in ['eligible_reviewed','compact_reviewed','flagged_reviewed','raw_pale_reviewed','manual_exclusions']};ms={s:mask(v) for s,v in paths.items()};hashes[f]={'image':sha(b),**{s:sha(v.read_bytes()) for s,v in paths.items()}}
            e,g,y,r,manual=[ms[s] for s in paths];require(not ((r|g|y)&~e).any() and not (g&y).any() and not ((g|y)&~r).any() and not (manual&e).any(),f+' invalid mask relationships')
            pm=Image.new('L',(1600,1200));d=ImageDraw.Draw(pm)
            for poly in ann['fields'][f]['polygons']:d.polygon([tuple(pt) for pt in poly['points']],fill=255)
            require(np.array_equal(np.asarray(pm)>0,manual),f+' manual mismatch')
            for k,v in [('reviewed_eligible_px',e),('compact_after_px',g),('flagged_after_px',y),('raw_pale_after_px',r),('manual_polygon_px',manual),('A_all_yellow_excluded_denominator_px',e&~y)]:require(int(v.sum())==int(row[k]),f+' count mismatch '+k)
            strata={'green':g,'yellow':y,'small_pale':r&~(g|y),'remaining':e&~r};require(sum(int(v.sum()) for v in strata.values())==int(e.sum()),f+' partition mismatch')
            for s,n in COUNTS.items():
                coords=np.flatnonzero(strata[s]);N=len(coords);require(N>=n,f+' insufficient pixels '+s);pop.append(dict(field=f,stratum=s,population_px=N,sample_n=n));
                for j in rng.sample(range(N),n):
                    yy,xx=divmod(int(coords[j]),1600);records.append(dict(field=f,x=xx,y=yy,stratum=s,population_px=N,sample_n=n,weight=N/n))
        rng.shuffle(records)
        for i,r in enumerate(records,1):r['id']=f'P{i:03d}'
        points=[{k:r[k] for k in ('id','field','x','y')} for r in records];manifest=dict(schema='DSH04D_point_review_v1',parent_review_id=rid,source_annotation_sha256=sha(a),denominator_csv_sha256=sha(cb),points=points,images={f:hashes[f]['image'] for f in sorted(fields)});manifest['review_id']=sha(canonical(manifest));
        (pack/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');(pack/'review.html').write_text(HTML.replace('__MANIFEST__',json.dumps(manifest,separators=(',',':'))),encoding='utf-8');(pack/'README.txt').write_text('Extract the entire ZIP and open review.html in Chrome or Edge. Classify the exact centre of the marker. No polygons. 144 points, 12 per mouse. Choose uncertain if morphology is unresolved; choose vessel/artifact for residual nonparenchymal structures. Do not consult candidate overlays. Enter reviewer ID and export the checkpoint JSON. Autosave is best effort; export partial checkpoints periodically. No treatment groups or sampling categories are included.\n');
        def write(name,rs):
            with (private/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
        write('point_scoring_key.csv',records);write('stratum_population.csv',pop);(private/'provenance.json').write_text(json.dumps(dict(review_id=manifest['review_id'],seed=SEED,mask_hashes=hashes,sampling=COUNTS,annotation_sha256=sha(a),denominator_csv_sha256=sha(cb)),indent=2)+'\n')
        with zipfile.ZipFile(stage/'DSH04D_5X_point_review.zip','w',compression=zipfile.ZIP_STORED) as dest:
            for f in sorted(pack.rglob('*')):
                if f.is_file():dest.write(f,f.relative_to(pack))
        (stage/'report.txt').write_text(f'Review ID: {manifest["review_id"]}\n144 points, 12 per mouse; stratified sampling without replacement.\nMask counts verified against authenticated DSH04C QC. No treatment labels.\nBiological review pending.\nPASS_DSH04D_POINT_PREPARATION\n');stage.rename(out)
    print((out/'report.txt').read_text());print(out/'DSH04D_5X_point_review.zip')
if __name__=='__main__':main()
