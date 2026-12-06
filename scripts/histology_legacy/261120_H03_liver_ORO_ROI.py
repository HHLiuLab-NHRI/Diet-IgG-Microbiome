#!/usr/bin/env python3
"""Blinded ORO ROI review and full-resolution quantification. Requires H01/H02 outputs.
prepare creates a self-contained offline HTML ROI reviewer. measure requires complete reviewed JSON.
No treatment/cohort labels, statistics, or original-image modifications.
"""
import argparse, base64, csv, hashlib, io, json, math, zipfile
from pathlib import Path
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from PIL import Image, ImageDraw
from skimage.color import rgb2hsv, rgb2lab

RULES=('HSV_S40','HSV_S30','LAB_A15')
EXPECTED={'source_H01_manifest_sha256':'08090cdd92f34386a8b446a11016751121b0885eb875404965bf63e90b3982da','source_blinded_qc_sha256':'aa4859d88f8029d72d129b04ef60ae16010648a45cc2cd63e6d71ab331621f51'}
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def readcsv(p):
 with open(p,newline='',encoding='utf-8') as f:return list(csv.DictReader(f))
def writecsv(p,rows):
 with open(p,'w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def load(h01,h02):
 man=h01/'private_keep_on_EPYC/image_manifest.csv'; qc=h01/'review/blinded_qc.csv'; s=json.loads((h02/'review/summary.json').read_text())
 actual={'source_H01_manifest_sha256':sha(man),'source_blinded_qc_sha256':sha(qc)}
 if actual!=EXPECTED or any(s.get(k)!=v for k,v in actual.items()):raise ValueError('H01/H02 provenance mismatch: use the uploaded review run, not a rerun')
 if s.get('status')!='CALIBRATION_REVIEW_REQUIRED' or s.get('primary_ORO_fields')!=92:raise ValueError('Unexpected H02 status')
 rs=readcsv(man);pub=readcsv(qc)
 keys=('blind_id','blind_mouse','stain','mag','control','width','height','status')
 if sorted(tuple(r[k] for k in keys) for r in rs)!=sorted(tuple(r[k] for k in keys) for r in pub):raise ValueError('Public/private identities differ')
 r=[x for x in rs if x['stain']=='ORO' and x['control']=='False']
 if len(r)!=92 or len({x['blind_id'] for x in r})!=92 or Counter(x['mag'] for x in r)!=Counter({'200':69,'50':23}) or len({x['blind_mouse'] for x in r})!=23:raise ValueError('Unexpected field counts')
 if any(n!=(3 if m=='200' else 1) for (_,m),n in Counter((x['blind_mouse'],x['mag']) for x in r).items()):raise ValueError('Unbalanced fields')
 metrics=readcsv(h02/'review/candidate_field_metrics.csv'); by={x['blind_id']:x for x in metrics}
 if len(metrics)!=92 or len(by)!=92 or set(by)!={x['blind_id'] for x in r}:raise ValueError('H02 field IDs differ')
 if any((by[x['blind_id']]['blind_mouse'],by[x['blind_id']]['mag'])!=(x['blind_mouse'],x['mag']) for x in r):raise ValueError('H02 identity mismatch')
 return sorted(r,key=lambda x:(-int(x['mag']),x['blind_id'])),by,rs

def rgb(r):
 p=Path(r['path'])
 if sha(p)!=r['sha256']:raise ValueError('TIFF changed: '+r['blind_id'])
 with Image.open(p) as im:
  if im.mode!='RGB' or im.size!=(1600,1200) or getattr(im,'n_frames',1)!=1:raise ValueError('TIFF format changed')
  return np.array(im)
def frame():
 a=np.ones((1200,1600),bool);a[1080:,1360:]=False;return a

def masks(im):
 x=im.astype(np.float32)/255;hsv=rgb2hsv(x);red=((hsv[...,0]<=.11)|(hsv[...,0]>=.95))&(hsv[...,2]>=.15)&(x[...,0]>x[...,1])&(x[...,0]>x[...,2])&frame();lab=rgb2lab(x)
 return {'HSV_S40':red&(hsv[...,1]>=.4),'HSV_S30':red&(hsv[...,1]>=.3),'LAB_A15':red&(lab[...,1]>=15)}
def authenticate(r,by,ms):
 for k,m in ms.items():
  if int(m.sum())!=int(by[r['blind_id']][k+'_pixels']):raise ValueError('H02 pixel count replay differs '+r['blind_id']+' '+k+'; use same software environment')
def jpg(im,quality=86):
 b=io.BytesIO();Image.fromarray(im).save(b,format='JPEG',quality=quality,subsampling=0);return b.getvalue()
def uri(im):return 'data:image/jpeg;base64,'+base64.b64encode(jpg(im)).decode()
def overlay(im,m,roi):
 o=im.copy();o[m&roi]=np.rint(.45*o[m&roi]+.55*np.array([0,225,240])).astype(np.uint8);o[~roi]=np.rint(.3*o[~roi]+.7*np.array([70,70,70])).astype(np.uint8);return o

HTML='''<!doctype html><meta charset="utf-8"><title>Blinded ORO ROI review</title>
<style>body{font:16px system-ui;margin:16px;background:#f5f6f7;color:#222}button,select,input{font:inherit;padding:7px;margin:3px}button{cursor:pointer}#stage{position:relative;width:min(100%,1100px)}canvas{display:block;width:100%;height:auto;cursor:crosshair;background:#ddd}#status{font-weight:600} .instructions{max-width:1050px}#note{width: min(95%,850px)} </style>
<h2>H03 · Blinded tissue ROI review</h2><div class="instructions">Review on the ORIGINAL image. Default = full field minus fixed scale-bar corner. If tissue does not fill the image, draw one or more <b>include</b> polygons around liver tissue. Draw <b>exclude</b> polygons around unmistakable large vessel lumens, tears, folds, debris and non-tissue regions. Retain pale hepatocytes, intracellular vacuoles and small sinusoidal spaces; do not exclude tissue because of staining intensity. For unusable fields use Reject with a reason. Click polygon vertices then Finish polygon. Save progress to JSON regularly. All decisions remain blinded. The overlay is for QC only, not for deciding which tissue to include.</div>
<div><button id="prev">Previous</button><select id="pick"></select><button id="next">Next</button><button id="pending">Next unreviewed</button><span id="status"></span></div>
<div><button id="orig">Original</button><button id="ov">HSV_S40 overlay</button><button id="inc">Draw INCLUDE</button><button id="exc">Draw EXCLUDE</button><button id="finish">Finish polygon</button><button id="undo">Undo vertex / polygon</button><button id="clear">Clear polygons</button></div>
<div id="stage"><canvas id="cv" width="1600" height="1200"></canvas></div><div><input id="note" placeholder="QC notes / exclusion reason"><button id="accept">Accept ROI</button><button id="reject">Reject field</button></div><div><button id="save">Export JSON (save progress)</button><input type="file" id="import" accept=".json"></div><p id="msg"></p>
<script>const fields=__FIELDS__; const source=__SOURCE__; const $=id=>document.getElementById(id);let idx=0, records={}, draft=[],mode='exclude',view='original',img=null,token=0;
const cv=$('cv'),ctx=cv.getContext('2d');for(const f of fields){const o=document.createElement('option');o.value=f.id;o.textContent=f.id+' | '+f.mag+'X';$('pick').append(o)}
function current(){const f=fields[idx];return records[f.id]||(records[f.id]={decision:'pending',include:[],exclude:[],notes:''})}
function dirty(){current().decision='pending';status()}
function status(){const f=fields[idx],r=current();$('status').textContent=`${idx+1}/${fields.length} · ${Object.values(records).filter(x=>x.decision==='accept'||x.decision==='reject').length} reviewed · ${r.decision} · ${mode}`;$('pick').value=f.id}
function draw(){if(!img)return;ctx.clearRect(0,0,1600,1200);ctx.drawImage(img,0,0,1600,1200);ctx.fillStyle='rgba(40,40,40,.55)';ctx.fillRect(1360,1080,240,120);const r=current();for(const k of ['include','exclude'])for(const p of r[k])path(p,k,true);if(draft.length)path(draft,mode,false)}
function path(p,k,closed){ctx.beginPath();p.forEach((v,i)=>i?ctx.lineTo(...v):ctx.moveTo(...v));if(closed)ctx.closePath();ctx.strokeStyle=k==='include'?'#21db51':'#ffdf00';ctx.lineWidth=5;ctx.stroke();if(closed){ctx.fillStyle=k==='include'?'rgba(30,220,80,.08)':'rgba(255,220,0,.23)';ctx.fill()}else for(const v of p){ctx.fillStyle=ctx.strokeStyle;ctx.fillRect(v[0]-4,v[1]-4,8,8)}}
function show(){draft=[];view='original';$('note').value=current().notes;status();load()}
function load(){const n=++token,f=fields[idx];img=null;ctx.clearRect(0,0,1600,1200);let t=new Image();t.onload=()=>{if(n===token){img=t;draw()}};t.src=f[view]}
function go(n){if(n<0||n>=fields.length)return;if(draft.length&&!confirm('Discard unfinished polygon?'))return;idx=n;show()}
$('prev').onclick=()=>go(idx-1);$('next').onclick=()=>go(idx+1);$('pick').onchange=()=>go(fields.findIndex(f=>f.id===$('pick').value));$('pending').onclick=()=>{let i=fields.findIndex(f=>!records[f.id]||records[f.id].decision==='pending');if(i<0)alert('All reviewed');else go(i)};
$('orig').onclick=()=>{view='original';load()};$('ov').onclick=()=>{view='overlay';load()};for(const k of ['inc','exc'])$(k).onclick=()=>{if(draft.length){alert('Finish current polygon first');return}mode=k==='inc'?'include':'exclude';status()};
cv.onclick=e=>{if(!img||view!=='original'){alert('Draw on original image');return}const b=cv.getBoundingClientRect();draft.push([Math.max(0,Math.min(1599,Math.round((e.clientX-b.left)*1600/b.width))),Math.max(0,Math.min(1199,Math.round((e.clientY-b.top)*1200/b.height)))]);dirty();draw()};
$('finish').onclick=()=>{if(draft.length<3){alert('Need at least three vertices');return}current()[mode].push(draft);draft=[];dirty();draw()};$('undo').onclick=()=>{if(draft.length)draft.pop();else current()[mode].pop();dirty();draw()};$('clear').onclick=()=>{if(confirm('Clear polygons?')){current().include=[];current().exclude=[];draft=[];dirty();draw()}};
$('note').oninput=()=>{current().notes=$('note').value;dirty()};for(const k of ['accept','reject'])$(k).onclick=()=>{if(draft.length){alert('Finish or undo polygon first');return}if(k==='reject'&&!current().notes.trim()){alert('Rejection requires a reason');return}if(k==='accept'&&view!=='original'){alert('Return to Original before accepting ROI');return}current().decision=k;status();if(idx<fields.length-1)go(idx+1)};
$('save').onclick=()=>{if(draft.length){alert('Finish or undo polygon first');return}const a=document.createElement('a');const u=URL.createObjectURL(new Blob([JSON.stringify({schema:1,source,records},null,2)],{type:'application/json'}));a.href=u;a.download='H03_ROI_decisions.json';a.click();setTimeout(()=>URL.revokeObjectURL(u),1000)};
$('import').onchange=async e=>{try{const d=JSON.parse(await e.target.files[0].text());if(d.schema!==1||d.source!==source||!d.records||Object.keys(d.records).some(k=>!fields.some(f=>f.id===k)))throw Error('Wrong review source');records=d.records;show()}catch(err){alert(err.message)}};window.addEventListener('beforeunload',e=>{e.preventDefault();e.returnValue=''});show();</script>'''

def review_source(h02):return sha(h02/'review/candidate_field_metrics.csv')
def prepare(rs,by,out,source,workers):
 def one(r):
  im=rgb(r);ms=masks(im);authenticate(r,by,ms);return dict(id=r['blind_id'],mag=r['mag'],original=uri(im),overlay=uri(overlay(im,ms['HSV_S40'],frame())))
 with ThreadPoolExecutor(max_workers=workers) as pool:fields=list(pool.map(one,rs))
 out.mkdir(parents=True); (out/'H03_ROI_review.html').write_text(HTML.replace('__FIELDS__',json.dumps(fields,separators=(',',':'))).replace('__SOURCE__',json.dumps(source)),encoding='utf-8')
 print('Open offline in desktop browser:',out/'H03_ROI_review.html');print('Export H03_ROI_decisions.json; then use measure mode.')

def validate_decisions(d,rs,source):
 if d.get('schema')!=1 or d.get('source')!=source:raise ValueError('Wrong decision file source')
 rec=d['records'];ids={r['blind_id'] for r in rs}
 if set(rec)!=ids:raise ValueError('Not all 92 IDs reviewed')
 for i,r in rec.items():
  if r.get('decision') not in ('accept','reject') or not isinstance(r.get('notes'),str):raise ValueError('Incomplete decision '+i)
  if r['decision']=='reject' and not r['notes'].strip():raise ValueError('Missing rejection reason '+i)
  for k in ('include','exclude'):
   if not isinstance(r[k],list):raise ValueError('Bad polygon list')
   for p in r[k]:
    if len(p)<3 or len({tuple(x) for x in p})<3 or any(len(x)!=2 or any(type(v)!=int for v in x) or not(0<=x[0]<1600 and 0<=x[1]<1200) for x in p):raise ValueError('Bad polygon '+i)
    if abs(sum(p[j][0]*p[(j+1)%len(p)][1]-p[(j+1)%len(p)][0]*p[j][1] for j in range(len(p))))<2:raise ValueError('Degenerate polygon '+i)
 return rec

def roi_for(d):
 a=Image.new('1',(1600,1200),0 if d['include'] else 1);dr=ImageDraw.Draw(a)
 for p in d['include']:dr.polygon([tuple(x) for x in p],fill=1)
 for p in d['exclude']:dr.polygon([tuple(x) for x in p],fill=0)
 return np.array(a,dtype=bool)&frame()

def measure(rs,by,out,source,decisions,workers):
 d=validate_decisions(json.loads(decisions.read_text()),rs,source);out.mkdir(parents=True);p=out/'review';p.mkdir();q=p/'overlays';q.mkdir()
 def one(r):
  i=r['blind_id'];v=d[i];im=rgb(r);ms=masks(im);authenticate(r,by,ms);roi=roi_for(v) if v['decision']=='accept' else np.zeros((1200,1600),bool);n=int(roi.sum())
  if v['decision']=='accept' and n<.10*frame().sum():raise ValueError('Very small ROI (<10% frame): review '+i)
  rec=dict(blind_id=i,blind_mouse=r['blind_mouse'],mag=r['mag'],decision=v['decision'],notes=v['notes'],frame_pixels=int(frame().sum()),roi_pixels=n,roi_frame_pct=100*n/frame().sum())
  for k in RULES:
   m=ms[k];count=int((m&roi).sum());rec[k+'_roi_pixels']=count if n else '';rec[k+'_roi_pct']=100*count/n if n else '';rec[k+'_frame_pct']=100*m.sum()/frame().sum()
  if n:
   a=Image.new('RGB',(1600,600),'white');a.paste(Image.fromarray(im).resize((800,600)),(0,0));a.paste(Image.fromarray(overlay(im,ms['HSV_S40'],roi)).resize((800,600)),(800,0));a.save(q/(i+'.jpg'),quality=86,subsampling=0)
  return rec
 with ThreadPoolExecutor(max_workers=workers) as pool:rows=list(pool.map(one,rs))
 writecsv(p/'blinded_field_metrics.csv',rows);groups=defaultdict(list)
 for r in rows:groups[(r['blind_mouse'],r['mag'])].append(r)
 mr=[]
 for (mid,mag),rr in sorted(groups.items()):
  ok=[x for x in rr if x['decision']=='accept'];n=sum(x['roi_pixels'] for x in ok);s=dict(blind_mouse=mid,mag=mag,expected_fields=len(rr),accepted_fields=len(ok),roi_pixels=n,status='complete' if len(ok)==len(rr) else 'incomplete_review_required')
  for k in RULES:s[k+'_roi_pct']=100*sum(x[k+'_roi_pixels'] for x in ok)/n if n else '';s[k+'_mean_field_pct']=float(np.mean([x[k+'_roi_pct'] for x in ok])) if ok else ''
  mr.append(s)
 writecsv(p/'blinded_mouse_metrics.csv',mr);(p/'ROI_decisions.json').write_text(decisions.read_text());summary=dict(status='BLINDED_QC_REQUIRED',source_H02_metrics_sha256=source,decision_sha256=sha(decisions),primary='HSV_S40 at 200X, strong red-positive fraction, not validated intracellular droplet area',secondary=['HSV_S30','LAB_A15','50X separately'],expected_fields=len(rows),accepted_fields=sum(x['decision']=='accept' for x in rows),incomplete_mouse_mag=sum(x['status']!='complete' for x in mr),limitations=['Manual ROI subject to reviewer judgment','No treatment labels or statistical comparisons','No component/droplet morphology or physical size claims','Review overlays and incomplete mice before unblinding'])
 (p/'summary.json').write_text(json.dumps(summary,indent=2));(out/'summary.json').write_text(json.dumps(summary,indent=2));
 with zipfile.ZipFile(out/'H03_review.zip','w',zipfile.ZIP_DEFLATED) as z:
  for f in sorted(p.rglob('*')):
   if f.is_file():z.write(f,f.relative_to(p))
 print(json.dumps(summary,indent=2));print('Upload:',out/'H03_review.zip')

def main():
 a=argparse.ArgumentParser(description=__doc__);a.add_argument('mode',choices=['prepare','measure']);a.add_argument('--h01-dir',type=Path,required=True);a.add_argument('--h02-dir',type=Path,required=True);a.add_argument('--out',type=Path,required=True);a.add_argument('--decisions',type=Path);a.add_argument('--workers',type=int,default=4);v=a.parse_args();h01=v.h01_dir.resolve();h02=v.h02_dir.resolve();o=v.out.resolve();rs,by,allr=load(h01,h02);source=review_source(h02)
 if o.exists() or any(x in (o,*o.parents) for x in [h01,h02]+[Path(r['path']).resolve().parent for r in allr]):raise SystemExit('Use a new output directory outside original images and H01/H02')
 w=max(1,min(v.workers,8))
 if v.mode=='prepare':prepare(rs,by,o,source,w)
 else:
  if not v.decisions:raise SystemExit('--decisions required')
  measure(rs,by,o,source,v.decisions,w)
if __name__=='__main__':main()
