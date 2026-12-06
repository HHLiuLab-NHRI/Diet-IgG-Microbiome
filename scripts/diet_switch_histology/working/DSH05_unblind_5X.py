#!/usr/bin/env python3
"""Frozen 5X H&E endpoint, diet-switch study. Run on EPYC in working/.
Exact label-permutation inference conditional on exchangeability; not a claim of randomization.
"""
import csv, hashlib, io, itertools, json, math, re, statistics, zipfile, argparse
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
C='DSH04C_5X_denominator_sensitivity/DSH04C_blinded_QC.zip'
E='DSH04E_5X_point_validation/DSH04E_blinded_QC.zip'
D3='DSH03_vacuole_candidates/blinded_QC/blinded_candidate_QC.csv'
EXPECTED={f'L{i:02d}_5X_F01' for i in range(1,13)}
GROUPS=('PBS','hGL','MSTHN')
ENDPOINTS={'A':'A_all_yellow_excluded_pct','B0':'B0_manual_only_pct'}
PINS_C={'blinded_5X_exclusion_QC.csv':'2dd1880a6fa880041ca77eb74a87148dbfc3d67bfb4e3c33c0d27ea5303368a8','report.txt':'79ef7f4b0935ab4abb3b087f0b0d335ecba6381e01d0ac6f0c4e1ea5fff1a53b'}
PINS_E={'metrics.json':'71ab22d24878cace1ed2fd50064234f37cfc05cf9e9121884b48374e86927835','point_classifications.csv':'8d55eeef1c6490c7d8f21b4eca06da74544b2fd5c1398df18f38aa5527c858d9','report.txt':'dd921b56a3acb67de0bdd9806eccd80b4573edf895cbc0e1af127c8e1afb5328','review_annotations.json':'1f4336acb59c7bb7596421d4c8a0712c745c92ee4caaff3b17bd1c72278829cd','stratum_summary.csv':'68fae065d7e31e3711ad3fd0ba69f0bd2d65e83929941603adc9660b98c9d080'}
PINS_D3='d979148923adb4f2c03992574c87796d5f8bb688f8acde2f739ea8b2e084bed2'
def need(ok,msg):
    if not ok: raise ValueError(msg)
def sha(b): return hashlib.sha256(b).hexdigest()
def read_csv(b): return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def verify_zip(path,pins):
    with zipfile.ZipFile(path) as z:
        need(len(z.namelist())==len(set(z.namelist())),f'Duplicate entries: {path}')
        d={n:z.read(n) for n in pins}
    for n,b in d.items(): need(sha(b)==pins[n],f'Frozen input mismatch: {path.name}/{n}')
    return d
def jsonout(p,v): p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def csvout(p,rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def exact_global(values,labels):
    # For equal group sizes, between-group sum of squares is monotone in ANOVA F.
    x=tuple(values); idx=tuple(range(12)); center=statistics.mean(x)
    def stat(gs): return sum(4*(sum(x[i] for i in g)/4-center)**2 for g in gs)
    obs=stat([[i for i,g in enumerate(labels) if g==k] for k in GROUPS]); count=total=0
    for a in itertools.combinations(idx,4):
        rem=tuple(i for i in idx if i not in a)
        for b in itertools.combinations(rem,4):
            c=tuple(i for i in rem if i not in b);total+=1
            count+=stat((a,b,c))>=obs-1e-12
    need(total==34650,'Omnibus permutation count')
    return {'between_group_ss':obs,'p_exact':count/total,'extreme':count,'permutations':total}
def exact_pair(a,b):
    x=tuple(a+b);obs=statistics.mean(a)-statistics.mean(b);s=sum(x);count=total=0
    for ix in itertools.combinations(range(8),4):
        t=sum(x[i] for i in ix);total+=1;count+=abs((2*t-s)/4)>=abs(obs)-1e-12
    need(total==70,'Pairwise permutation count')
    return obs,count/total,count,total

def main():
    p=argparse.ArgumentParser();p.add_argument('--unblind',action='store_true',required=True,help='Explicitly authorize reading the local private manifest');a=p.parse_args()
    R=ROOT/'results'; out=R/'DSH05_5X_unblinded';need(not out.exists(),f'Preserve existing output: {out}')
    c=verify_zip(R/C,PINS_C);e=verify_zip(R/E,PINS_E);d3=(R/D3).read_bytes();need(sha(d3)==PINS_D3,'DSH03 frozen QC mismatch')
    qc=read_csv(c['blinded_5X_exclusion_QC.csv']);q3={r['blind_field']:r for r in read_csv(d3)}
    need(len(qc)==12 and {r['blind_field'] for r in qc}==EXPECTED,'Unexpected 5X fields')
    for r in qc:
        f=r['blind_field'];n=int(r['compact_after_px']);b=int(r['reviewed_eligible_px']);y=int(r['flagged_after_px']);aa=b-y
        need(f in q3 and r['blind_mouse']==f.split('_')[0] and 0<=n<=aa<=b and aa>0,'Invalid counts '+f)
        need(int(r['A_all_yellow_excluded_denominator_px'])==aa and int(r['B0_manual_only_denominator_px'])==b,'Denominator mismatch '+f)
        need(math.isclose(float(r[ENDPOINTS['A']]),100*n/aa,abs_tol=1e-12) and math.isclose(float(r[ENDPOINTS['B0']]),100*n/b,abs_tol=1e-12),'Fraction mismatch '+f)
    lock=dict(schema='DSH05_endpoint_lock_v1',primary='5X compact hepatocellular vacuole area fraction (percent), method A',sensitivity='B0 only; same numerator, yellow retained in denominator',unit='mouse; one 5X field per mouse; four mice/group',analysis='exact omnibus between-group sum of squares, all 34650 balanced assignments; all three two-sided pairwise mean differences, all 70 assignments; Holm correction within endpoint; B0 sensitivity only',limits='Exploratory supporting morphology; high PPV, unstable low sensitivity; no total steatosis or lipid-specific endpoint; exchangeability assumed, not proof of randomization; one reviewer; nominal magnification',pinned_C=PINS_C,pinned_E=PINS_E,pinned_D3=PINS_D3,script_sha256=sha(Path(__file__).read_bytes()))
    # Persist frozen specification BEFORE any treatment-bearing files are read.
    out.mkdir();jsonout(out/'endpoint_lock.json',lock)
    manifest=R/'DSH01_inventory/private_keep_on_EPYC/image_manifest.csv';mb=manifest.read_bytes();mr=read_csv(mb);low=[r for r in mr if r['blind_field'] in EXPECTED];need(len(low)==12 and {r['blind_field'] for r in low}==EXPECTED,'Manifest mismatch')
    mapping={}; seen=set()
    for r in low:
        f=r['blind_field'];name=r['source_filename'];m=re.fullmatch(r'(hGL|MSTHN|PBS)\s*(\d+)\s*-\s*5X\.tiff?',name,re.I);need(m is not None,'Unexpected source name: '+name)
        group={k.lower():k for k in GROUPS}[m.group(1).lower()];num=int(m.group(2));need(num in {'hGL':range(1,5),'MSTHN':range(5,9),'PBS':range(9,13)}[group],'Unexpected group/mouse number: '+name)
        need(num not in seen,'Duplicate original mouse');seen.add(num)
        path=ROOT/'data'/'MSTHN2 HE stain'/name;need(sha(path.read_bytes())==r['sha256']==q3[f]['source_sha256'],'TIFF authentication failed: '+f)
        mapping[f]=(group,num,name,r['sha256'])
    need(seen==set(range(1,13)),'Missing original mice')
    joined=[]
    for r in sorted(qc,key=lambda x:x['blind_mouse']):
        g,n,name,h=mapping[r['blind_field']];joined.append(dict(blind_mouse=r['blind_mouse'],blind_field=r['blind_field'],group=g,original_mouse_number=n,source_filename=name,source_sha256=h,compact_px=int(r['compact_after_px']),A_denominator_px=int(r['A_all_yellow_excluded_denominator_px']),B0_denominator_px=int(r['B0_manual_only_denominator_px']),A_pct=float(r[ENDPOINTS['A']]),B0_pct=float(r[ENDPOINTS['B0']])))
    labels=[r['group'] for r in joined];need(all(labels.count(g)==4 for g in GROUPS),'Group counts mismatch')
    desc=[]; tests=[];omnibus=[]
    for ep in ENDPOINTS:
        x=[r[ep+'_pct'] for r in joined]; gs={g:[v for v,k in zip(x,labels) if k==g] for g in GROUPS}
        for g,v in gs.items():desc.append(dict(endpoint=ep,group=g,n=len(v),mean_pct=statistics.mean(v),sd_pct=statistics.stdev(v),median_pct=statistics.median(v),min_pct=min(v),max_pct=max(v)))
        omnibus.append(dict(endpoint=ep,**exact_global(x,labels)))
        pair=[]
        for g,h in [('hGL','PBS'),('MSTHN','PBS'),('MSTHN','hGL')]:
            diff,pv,k,N=exact_pair(gs[g],gs[h]);pair.append(dict(endpoint=ep,contrast=f'{g} minus {h}',mean_difference_pp=diff,p_exact=pv,extreme=k,permutations=N,p_Holm=None))
        prev=0
        for j,i in enumerate(sorted(range(3),key=lambda i:pair[i]['p_exact'])):
            prev=max(prev,min(1,(3-j)*pair[i]['p_exact']));pair[i]['p_Holm']=prev
        tests.extend(pair)
    csvout(out/'mouse_level.csv',joined);csvout(out/'group_summary.csv',desc);csvout(out/'omnibus.csv',omnibus);csvout(out/'pairwise.csv',tests)
    jsonout(out/'provenance.json',{'private_manifest_sha256':sha(mb),'n_authenticated_5X_TIFF':12,'endpoint_lock_sha256':sha((out/'endpoint_lock.json').read_bytes())})
    (out/'report.txt').write_text('PASS_DSH05_UNBLINDED_ANALYSIS\n12 original TIFF hashes authenticated; four mice per group.\nA primary operational endpoint; B0 denominator sensitivity only.\nExact two-sided pairwise permutations: 70, minimum attainable p=2/70; Holm across 3. Omnibus: 34650.\nInference assumes label exchangeability; no claim of randomization. Histological index is not total steatosis.\n')
    with zipfile.ZipFile(out/'DSH05_unblinded_results.zip','w',zipfile.ZIP_DEFLATED) as z:
        for path in sorted(out.iterdir()):
            if path.suffix in {'.csv','.json','.txt'}:z.write(path,path.name)
    print((out/'report.txt').read_text());print(out/'DSH05_unblinded_results.zip')
if __name__=='__main__':main()
