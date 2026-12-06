#!/usr/bin/env python3
"""Paper I: independent processed-input replay of restored S2 and S3 endpoints.
Python standard library only. Does not change inputs; outputs JSON to results/.
Run from a checkout of Diet-IgG-Microbiome-private after input hash checks.
"""
import argparse,csv,itertools,json,math,hashlib
from pathlib import Path
from statistics import mean

LEAD='919e5f02e13f954c6d412316289030c7'
ROUTES={'L-LDH':('1.1.1.27',),'D-LDH':('1.1.1.28',),'PTA-ACK':('2.3.1.8','2.7.2.1'),'PFL-ACT':('2.3.1.54','1.97.1.4'),'FRD':('1.3.5.4',),'PTB-BUK':('2.3.1.19','2.7.2.7')}

def require(condition,message):
    if not condition: raise ValueError(message)

def read(path,delimiter=','):
    with path.open(newline='',encoding='utf-8-sig') as f: return list(csv.DictReader(f,delimiter=delimiter))

def index(rows,key):
    d={r[key]:r for r in rows};require(len(d)==len(rows),f'Duplicate {key}');return d

def holm(rows):
    prev=0.
    for i,r in enumerate(sorted(rows,key=lambda x:x['p_exact'])):
        prev=min(1.,max(prev,r['p_exact']*(len(rows)-i)));r['p_holm']=prev
    return rows

def contrast(marker,a,b,first,last):
    require(set(first)==set(last) and first,'Incomplete pairing')
    mice=sorted(first);d=[last[m]-first[m] for m in mice];obs=abs(math.fsum(d))
    # Include equal-statistic permutations despite floating-point round-off.
    k=sum(abs(math.fsum(s*x for s,x in zip(signs,d)))>=obs-1e-12 for signs in itertools.product((-1,1),repeat=len(d)))
    n=2**len(d);v0=mean(first.values());v1=mean(last.values())
    return dict(marker=marker,week_from=a,week_to=b,n=len(mice),mean_from=v0,mean_to=v1,change_pct=100*(v1/v0-1),n_increased=sum(v>0 for v in d),extreme=k,assignments=n,p_exact=k/n,paired_values=[dict(mouse=m,from_value=first[m],to_value=last[m]) for m in mice])

def scfa(root):
    rows=read(root/'data/scfa/SCFA_raw.csv');require(len(rows)==44,'44 SCFA observations required')
    seen=set();groups={};v={k:{} for k in ['acetate','propionate','butyrate','sum_molar']}
    for r in rows:
        m=r['mouse'];w=int(r['week']);require((m,w) not in seen,'Duplicate mouse/visit');seen.add((m,w));require(groups.setdefault(m,r['group'])==r['group'],'Group mismatch');require(w in (0,3,5,7),'Unexpected week')
        acids=[float(r[a]) for a in ['acetate','propionate','butyrate']];require(all(math.isfinite(x) and x>0 for x in acids),'Nonpositive/nonfinite SCFA')
        for a,x in zip(['acetate','propionate','butyrate','sum_molar'],acids+[sum(x/mw for x,mw in zip(acids,[60.052,74.079,88.106]))]):v[a].setdefault(w,{})[m]=x
    require(len(groups)==11 and [list(groups.values()).count(x) for x in ['HH','CH','NH']]==[4,4,3],'SCFA groups')
    result=holm([contrast(a,0,w,v[a][0],v[a][w]) for a in v for w in [3,5,7]])
    expected=[106,112,6,1390,2046,38,28,8,14,70,66,4]
    require([r['extreme'] for r in result]==expected,'SCFA exact permutation counts disagree')
    return result

def functional(root,cohort):
    p=root/'data/functional';cp=index(read(p/f'{cohort}_EC_panel_copies.tsv','\t'),'normalized');norm=index(read(p/f'{cohort}_EC_normalized_ASVs.tsv','\t'),'normalized');meta=index(read(p/f'{cohort}_metadata.tsv','\t'),'Sample')
    n_asv,n_mice,n_profiles=(317,11,33) if cohort=='early' else (290,12,48)
    require(set(cp)==set(norm) and len(cp)==n_asv and len(meta)==n_profiles,'Functional dimensions');require(set(next(iter(norm.values())))-{'normalized'}==set(meta),'Sample axis mismatch')
    require(float(cp[LEAD]['2.3.1.19'])==0 and float(cp[LEAD]['2.7.2.7'])==0,'Candidate PTB or BUK nonzero')
    intervals=[(0,4),(4,8),(0,8)] if cohort=='early' else [(0,6)]
    rows=[]
    for marker,cols in ROUTES.items():
        if cohort=='early' and marker!='PTB-BUK':continue
        g={a:min(float(r[c]) for c in cols) for a,r in cp.items()};require(all(math.isfinite(x) and x>=0 for x in g.values()),'Invalid copy number')
        carrier=sum(x>0 for x in g.values());by_week={};sample_values=[]
        for sample,r in meta.items():
            weights={a:float(n[sample]) for a,n in norm.items()};require(all(math.isfinite(x) and x>=0 for x in weights.values()),'Invalid normalized counts');den=math.fsum(weights.values());require(den>0,'Empty sample');val=math.fsum(weights[a]*g[a] for a in weights)/den;lead=weights[LEAD]*g[LEAD]/den;w=int(r['Week']);m=r['MouseID'];d=by_week.setdefault(w,{});require(m not in d,'Duplicate mouse/visit');d[m]=val;sample_values.append(dict(sample=sample,mouse=m,group=r['group'],week=w,community=val,lead=lead,other=val-lead))
        for a,b in intervals:
            result=contrast(marker,a,b,by_week[a],by_week[b]);require(result['n']==n_mice,'Pair count');result.update(cohort=cohort,carrier_count=carrier,retained_asvs=n_asv,candidate_route_copies=g[LEAD],sample_values=sample_values);rows.append(result)
        if marker=='PTB-BUK':require(carrier==(125 if cohort=='early' else 121),'PTB-BUK carrier counts')
    require([r['extreme'] for r in rows]==([12,12,1462] if cohort=='early' else [3256,220,12,64,330,2]),f'{cohort} exact permutation counts disagree')
    return holm(rows)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--repo',type=Path,default=Path.cwd());ap.add_argument('--output',type=Path);ap.add_argument('--scfa-only',action='store_true',help='Only check pooled SCFA endpoint (not a full release gate)');args=ap.parse_args();root=args.repo.resolve()
    sc=scfa(root);report={'scope':'processed source data; no raw inference or causal inference','scfa_temporal':sc}
    if not args.scfa_only:report.update(early_functional=functional(root,'early'),delayed_functional=functional(root,'late'))
    report['status']='PASS_SCFA_ONLY' if args.scfa_only else 'PASS_RESTORED_ENDPOINTS';paths=['data/scfa/SCFA_raw.csv']+([] if args.scfa_only else [f'data/functional/{c}_{f}.tsv' for c in ['early','late'] for f in ['EC_panel_copies','EC_normalized_ASVs','metadata']]);report['input_sha256']={p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in paths}
    out=args.output or root/'results/restored_endpoints/replay.json';out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(report,indent=2)+'\n');print(report['status'],out)
    for k in ['early_functional','delayed_functional','scfa_temporal']:
        for r in report.get(k,[]):print(k,r['marker'],f"{r['week_from']}-{r['week_to']}",f"{r['change_pct']:.5f}%",f"P={r['p_exact']:.9f}",f"Holm={r['p_holm']:.9f}")
if __name__=='__main__':main()
