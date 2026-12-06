#!/usr/bin/env python3
"""Current Paper I 14-figure content rendering, not editable-artwork reconstruction.
Retains the pinned historical renderer, refreshes F3/S2/S3, adds F7/F8/S5/S6.
Run after check_release_manifests, replay_functional and other baseline gates.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import posixpath
import subprocess
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
from scipy.stats import binomtest, mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'data'
DECK = D / 'figures/reference/All_Figures.pptx'
DECK_SHA = 'e4825f5fe63f1ff2c7e38545bf42bafb1cf97f8234c688cf512d6e9631bbb9bc'
GROUPS = ('GL', 'MSTHN', 'PBS')
COLORS = dict(zip(GROUPS, ['#305D80', '#B17E37', '#85878A']))
TRANSFER = ('HH', 'CH', 'NH')
TCOLORS = dict(zip(TRANSFER, COLORS.values()))
TLABELS = dict(zip(TRANSFER, ['HFD-IgG', 'chow-IgG', 'PBS']))
NS = {'p': 'http://schemas.openxmlformats.org/presentationml/2006/main',
      'a': 'http://schemas.openxmlformats.org/drawingml/2006/main',
      'r': 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.grid': True,
                     'grid.alpha': .18, 'axes.axisbelow': True})


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(script, *args):
    subprocess.run([sys.executable, str(ROOT / 'scripts' / script), *map(str, args)], cwd=ROOT, check=True)


def save(fig, name, out):
    fig.suptitle(name.replace('_', ' ') + ' — independent content replay', fontweight='bold')
    fig.savefig(out / (name + '.png'), dpi=180, bbox_inches='tight')
    plt.close(fig)


def panel(ax, label, ylabel=None):
    ax.set_title(label, loc='left', fontsize=11, fontweight='bold')
    if ylabel:
        ax.set_ylabel(ylabel)


def ptext(p):
    return ('1.000' if p == 1 else f'{p:.4g}') + (' **' if p < .01 else ' *' if p < .05 else '')


def note(ax, txt):
    ax.text(0.0, -0.28, txt, transform=ax.transAxes, va='top', ha='left', fontsize=8, clip_on=False)


def pairs_text(r):
    pairs = r.get('pairwise', {})
    txt = 'Overall P=' + ptext(r['omnibus'])
    if pairs:
        txt += '\nClosed pairwise P: ' + ', '.join(k + ': ' + ptext(v['closed']) for k, v in pairs.items())
    return txt


def series(ax, values, groups=GROUPS, divisor=1., switch=False, washout=False):
    weeks = sorted(values)
    for i, g in enumerate(groups):
        a = np.array([values[w][4*i:4*i+4] for w in weeks], float) / divisor
        require(a.shape == (len(weeks), 4) and np.isfinite(a).all(), 'Invalid longitudinal input')
        ax.errorbar(weeks, a.mean(axis=1), yerr=a.std(axis=1, ddof=1)/2,
                    marker='o', lw=1.4, capsize=2, color=COLORS[g], label=g)
    if switch:
        ax.axvline(8, ls='--', color='gray', lw=1)
    if washout:
        ax.axvspan(18.5, 20.2, color='gray', alpha=.12)
    ax.set_xlabel('Study week')
    ax.legend(fontsize=8)


def dot(ax, values, groups=GROUPS):
    a = np.asarray(values, float)
    require(a.shape == (4*len(groups),) and np.isfinite(a).all(), 'Invalid group endpoints')
    for i, g in enumerate(groups):
        v = a[i*4:i*4+4]
        ax.scatter(i + np.linspace(-.07, .07, 4), v, s=25, color=COLORS[g], zorder=3)
        ax.errorbar(i, v.mean(), yerr=v.std(ddof=1)/2, color=COLORS[g], marker='_', markersize=14, capsize=3, zorder=4)
    ax.set_xticks(range(len(groups)), groups)


def extract_pictures(slide):
    require(sha(DECK) == DECK_SHA, 'Current artwork checksum mismatch')
    with zipfile.ZipFile(DECK) as z:
        doc = ET.fromstring(z.read(f'ppt/slides/slide{slide}.xml'))
        rels = ET.fromstring(z.read(f'ppt/slides/_rels/slide{slide}.xml.rels'))
        links = {r.attrib['Id']:r.attrib['Target'] for r in rels}
        images = []
        for pic in doc.findall('.//p:pic', NS):
            blip = pic.find('.//a:blip', NS)
            off = pic.find('p:spPr/a:xfrm/a:off', NS)
            crop = pic.find('.//a:srcRect', NS)
            require(blip is not None and off is not None, 'Unexpected image transform')
            # Display complete original embedded fields; no new bars or cropping.
            require(crop is None or all(int(x)==0 for x in crop.attrib.values()), 'Unexpected nonzero crop; manual review required')
            target = links[blip.attrib['{'+NS['r']+'}embed']]
            target = target.lstrip('/') if target.startswith('/') else posixpath.normpath(posixpath.join('ppt/slides',target))
            data = z.read(target)
            with Image.open(io.BytesIO(data)) as im:
                require(im.width > 0 and im.height > 0, 'Empty image')
                images.append((int(off.attrib['x']), np.array(im.convert('RGB')), hashlib.sha256(data).hexdigest()))
    images.sort(key=lambda r:r[0])
    require(len(images)==3 and len({r[0] for r in images})==3, 'Expected three group-ordered pictures')
    return images


def pictures(fig, grid, slide, title):
    pics = extract_pictures(slide)
    for i, (g, (_, im, digest)) in enumerate(zip(GROUPS, pics)):
        ax = fig.add_subplot(grid[0,i]); ax.imshow(im); ax.axis('off')
        ax.set_title((title + '\n' if i == 0 else '') + g, fontsize=9, loc='left' if i==0 else 'center')
    return {g:digest for g, (_, _, digest) in zip(GROUPS, pics)}


def draw_f3(out):
    from regenerate_figures import points, group, normgroup
    from replay_phenotypes import perm_mean
    r = pd.read_csv(D/'figures/panel_inputs/figure3_richness.tsv', sep='\t')
    r['group'] = r.mouse.map(group)
    a = pd.read_csv(D/'supplementary/S3_mouse_matched.csv')
    a['group'] = a.Treatment.map(normgroup)
    l = pd.read_csv(D/'supplementary/S2_ASV_longitudinal.csv')
    l['g'] = l.group.map(normgroup)
    fig, axes = plt.subplots(2,2,figsize=(12,9),layout='constrained')
    ax = axes.ravel()
    for q, d, col, title, test in [
        (ax[0], r, 'ratio', 'A  Bead-to-total richness', 'perm'),
        (ax[1], a, 'Log2 bead-to-total representation', 'B  Candidate ASV bead-to-total', 'mw')]:
        points(q, d, 'group', col); panel(q,title,col)
        q.set_xticks(range(3),[TLABELS[g] for g in TRANSFER])
        vals = [d.loc[d.group==g,col].to_numpy(float) for g in TRANSFER]
        pairs = [(0,1),(0,2)] if test=='perm' else [(0,1),(0,2),(1,2)]
        ps = [perm_mean(vals[i],vals[j])[1] if test=='perm' else float(mannwhitneyu(vals[i],vals[j],alternative='two-sided',method='exact').pvalue) for i,j in pairs]
        expected = [0.02857142857142857]*2 if test=='perm' else [0.4857142857142857,0.4,0.6285714285714286]
        require(np.allclose(ps,expected,atol=1e-12,rtol=0),'Figure 3 pairwise regression')
        note(q,'Nominal P: '+'; '.join(f'{TRANSFER[i]}–{TRANSFER[j]} {ptext(p)}' for (i,j),p in zip(pairs,ps)))
    for j,k in enumerate(['C','D'],2):
        q=ax[j]; z=l[l.panel.eq(k)]; w=sorted(z.week.unique())
        for _,v in z.groupby('mouse'):
            v=v.sort_values('week'); q.plot(v.week,v.rel_pct,'o-',lw=1,color=TCOLORS[v.g.iloc[0]],alpha=.75)
        wide=z.pivot(index='mouse',columns='week',values='rel_pct')
        def p_sign(x,y):
            d=wide[y]-wide[x];d=d[d!=0];return float(binomtest(int((d>0).sum()),len(d)).pvalue) if len(d) else 1.
        ps=[p_sign(w[0],w[1])] if k=='C' else [p_sign(0,4),p_sign(4,8),p_sign(0,8)]
        expected=[26/4096] if k=='C' else [24/2048,134/2048,1.]
        require(np.allclose(ps,expected,atol=1e-12,rtol=0),'Figure 3 sign-test regression')
        panel(q,k+'  '+('Delayed: before IgG' if k=='C' else 'Early: during IgG'),'Candidate ASV (%)')
        q.set(xticks=w,xlabel='Weeks of HFD')
        if k=='D':
            from matplotlib.lines import Line2D
            q.legend(handles=[Line2D([0],[0],color=TCOLORS[g],marker='o',label=TLABELS[g]) for g in TRANSFER],fontsize=8)
        note(q,'Nominal P = 0.00635 *' if k=='C' else 'W0–4: '+ptext(ps[0])+'; W4–8: '+ptext(ps[1])+'; W0–8: '+ptext(ps[2]))
    save(fig,'Figure_3',out)


def draw_s2(out, report):
    late = {r['marker']:r for r in report['delayed_functional']}
    early = report['early_functional']
    fig,ax = plt.subplots(3,1,figsize=(9,12),layout='constrained')
    q=ax[0]; pos=[]; labs=[]; lead=[];other=[]
    for i,k in enumerate(['PTA-ACK','FRD']):
        z=pd.DataFrame(late[k]['sample_values'])
        for j,w in enumerate([0,6]):
            x=z[z.week==w];pos.append(i*3+j);lead.append(x.lead.mean());other.append(x.other.mean());labs.append(f'{k} W{w}')
    q.bar(pos,lead,label='Candidate ASV',color='#305D80'); q.bar(pos,other,bottom=lead,label='Other ASVs',color='#BEC3CC')
    q.set_xticks(pos,labs); q.legend(fontsize=8);panel(q,'A  Organic-acid markers','Predicted units / community genome equivalent')
    note(q,'; '.join(f'{k}: {late[k]["change_pct"]:+.1f}%, adj. P={ptext(late[k]["p_holm"])}' for k in ['PTA-ACK','FRD']))
    for q,r,title,weeks in [(ax[1],late['PTB-BUK'],'B  Delayed transfer: PTB–BUK',[0,6]),(ax[2],early[0],'C  Early transfer: PTB–BUK',[0,4,8])]:
        z=pd.DataFrame(r['sample_values']);z=z[z.week.isin(weeks)]
        for _,v in z.groupby('mouse'):
            v=v.sort_values('week'); q.plot(v.week,v.community,'o-',lw=1,color='gray' if q is ax[1] else TCOLORS[v.group.iloc[0]],alpha=.7)
        panel(q,title,'Predicted units / community genome equivalent');q.set(xticks=weeks,xlabel='Weeks on HFD')
        if q is ax[2]:
            from matplotlib.lines import Line2D
            q.legend(handles=[Line2D([0],[0],color=TCOLORS[g],marker='o',label=TLABELS[g]) for g in TRANSFER],fontsize=8)
        rr=[r] if q is ax[1] else early
        note(q,'\n'.join(f'W{x["week_from"]}–{x["week_to"]}: {x["change_pct"]:+.1f}%; adj. P={ptext(x["p_holm"])}' for x in rr))
    save(fig,'Supplementary_Figure_S2',out)


def draw_s3(out, report):
    from replay_phenotypes import perm_mean, holm
    a=pd.read_csv(D/'scfa/SCFA_raw.csv'); acids=['acetate','propionate','butyrate']; weeks=[0,3,5,7]
    a['sum_mass']=a[acids].sum(axis=1)
    for k,mw in zip(acids,[60.052,74.079,88.106]):a[k+'_umol_g']=a[k]/mw
    a['sum_molar']=a[[k+'_umol_g' for k in acids]].sum(axis=1)
    for k in acids:a[k+'_mol_pct']=100*a[k+'_umol_g']/a.sum_molar
    metrics=acids+['sum_mass','sum_molar']+[k+'_mol_pct' for k in acids]
    tests=[]
    for k in metrics:
        w=a.pivot(index=['mouse','group'],columns='week',values=k).reindex(columns=weeks)
        v=np.log(w.div(w[0],axis=0)).to_numpy(); auc=np.sum((v[:,1:]+v[:,:-1])/2*np.diff(weeks),axis=1)/7
        g=w.index.get_level_values('group')
        for control in ['CH','NH']:
            tests.append(dict(marker=k,control=control,p=perm_mean(auc[g=='HH'],auc[g==control])[1]))
    tests=pd.DataFrame(tests); tests['holm']=holm(tests.p.to_numpy()); require(len(tests)==16,'SCFA AUC correction family')
    ref=pd.read_csv(D/'scfa/SCFA_tests.csv'); ref=ref[(ref.variant=='all')&(ref.contrast=='logFC_AUC')]
    merged=tests.merge(ref,on=['marker','control'],suffixes=('','_ref'),validate='one_to_one')
    require(len(merged)==16 and np.allclose(merged[['p','holm']],merged[['p_ref','holm_ref']],atol=1e-12,rtol=0),'SCFA treatment replay mismatch')
    fig,axes=plt.subplots(2,2,figsize=(12,9),layout='constrained')
    for i,(q,k) in enumerate(zip(axes.ravel(),acids+['sum_molar'])):
        for g in TRANSFER:
            z=a[a.group==g].groupby('week')[k].agg(['mean','sem']);q.errorbar(z.index,z['mean'],yerr=z['sem'],color=TCOLORS[g],marker='o',capsize=2,label=TLABELS[g])
        rr=[r for r in report['scfa_temporal'] if r['marker']==k]
        t=tests[tests.marker==k].set_index('control')
        note(q,'W0 vs 3/5/7: '+' / '.join(ptext(r['p_holm']) for r in rr)+'\nAUC HH vs CH/NH: '+' / '.join(f'{t.loc[g,"holm"]:.3f}' for g in ['CH','NH']))
        panel(q,'ABCD'[i]+'  '+('Total SCFAs' if k=='sum_molar' else k.capitalize()),'µmol/g dry feces' if k=='sum_molar' else 'µg/g dry feces')
        q.set(xticks=weeks,xlabel='Weeks on HFD');q.legend(fontsize=8)
    save(fig,'Supplementary_Figure_S3',out)


def draw_diet(out, report):
    from replay_diet_switch import numeric, matrix, results, split, welch_anova
    root=D/'diet_switch'; f7=report['figure7'];f8=report['figure8'];s6=report['S6'];ml=report['mouse_level']
    serum=numeric(root,'serum',(7,12,20),12)
    m=numeric(root,'fecal_mouse',(0,4,7,*range(8,21)),12); m={w:x for w,x in m.items() if w>=8}
    h=numeric(root,'fecal_human',range(9,21),8)
    bw=numeric(root,'body_weight',range(21),12)
    blood={w:np.array([[float(v) if v else np.nan for v in s.split(',')] for s in row]) for w,row in matrix(root,'blood').items()}
    tg={w:x[:,0] for w,x in blood.items()};hdl={w:x[:,1] for w,x in blood.items()};ratio={w:tg[w]/hdl[w] for w in tg};percent={w:100*(x/bw[0]-1) for w,x in bw.items()}
    # Figure 7: design, fecal time courses and AUCs, serum time course and paired changes.
    fig=plt.figure(figsize=(14,13),layout='constrained');gs=fig.add_gridspec(4,6,height_ratios=[.8,1.4,1.4,1.4]);q=fig.add_subplot(gs[0,:]);panel(q,'A  FcRn intervention after high-fat feeding');q.barh([0],[8],left=0,color='#A8753E',height=.35,label='HFD');q.barh([0],[12],left=8,color='#7A9B75',height=.35,label='Chow');q.scatter(range(8,19),[.45]*11,marker='v',color='#305D80');q.text(13,.72,'11 weekly i.p. doses: GL, MSTHN or PBS',ha='center');q.axvspan(18.5,20.2,alpha=.15,color='gray');q.set(xlim=(-.5,20.5),ylim=(-.5,1.1),yticks=[],xticks=[0,8,18,20],xlabel='Study week (schematic)');q.legend(loc='upper left',fontsize=8)
    q=fig.add_subplot(gs[1,:4]);series(q,m,divisor=100,washout=True);panel(q,'B  Fecal endogenous mouse IgG','ng/mg wet feces')
    q=fig.add_subplot(gs[1,4:]);dot(q,ml['mouse_fecal_auc']);panel(q,'W8–18 AUC','ng·week/mg');note(q,pairs_text(f7['mouse_fecal_auc']))
    q=fig.add_subplot(gs[2,:4]);series(q,h,groups=GROUPS[:2],divisor=100,washout=True);panel(q,'C  Fecal administered human IgG','ng/mg wet feces')
    q=fig.add_subplot(gs[2,4:]);dot(q,ml['human_fecal_auc'],GROUPS[:2]);panel(q,'W9–18 AUC','ng·week/mg');note(q,'Exact P='+ptext(f7['human_fecal_auc']['pairwise_exact']))
    q=fig.add_subplot(gs[3,:2]);series(q,serum);panel(q,'D  Serum mouse IgG','mg/mL')
    for j,w in enumerate([12,20]):
        q=fig.add_subplot(gs[3,2+2*j:4+2*j]);dot(q,serum[w]-serum[7]);panel(q,f'W{w} minus W7','mg/mL');note(q,pairs_text(f7[f'serum_change_{w}']).replace(', ', '\n'))
    save(fig,'Figure_7',out)
    # Figure 8: lipid measurements and locked compact-vacuole index; illustrative H&E from deck.
    fig=plt.figure(figsize=(14,12),layout='constrained');gs=fig.add_gridspec(3,6,height_ratios=[1.2,1.15,1.1]);
    for j,(key,values,title,unit) in enumerate([('TG',tg,'A  Serum TG','mg/dL'),('ratio',ratio,'B  Serum TG/HDL','ratio')]):
        q=fig.add_subplot(gs[0,j*3:j*3+3]);series(q,values);panel(q,title,unit);note(q,'W7 overall P='+ptext(welch_anova(split(values[7])))+'\n'+'\n'.join(f'W{w}: '+pairs_text(f8[key+str(w)]).replace('\n','; ') for w in [12,20]))
    for j,(k,vals,title,unit) in enumerate([('dTG',ml['TG_change'],'C  Change in TG','mg/dL'),('dratio',ml['TG_HDL_change'],'D  Change in TG/HDL','ratio')]):
        q=fig.add_subplot(gs[1,j*3:j*3+3]);dot(q,vals);panel(q,title,unit);note(q,pairs_text(f8[k]))
    hashes8=pictures(fig,gs[2,:4].subgridspec(1,3),8,'E  Archived H&E 50×')
    q=fig.add_subplot(gs[2,4:]);dot(q,ml['HE_compact_area_pct']);panel(q,'F  Compact vacuole area','%');note(q,pairs_text(f8['histology']).replace(', ', '\n'))
    save(fig,'Figure_8',out)
    # S5: actual concentrations, raw RLU scaled only for display.
    wells=pd.read_csv(root/'receptor/S5_wells.csv');require(len(wells)==80 and not wells.duplicated(['panel','well']).any(),'Receptor well inventory')
    fig,axes=plt.subplots(1,3,figsize=(14,4.8),layout='constrained');
    for q,p,title in zip(axes,'ABC',['FcRn pH 6.0','FcRn pH 7.2','FcγRIIIa (V158)']):
        z=wells[wells.panel==p];expected=['Standard','GL','MSTHN'] if p!='C' else ['Standard','WT','GL','MSTHN'];require(set(z.reagent)==set(expected),'Unexpected receptor reagents')
        for g in expected:
            v=z[z.reagent==g].sort_values('concentration_ug_ml');require(len(v)==8 and (v.concentration_ug_ml>0).all(),'Receptor input')
            q.plot(np.log10(v.concentration_ug_ml),v.raw_RLU/1e5,'o-',label=g,color={**COLORS,'Standard':'#454545','WT':'#789C8A'}[g],ms=3)
        panel(q,p+'  '+title,'RLU (×10⁵)');q.set_xlabel('log₁₀ IgG (µg/mL)');q.legend(fontsize=8)
    save(fig,'Supplementary_Figure_S5',out)
    # S6: body-weight change, HDL, glucose, complementary archived fields.
    fig=plt.figure(figsize=(12,10),layout='constrained');gs=fig.add_gridspec(3,6,height_ratios=[1.1,1,1.1]);q=fig.add_subplot(gs[0,:]);series(q,percent,switch=True);panel(q,'A  Body weight','Change from W0 (%)');note(q,'W8–18 AUC overall P='+ptext(s6['BW_AUC']['omnibus']))
    q=fig.add_subplot(gs[1,:3]);series(q,hdl,switch=True);panel(q,'B  Serum HDL','mg/dL');note(q,'Overall P: '+'; '.join(f'W{w} {ptext(s6[f"HDL{w}"]["omnibus"])}' for w in [7,12,20]))
    q=fig.add_subplot(gs[1,3:]);dot(q,blood[20][:,2]);panel(q,'C  Week-20 glucose','mg/dL');note(q,'Overall P='+ptext(s6['glucose20']['omnibus']))
    hashes6=pictures(fig,gs[2,:].subgridspec(1,3),14,'D  Archived H&E 200× (separate fields)');save(fig,'Supplementary_Figure_S6',out)
    return {'Figure_8E':hashes8,'S6D':hashes6}


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out',type=Path,default=ROOT/'results/figure_replay_current');args=ap.parse_args();out=args.out.resolve()
    require(not out.exists() or not any(out.iterdir()),'Use a new/empty output directory; preserve earlier renderings')
    out.mkdir(parents=True,exist_ok=True)
    require(sha(DECK)==DECK_SHA,'Artwork identity')
    with (ROOT/'docs/current-figure-source-manifest.tsv').open(newline='',encoding='utf-8') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    expected_manifest={'scripts/regenerate_current_figures.py','scripts/replay_restored_endpoints.py','docs/current-figure-replay.md'}
    require(len(rows)==3 and {r['path'] for r in rows}==expected_manifest,'Current figure source manifest inventory')
    for r in rows:
        p=ROOT/r['path'];require(p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],'Current figure source mismatch: '+r['path'])
    # Run checked upstream replay modules; original renderer and its manifest remain unchanged.
    run('check_release_manifests.py');run('verify_integrated_sources.py');run('replay_functional.py');run('replay_phenotypes.py')
    legacy=out/'legacy_content';run('regenerate_figures.py','--out',legacy)
    prev=json.loads((legacy/'report.json').read_text());require(prev['status']=='PASS_CONTENT_RENDER' and len(prev['figures'])==10,'Legacy rendering gate')
    for name,digest in prev['figures'].items():
        p=legacy/name;require(sha(p)==digest,'Legacy rendering checksum');(out/name).write_bytes(p.read_bytes())
    run('replay_restored_endpoints.py','--repo',ROOT,'--output',out/'restored_endpoints.json')
    run('replay_diet_switch.py','--output',out/'diet_switch.json')
    restored=json.loads((out/'restored_endpoints.json').read_text());require(restored['status']=='PASS_RESTORED_ENDPOINTS','Restored endpoint gate')
    diet=json.loads((out/'diet_switch.json').read_text())
    draw_f3(out);draw_s2(out,restored);draw_s3(out,restored);photos=draw_diet(out,diet)
    expected={f'Figure_{i}.png' for i in range(1,9)}|{f'Supplementary_Figure_S{i}.png' for i in range(1,7)}
    require({p.name for p in out.glob('*.png')}==expected,'Current figure inventory')
    figures={}
    for name in sorted(expected):
        p=out/name
        with Image.open(p) as im: im.verify()
        figures[name]=sha(p)
    report=dict(status='PASS_CURRENT_CONTENT_RENDER',figures=figures,artwork_sha256=DECK_SHA,archived_picture_hashes=photos,
                scope='Independent numerical content checks; historical panels retained where scientifically unchanged. Not pixel-identical, full annotation-equivalent, raw-read or TIFF reconstruction.',
                legacy_content_report_sha256=sha(legacy/'report.json'),restored_endpoints_sha256=sha(out/'restored_endpoints.json'),diet_switch_sha256=sha(out/'diet_switch.json'))
    (out/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2));print('PASS: 14 current content figures')

if __name__=='__main__': main()
