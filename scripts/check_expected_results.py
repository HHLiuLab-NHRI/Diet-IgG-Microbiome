#!/usr/bin/env python3
"""Regression checks against rounded numerical results stated in the manuscript."""
import json
from pathlib import Path
from math import isclose
r=json.loads((Path(__file__).resolve().parents[1]/'results'/'table_replay.json').read_text())
def close(value,expected,tol):
    assert isclose(value,expected,rel_tol=0,abs_tol=tol), (value,expected,tol)
f2=r['figure_2']; f3=r['figure_3']; f5=r['figure_5']; f6=r['figure_6']
for key,a,b,p in [('serum_auc',158.82,136.42,.484),('serum_week8',31.70,27.48,.471)]:
    close(f2[key]['means']['HFD-IgG'],a,.005); close(f2[key]['means']['chow-IgG'],b,.005); close(f2[key]['p_welch'],p,.0005)
for key,a,b,p in [('early',23.09,13.78,.015),('delayed',16.12,14.56,.687)]:
    close(f2[key]['means']['HFD-IgG'],a,.005); close(f2[key]['means']['chow-IgG'],b,.005); close(f2[key]['p_welch'],p,.0005)
close(f2['between_cohort_contrast_p'],.121,.0005)
for co,values in [('early',{'0':12.57,'4':4.49,'8':12.25}),('delayed',{'0':6.76,'6':2.19})]:
    for w,v in values.items(): close(f3[co]['week_means'][w],v,.005)
close(f3['delayed']['paired_tests']['0_6']['p'],.00635,.000005)
close(f3['early']['paired_tests']['0_4']['p_holm'],.0352,.00005)
close(f3['early']['paired_tests']['IgG_vs_PBS_change']['p_permutation'],.0545,.00005)
for k,v in zip(['HFD-IgG','chow-IgG','PBS'],[-1.51,-3.23,-3.93]): close(f3['bead_to_total']['means'][k],v,.005)
for k,v in zip(['HFD-IgG','chow-IgG','PBS'],[.672,.839,.820]): close(f5['normalized_auc_means'][k],v,.0005)
close(f5['p_exact']['HFD_vs_chow'],.0286,.00005); close(f5['p_holm']['HFD_vs_chow'],.0571,.00005); close(f5['absolute_auc_p_exact']['HFD_vs_chow'],.2,1e-8)
for k,v in zip(['HFD-IgG','chow-IgG','PBS'],[12.29,26.63,30.29]): close(f6['early_ORO_means'][k],v,.005)
for row,rho,p,adj,adj3 in zip(f6['correlations'],[0,-.714,-.810],[1,.0503,.0295],[1,.2517,.177],[1,.1007,.0885]):
    close(row['rho'],rho,.0005); close(row['p_exact'],p,.00005); close(row['p_holm_six'],adj,.0005); close(row['p_holm_three'],adj3,.00005); assert row['total_permutations']==576
print('PASS: manuscript numerical regression checks')
