#!/usr/bin/env python3
"""Generate manuscript tables directly from the verified publication CSVs."""
from pathlib import Path
from fractions import Fraction
import pandas as pd
import json
from decimal import Decimal, ROUND_CEILING
ROOT=Path(__file__).resolve().parent
OUT=ROOT.parent/'manuscript/tables';OUT.mkdir(parents=True,exist_ok=True)

def load(f): return pd.read_csv(ROOT/'tables'/f)
def ceiling_scaled(s):
    return format((Decimal(str(s))*1000).quantize(Decimal('0.000001'),rounding=ROUND_CEILING),'f')

def rate_scaled(v):
    return int(v.secure_key_bits)/int(v.N)*1000

def sci(n):
    n=int(n); e=len(str(n))-1; m=n/10**e
    return ('$10^{%d}$'%e) if m==1 else ('$%g\\times10^{%d}$'%(m,e))
def table(name,caption,label,headers,rows,align=None,notes=''):
    align=align or 'l'+'r'*(len(headers)-1)
    s='\\begin{table}[tbp]\n\\ifredline\\color{revisionred}\\fi\n\\centering\\small\n\\caption{'+caption+'}\n\\label{'+label+'}\n'
    s+='\\begin{tabular}{@{}'+align+'@{}}\n\\toprule '+' & '.join(headers)+' \\\\ \\midrule\n'
    s+='\n'.join(' & '.join(str(x) for x in row)+' \\\\' for row in rows)
    s+='\n\\bottomrule\n\\end{tabular}\n'
    if notes: s+='\\par\\smallskip\\parbox{.97\\linewidth}{\\footnotesize '+notes+'}\n'
    s+='\\end{table}\n'
    (OUT/(name+'.tex')).write_text(s)

ep=load('T02_sampled_dynamic_endpoints.csv');rows=[]
for p,pname in [('local','Primary'),('github','Alternate')]:
 for src in ['SP','WCP']:
  sub=ep[(ep.profile==p)&(ep.source==src)]
  rows.append([pname,src]+[f'{int(sub[sub.configuration==c].iloc[0].largest_tested_positive_km)} / {int(sub[sub.configuration==c].iloc[0].next_tested_zero_km)}' for c in 'ABCD'])
table('main_endpoints','Sampled positive/zero boundaries in kilometres at $N=10^{12}$. Each cell reports the largest tested positive-key distance / next tested zero-key distance.','tab:sampled_reaches',['Profile','Source','A','B','C','D'],rows,'llrrrr')

d=load('T06_matched_comparison.csv');rows=[]
for src in ['SP','WCP']:
 v=d[(d.source==src)&(d.N==10**12)].iloc[0]
 rows.append([src,f'{int(v.pooled_key_bits)/int(v.N)*1e3:.6f}',f'{int(v.sector_key_bits)/int(v.N)*1e3:.6f}',f'{v.relative_gain_percent:.4f}',ceiling_scaled(v.pooled_Kamin_Eq16_ceiling),ceiling_scaled(v.pooled_fixed_length_weighted_Renyi_nominal_ceiling)])
table('main_matched','Matched design at 50 km and $N=10^{12}$. All rate columns are in $10^{-3}$ bits per emitted signal round; gain is relative to the computed pooled key. The ceilings apply only to the restricted pooled formula classes and are rounded upward; other displayed rates are rounded to nearest.','tab:matched_summary',['Source',r'$10^3R_{\rm p}$',r'$10^3R_{\rm s}$',r'Gain (\%)',r'$10^3U_{\rm G}$',r'$10^3U_{\rm R}$'],rows)

cfg=json.loads((ROOT/'reference/phase8/results/benchmark_config.json').read_text());rows=[]
for m in range(8):
 vals=[]
 for p in ['local','github']:
  vals.extend([f'{float(Fraction(cfg["profiles"][p]["e0"][m])):.9f}',f'{float(Fraction(cfg["profiles"][p]["kappa"][m])):.9f}'])
 rows.append([str(m)]+vals)
table('si_dynamic_profiles','Synthetic dynamic-profile coefficients. Intercepts are dimensionless and slopes are in km$^{-1}$. Printed values are rounded; the accompanying configuration stores the exact rational inputs.','si:tab:dynamic_profiles',['Class $m$','$e_{0,m}$ primary',r'$\kappa_m$ primary','$e_{0,m}$ alternate',r'$\kappa_m$ alternate'],rows)

d=load('T03_dynamic_selection_conditioning.csv');rows=[]
for _,v in d.iterrows():
 rows.append(['Primary' if v.scenario=='dynamic_local' else 'Alternate',v.source]+[f'{int(v[c])/int(v.N)*1e3:.6f}' for c in 'ABCD']+[f'{v.condition_only_percent_selected:.4f}'])
table('si_dynamic_50km','Dynamic calculations at 50 km and $N=10^{12}$. Rates A--D are in $10^{-3}$ bits per signal round. The final column isolates conditioning at a fixed selected set.','si:tab:dynamic50',['Profile','Source','A','B','C','D',r'$(D/B-1)100\%$'],rows,'llrrrrr')

d=load('T04_static_partition_comparison.csv');rows=[]
for src in ['SP','WCP']:
 s=d[(d.source==src)&(d.N==10**12)]
 rows.append([src]+[f'{rate_scaled(s[s.M==m].iloc[0]):.6f}' for m in [1,2,4,8]])
table('si_static','Static reference rates at 50 km and $N=10^{12}$, in $10^{-3}$ bits per emitted signal round. All physical classes are retained.','si:tab:static',['Source','$M=1$','$M=2$','$M=4$','$M=8$'],rows)

d=load('T05_sampled_finite_size_crossovers.csv');rows=[]
for _,v in d.iterrows():rows.append([v.source,int(v.M),sci(v.last_tested_nonpositive_gain_N),sci(v.first_tested_positive_gain_N),f'{int(v.gain_bits_at_first):,}'])
table('si_crossovers','Sampled sign changes of the integer sector-minus-pooled key. These are grid intervals, not continuous or universal block-size thresholds.','si:tab:crossovers',['Source','$M$','Last nonpositive $N$','First positive $N$','Gain (bits)'],rows,'lrrrr')

d=load('T07_homogeneous_controls.csv');rows=[]
for _,v in d.iterrows():rows.append([v.source,sci(v.N),int(v.sector_M),f'{int(v.pooled_key_bits):,}',f'{int(v.sector_key_bits):,}'])
table('si_homogeneous','Homogeneous matched controls. Equal class errors give identical pooled and sector integer keys for all eight displayed source/block-size cases.','si:tab:homogeneous',['Source','$N$','$M$','Pooled bits','Sector bits'],rows)

d=load('T09_weak_heterogeneity_negative_control.csv');rows=[]
for _,v in d.iterrows():rows.append([v.source,sci(v.N),f'{int(v.extra_key_bits):,}',f'{float(v.relative_gain_percent):+.7f}'])
table('si_weak','Weak harmonic heterogeneity $A=0.005$, all classes retained, 50 km. Signed gains use exact integer keys before conversion to percentages.','si:tab:weak',['Source','$N$',r'$\ell_8-\ell_1$ (bits)',r'Relative gain (\%)'],rows)

d=load('T10_chronology_controls.csv');rows=[]
for src in ['SP','WCP']:
 for N in [10**10,10**12,10**14]:
  for sched in ['periodic','monotone']:
   s=d[(d.source==src)&(d.N==N)&(d.schedule==sched)]
   policies=['pooled','balanced_mixed','class_aligned','time_bin']
   assert set(s.policy)==set(policies) and len(s)==4, 'Unexpected chronology policies'
   rows.append([src,sci(N),sched.capitalize()]+[f'{rate_scaled(s[s.policy==p].iloc[0]):.6f}' for p in policies])
table('si_chronology','Exact synthetic chronology mappings. Rates are in $10^{-3}$ bits per emitted signal round, with common reconciliation and variance conventions for each source/block size.','si:tab:chronology',['Source','$N$','Order','Pooled','Mixed','Aligned','Time'],rows,'lr l rrrr'.replace(' ',''))

d=load('T11_characterized_intensity_sensitivity.csv');rows=[]
for rad in [0,.0001,.001]:
 s=d[d.relative_intensity_radius==rad]
 rows.append(['0' if rad==0 else ('$10^{-4}$' if rad==.0001 else '$10^{-3}$')]+[f'{rate_scaled(s[s.M==m].iloc[0]):.6f}' for m in [1,2,4,8]])
table('si_intensity',r'WCP characterized-intensity sensitivity at 50 km, $N=10^{12}$. Rates are in $10^{-3}$ bits per signal round. The conditional-Poisson assumptions of Supplementary Section~\ref{si:intensity} are required.','si:tab:intensity',['Relative radius','$M=1$','$M=2$','$M=4$','$M=8$'],rows)

d=load('T12_basis_sensitivity.csv');rows=[]
for src in ['SP','WCP']:
 for pZ in [.5,.95]:
  s=d[(d.source==src)&(d.pZ==pZ)]
  rows.append([src,f'{pZ:g}']+[f'{rate_scaled(s[s.M==m].iloc[0]):.6f}' for m in [1,2,4,8]])
table('si_basis','Basis-bias sensitivity at 50 km, $N=10^{12}$. Rates are in $10^{-3}$ bits per signal round. A larger generation-basis probability changes both the key fraction and the score/variance costs.','si:tab:basis',['Source','$p_Z^A=p_Z^B$','$M=1$','$M=2$','$M=4$','$M=8$'],rows,'lrrrrr')

d=load('T13_cutoff_sensitivity.csv');rows=[]
for K in [6,10,14]:
 s=d[d.K==K]
 rows.append([str(K)]+[f'{int(s[s.M==m].iloc[0].secure_key_bits):,}' for m in [1,2,4,8]])
table('si_cutoff','WCP photon-cutoff sensitivity at 50 km, $N=10^{12}$. Entries are certified integer keys. The full Poisson tail remains in the model for every cutoff.','si:tab:cutoff',['$K$','$M=1$','$M=2$','$M=4$','$M=8$'],rows)
print(f'Generated {len(list(OUT.glob("*.tex")))} manuscript tables')
