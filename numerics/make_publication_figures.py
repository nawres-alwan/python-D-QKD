#!/usr/bin/env python3
"""Rebuild publication graphics from verified tables and explicit analytic models.

No points are inferred from images. Numerical plots use the selected certified
integer key lengths, divided by the exact emitted-round count. Analytic figures
are explanatory identities, not independent security or device certificates.
"""
from pathlib import Path
from fractions import Fraction
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle

ROOT = Path(__file__).resolve().parent
OUT = ROOT.parent/'manuscript'/'figures'
OUT.mkdir(parents=True, exist_ok=True)
TAB = ROOT/'tables'
plt.rcParams.update({
    'font.family':'DejaVu Serif', 'font.size':11, 'axes.titlesize':12,
    'axes.labelsize':11, 'legend.fontsize':9, 'xtick.labelsize':10,
    'ytick.labelsize':10, 'mathtext.fontset':'stix', 'pdf.fonttype':42,
    'ps.fonttype':42, 'axes.spines.top':False, 'axes.spines.right':False,
    'axes.linewidth':0.8, 'lines.linewidth':1.6, 'savefig.bbox':'tight',
    'savefig.pad_inches':0.06,
})
COLORS=['#205E97','#CE6A26','#27816F','#7753A2']
MARKS=['o','s','^','D']
manifest=[]

def load(name):
    return pd.read_csv(TAB/name)

def style(ax, xlabel=None, ylabel=None):
    ax.grid(True, alpha=.2, linewidth=.6)
    ax.set_axisbelow(True)
    if xlabel: ax.set_xlabel(xlabel)
    if ylabel: ax.set_ylabel(ylabel)

def save(fig,name,sources,description):
    fig.savefig(OUT/(name+'.pdf'))
    fig.savefig(OUT/(name+'.png'),dpi=220)
    fig.savefig(OUT/(name+'.svg'))
    manifest.append({'id':name,'description':description,'sources':sources,
      'pdf_sha256':hashlib.sha256((OUT/(name+'.pdf')).read_bytes()).hexdigest()})
    plt.close(fig)

def rate(d):
    return d['secure_key_bits'].to_numpy(dtype=float)/d['N'].to_numpy(dtype=float)

# F01: physical interface and causal control, not a hardware demonstration.
fig,ax=plt.subplots(figsize=(7.4,4.6))
ax.set(xlim=(0,10),ylim=(0,6.2));ax.axis('off')
def box(x,y,w,h,text,color='#EDF3F8',fs=10):
    patch=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.06,rounding_size=.10',
        facecolor=color,edgecolor='#34485E',linewidth=.8)
    ax.add_patch(patch); ax.text(x+w/2,y+h/2,text,ha='center',va='center',fontsize=fs)
def arrow(x1,y1,x2,y2,color='#34485E',dash='-'):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',
        mutation_scale=9,linewidth=1,color=color,linestyle=dash))
box(.35,5,9.3,.85,'Public prescribed control path  →  PSB phase  →  sector schedule $m^N$\nSchedule and retention mask fixed before transmission',fs=10)
box(.35,3.45,2.65,1.05,'Alice: two-bin source\n'+r'BB84 phase $\pi b+\chi_\beta$'+'\n'+r'Sector phase $+\theta_m$')
box(3.9,3.45,1.65,1.05,'Quantum\nchannel',color='#F7F0E9')
box(6.45,3.45,3.2,1.05,r'Bob: inverse $-\widehat\theta_m$'+'\n'+r'Basis selector $-\chi_{\beta\prime}$'+'\n'+r'Interferometer: $D_0,D_1,\varnothing$')
arrow(3.05,3.98,3.85,3.98);arrow(5.6,3.98,6.4,3.98)
arrow(1.68,4.97,1.68,4.56,dash='--');arrow(8.05,4.97,8.05,4.56,dash='--')
box(.35,2.02,2.65,.9,'Fresh private choices\nbit, basis, intensity\nand global phase',color='#EEF6F0',fs=8.6)
box(6.45,2.02,3.2,.9,'Fresh private basis choice\nTrusted conclusive filter',color='#EEF6F0',fs=8.8)
arrow(1.68,2.96,1.68,3.4);arrow(8.05,2.96,8.05,3.4)
box(.35,.38,9.3,1.05,'Authenticated discussion and score test\nOne reconciliation/verification step → one privacy-amplification hash',fs=9.1)
arrow(1.68,1.98,1.68,1.48);arrow(8.05,1.98,8.05,1.48)
ax.text(5,1.72,'Sequential model: Bob fixes round $i$ before Alice releases round $i+1$',ha='center',fontsize=9)
save(fig,'F01_architecture', ['Analytic protocol in manuscript Sections 2 and 3'],
    'Corrected public-control and trusted receiver schematic; active Bob phase has negative sign.')

grid=pd.read_csv(ROOT/'reference/phase8/results/finite_key_grid.csv')
for profile,num in [('local','02'),('github','03')]:
    fig,axs=plt.subplots(1,2,figsize=(7.2,3.55),layout='constrained')
    for ax,source in zip(axs,['SP','WCP']):
        d=grid[(grid.scenario=='dynamic_'+profile)&(grid.source==source)&(grid.N==10**12)]
        for j,(c,label) in enumerate(zip('ABCD',['A: pooled, all','B: pooled, selected','C: sector, all','D: sector, selected'])):
            v=d[d.configuration==c].sort_values('distance_km')
            yy=rate(v); pos=yy>0
            ax.plot(v.distance_km[pos],yy[pos],color=COLORS[j],marker=MARKS[j],markersize=3,
                    label=label,markevery=max(1,int(pos.sum()/9)))
            # Explicitly plot zero-key points on a separate labeled baseline.
            ax.plot(v.distance_km[~pos],np.full((~pos).sum(),1.6e-8),color=COLORS[j],
                    linestyle='none',marker=MARKS[j],markersize=2.5,alpha=.65)
        ax.set_yscale('log');ax.set_ylim(1.0e-8,.25);ax.set_xlim(0,200)
        ax.set_yticks([1.6e-8,1e-6,1e-4,1e-2,1e-1],['0 key',r'$10^{-6}$',r'$10^{-4}$',r'$10^{-2}$',r'$10^{-1}$'])
        ax.set_title('Single photon' if source=='SP' else 'Weak coherent pulses')
        style(ax,'Distance (km)',r'$R=\ell/N$ (bits per signal round)' if source=='SP' else None)
        ax.legend(loc='upper right',fontsize=8)
    save(fig,'F'+num+'_dynamic_'+('primary' if profile=='local' else 'alternate'),
        ['reference/phase8/results/finite_key_grid.csv','reference/phase8/results/benchmark_config.json'],
        'Dynamic four-way comparison; zero keys explicitly shown on a categorical bottom baseline.')

# F04: dense finite-size grid, including all negative differences.
d=load('T04_static_partition_comparison.csv')
ref=pd.read_csv(ROOT/'results/refined_static_selected.csv')
fig,axs=plt.subplots(2,2,figsize=(7.2,5.35),layout='constrained')
for col,source in enumerate(['SP','WCP']):
    sub=ref[ref.source==source]
    pool=sub[sub.M==1].sort_values('N'); Ns=pool.N.to_numpy(); base=rate(pool)
    for j,m in enumerate([1,2,4,8]):
        v=sub[sub.M==m].sort_values('N'); rr=rate(v)
        axs[0,col].plot(Ns,rr,color=COLORS[j],marker=MARKS[j],markersize=3,label=f'$M={m}$')
        if m!=1: axs[1,col].plot(Ns,rr-base,color=COLORS[j],marker=MARKS[j],markersize=3,label=f'$M={m}$')
    axs[0,col].set_title('Single photon' if source=='SP' else 'Weak coherent pulses')
    for row in range(2):
        ax=axs[row,col];ax.set_xscale('log');ax.set_xlim(1e8,1e14)
        style(ax,r'Emitted signal rounds $N$' if row else None,
              (r'$R$ (bits per signal round)' if row==0 else r'$R_M-R_1$ (bits per signal round)') if col==0 else None)
        ax.ticklabel_format(axis='y',style='sci',scilimits=(-2,2),useMathText=True)
    axs[1,col].axhline(0,color='#555555',lw=.8)
    axs[0,col].legend(ncol=2,fontsize=8)
save(fig,'F04_static_block_size',['results/refined_static_selected.csv'],
     'Refined block-size scan at 50 km with all eight physical classes retained.')

# F05: separately defined matched-comparison design.
mat=load('T06_matched_comparison.csv')
fig,axs=plt.subplots(1,2,figsize=(7.2,3.7),layout='constrained')
for ax,source in zip(axs,['SP','WCP']):
    v=mat[mat.source==source].sort_values('N')
    for j,(key,label) in enumerate([
       ('pooled_rate','Computed pooled'),('sector_rate','Computed sector'),
       ('pooled_Kamin_Eq16_ceiling','Restricted GEAT ceiling'),
       ('pooled_fixed_length_weighted_Renyi_nominal_ceiling',r'Restricted R\'enyi ceiling')]):
        if j==3: label='Restricted Rényi ceiling'
        yy=(v.pooled_key_bits/v.N if key=='pooled_rate' else v.sector_key_bits/v.N if key=='sector_rate' else v[key])
        ax.plot(v.N,yy,color=COLORS[j],marker=MARKS[j],markersize=4,
                linestyle='--' if j>1 else '-',label=label)
    ax.set_xscale('log');ax.set_title('Single photon' if source=='SP' else 'Weak coherent pulses')
    ax.set_ylim(bottom=0);style(ax,r'Emitted signal rounds $N$',r'$R$ (bits per signal round)' if source=='SP' else None)
    ax.ticklabel_format(axis='y',style='sci',scilimits=(-2,2),useMathText=True)
    ax.legend(loc='lower right',fontsize=8)
save(fig,'F05_matched_comparison',['tables/T06_matched_comparison.csv'],
     'Computed rates and restricted pooled formula ceilings under matched inputs; not capacity bounds.')

# F06: harmonic heterogeneity, global and low-amplitude views.
har=pd.read_csv(ROOT/'results/harmonic_selected.csv')
har['A']=har.scenario.map(lambda x:float(Fraction(x.split('=',1)[1])))
fig,axs=plt.subplots(2,2,figsize=(7.2,5.2),layout='constrained')
for row,source in enumerate(['SP','WCP']):
    for j,N in enumerate([10**10,10**12,10**14]):
        s=har[(har.source==source)&(har.N==N)]
        p=s[s.M==1].sort_values('A'); q=s[s.M==8].sort_values('A')
        xs=p.A.to_numpy();ys=rate(q)-rate(p)
        for col in [0,1]:
            use=xs<=.05 if col else np.ones(len(xs),bool)
            axs[row,col].plot(xs[use],ys[use],color=COLORS[j],marker=MARKS[j],markersize=4,label=fr'$N=10^{{{int(np.log10(N))}}}$')
    for col in range(2):
        ax=axs[row,col];ax.axhline(0,color='#555555',lw=.8)
        ax.set_title(('Single photon' if source=='SP' else 'WCP')+(' — full scan' if col==0 else ' — small amplitude'))
        style(ax,r'Harmonic amplitude $A$',r'$R_8-R_1$ (bits per signal round)' if col==0 else None)
        ax.ticklabel_format(axis='y',style='sci',scilimits=(-2,2),useMathText=True)
        ax.legend(fontsize=8)
save(fig,'F06_harmonic_scan',['results/harmonic_selected.csv','results/additional_config.json'],
     'Net finite-key gain includes all costs; amplitude is a synthetic model parameter.')

# F07: bounded, characterized intensity sensitivity.
rob=load('T11_characterized_intensity_sensitivity.csv')
fig,ax=plt.subplots(figsize=(6.5,3.45),layout='constrained')
xx=np.arange(3);width=.19
for j,m in enumerate([1,2,4,8]):
    v=rob[rob.M==m].sort_values('relative_intensity_radius')
    ax.bar(xx+(j-1.5)*width,rate(v)*1e3,width,color=COLORS[j],label=f'$M={m}$')
ax.set_xticks(xx,['0',r'$10^{-4}$',r'$10^{-3}$'])
style(ax,'Relative characterized intensity radius',r'$10^3 R$ (bits per signal round)')
ax.legend(ncol=4,loc='upper right',fontsize=9);ax.set_ylim(0,1.9)
ax.text(2,.10,'All keys zero',ha='center',fontsize=10)
save(fig,'F07_intensity_robustness',['tables/T11_characterized_intensity_sensitivity.csv'],
     'Certified-key sensitivity under the conditional-Poisson characterized intensity model.')

# F08: fixed exact chronology definitions and induced label partitions.
chron=load('T10_chronology_controls.csv')
fig,axs=plt.subplots(2,2,figsize=(7.2,5.4),layout='constrained')
errors=np.array([.005,.010,.015,.022,.032,.045,.060,.080])
for col,schedule in enumerate(['periodic','monotone']):
    classes=np.tile(np.arange(8),(8,1)) if schedule=='periodic' else np.tile(np.arange(8)[:,None],(1,8))
    im=axs[0,col].imshow(100*errors[classes],vmin=.5,vmax=8,cmap='viridis',aspect='auto')
    axs[0,col].set_title(schedule.capitalize()+' order')
    axs[0,col].set(xlabel='Within-window block $w$',ylabel='Time window $t$',xticks=[0,3,7],yticks=[0,3,7])
    s=chron[(chron.schedule==schedule)&(chron.source=='WCP')&(chron.N==10**12)]
    policies=['pooled','balanced_mixed','class_aligned','time_bin']
    # Enforce actual stored policy vocabulary.
    assert set(s.policy)==set(policies) and len(s)==4, 'Unexpected chronology policies'
    vals=[int(s[s.policy==p].iloc[0].secure_key_bits)/int(s[s.policy==p].iloc[0].N)*1e3 for p in policies]
    axs[1,col].bar(range(4),vals,color=COLORS)
    axs[1,col].set_xticks(range(4),['Pooled','Mixed','Aligned','Time'],rotation=15)
    axs[1,col].set_ylim(0,1.8)
    style(axs[1,col],None,r'$10^3 R$ (bits per signal round)' if col==0 else None)
    for i,y in enumerate(vals): axs[1,col].text(i,y+.035,f'{y:.3f}',ha='center',fontsize=9)
fig.colorbar(im,ax=list(axs[0,:]),label='Nominal signal error (%)',shrink=.85,pad=.03)
save(fig,'F08_chronology_controls',['tables/T10_chronology_controls.csv','results/chronology_definition.json'],
     'Synthetic 64-block controls; physical class order and label alignment only, not measured satellite data.')

# F09: negative control must remain visible.
weak=load('T09_weak_heterogeneity_negative_control.csv')
fig,ax=plt.subplots(figsize=(6.5,3.3),layout='constrained')
for j,source in enumerate(['SP','WCP']):
    v=weak[weak.source==source].sort_values('N')
    ax.plot(v.N,v.relative_gain_percent,color=COLORS[j],marker=MARKS[j],label='Single photon' if source=='SP' else 'WCP')
ax.set_xscale('log');ax.axhline(0,color='#555555',lw=.8)
style(ax,r'Emitted signal rounds $N$','Relative gain (%)');ax.legend()
save(fig,'F09_weak_negative_control',['tables/T09_weak_heterogeneity_negative_control.csv'],
     'Weak heterogeneity A=0.005; negative finite-key gain at 1e10 rounds for both source models.')

# F10: receiver physics, no universal security threshold.
fig,ax=plt.subplots(figsize=(6.5,3.5),layout='constrained')
x=np.linspace(0,180,361); V=.97; ed=(1-V)/2
ax.plot(x,100*(ed+V*np.sin(np.deg2rad(x)/2)**2),color=COLORS[0])
for j,m in enumerate([4,8,16]):
    deg=360/m;y=100*(ed+V*np.sin(np.pi/m)**2)
    ax.scatter([deg],[y],color=COLORS[j+1],zorder=4)
    ax.annotate(f'$M_\\phi={m}$: {y:.2f}%',(deg,y),xytext=(7,8),textcoords='offset points',fontsize=9)
ax.set(xlim=(0,180),ylim=(0,103))
style(ax,r'Principal residual phase $|\Delta|$ (degrees)','Receiver QBER (%)')
save(fig,'F10_receiver_qber',['Analytic receiver: V=0.97; e=(1-V cos Delta)/2'],
     'Receiver QBER diagnostic with one-bin phase slips; not a phase-error security estimate.')

# F11: declare the synthetic source of heterogeneity explicitly.
cfg=json.loads((ROOT/'reference/phase8/results/benchmark_config.json').read_text())
fig,axs=plt.subplots(1,2,figsize=(7.2,3.5),layout='constrained')
Ls=np.linspace(0,200,401)
for ax,profile,label in zip(axs,['local','github'],['Primary profile','Alternate profile']):
    pp=cfg['profiles'][profile]
    e0=np.array([float(Fraction(v)) for v in pp['e0']]);k=np.array([float(Fraction(v)) for v in pp['kappa']])
    E=np.clip(e0[:,None]+k[:,None]*Ls,0,.5)
    for m in range(8): ax.plot(Ls,100*E[m],lw=1.0,alpha=.78,color=plt.cm.viridis(m/8))
    ax.plot(Ls,100*E.mean(0),color='#222222',lw=2,label='All-class mean')
    ax.axhline(8,color=COLORS[1],ls='--',lw=1.2,label='Predeclared retention level')
    ax.set(xlim=(0,200),ylim=(0,51),title=label)
    style(ax,'Distance (km)','Nominal signal error (%)' if profile=='local' else None)
    ax.legend(fontsize=8,loc='upper left')
save(fig,'F11_dynamic_profiles',['reference/phase8/results/benchmark_config.json'],
     'Eight stipulated error profiles; mask uses the unclipped error at each link distance.')

# F12: exact equatorial geometry, not proof of apparatus behavior.
fig,axs=plt.subplots(1,2,figsize=(7.2,3.5),layout='constrained')
ax=axs[0];ax.set_aspect('equal');ax.axis('off');ax.set(xlim=(-1.25,1.3),ylim=(-1.2,1.3))
ax.add_patch(Circle((0,0),1,fill=False,color='#B8C2CA'))
for angle,label,color in [(0,r'$|+\rangle$',COLORS[0]),(np.pi/3,r'$|+_\Delta\rangle$',COLORS[1])]:
    end=(np.cos(angle),np.sin(angle));arrowpatch=FancyArrowPatch((0,0),end,arrowstyle='-|>',mutation_scale=13,color=color,lw=2)
    ax.add_patch(arrowpatch);ax.text(end[0]*1.12,end[1]*1.12,label,ha='center',va='center',fontsize=13)
tt=np.linspace(0,np.pi/3,60);ax.plot(.4*np.cos(tt),.4*np.sin(tt),color='#555555')
ax.text(.48,.25,r'$\Delta$',fontsize=14);ax.set_title('Equatorial relative phase')
x=np.linspace(0,np.pi,301);axs[1].plot(x/2,(1-.97)/2+.97*np.sin(x/2)**2,color=COLORS[0])
style(axs[1],r'$d_{\mathrm{FS}}=|\Delta|/2$ (rad)','Receiver QBER')
axs[1].set_title(r'$e=e_d+V\sin^2 d_{\mathrm{FS}}$');axs[1].set(xlim=(0,np.pi/2),ylim=(0,1))
save(fig,'F12_equatorial_geometry',['Analytic single-photon overlap and declared interferometric receiver'],
     'Fubini–Study identity on principal residual phases, V=.97; explanatory geometry only.')

# F13: entropy gain and strong-concavity lower bound use event weights.
def h2(p):
    p=np.asarray(p);return -np.where(p>0,p*np.log2(np.maximum(p,1e-300)),0)-np.where(p<1,(1-p)*np.log2(np.maximum(1-p,1e-300)),0)
aa=np.linspace(0,.8,401)
additional=json.loads((ROOT/'results/additional_config.json').read_text())
c=np.array([float(Fraction(x)) for x in additional['harmonic_cosines']])
ee=.015+aa[:,None]*(1-c)/4
gap=h2(ee.mean(axis=1))-h2(ee).mean(axis=1); lower=2*np.var(ee,axis=1)/np.log(2)
fig,ax=plt.subplots(figsize=(6.5,3.4),layout='constrained')
ax.plot(aa,gap,color=COLORS[0],label='Exact Jensen gap')
ax.plot(aa,lower,color=COLORS[1],ls='--',label=r'$2\,\mathrm{Var}_w(e)/\ln 2$')
style(ax,r'Harmonic amplitude $A$','Bits per retained single-photon event');ax.legend()
save(fig,'F13_jensen_gap',['Analytic h2 identity; e_m=.015+A(1-c_m)/4; c_m from results/additional_config.json; uniform event weights'],
     'Exact entropy-concavity gain and lower bound; excludes finite-size and disclosure costs.')

(OUT/'figure_provenance.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps({'figures':len(manifest),'output':str(OUT),'pdfs':[v['id']+'.pdf' for v in manifest]},indent=2))
