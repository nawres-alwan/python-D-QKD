import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'stix', 'font.size': 9,
                     'axes.titlesize': 10.5, 'axes.labelsize': 9.5, 'legend.fontsize': 7.5, 'pdf.fonttype': 42})
T = json.load(open('matched_reaches.json'))
cfg = [('A: pooled, all', 'A', '#205e97', 'o'), ('B: pooled, selected', 'B', '#ce6a26', 's'),
       ('C: sector, all', 'C', '#27816f', '^'), ('D: sector, selected', 'D', '#7753a2', 'D')]
sc = [('s000', 0.0), ('s025', 0.25), ('s050', 0.5), ('s075', 0.75), ('s100', 1.0)]
grp = [('grp2', 1.3), ('grp4', 1.55)]
fig, axs = plt.subplots(1, 2, figsize=(7.24, 3.3))
for ax, src, title in zip(axs, ('SP', 'WCP'), ('(a) Single photon', '(b) Weak-coherent decoy')):
    for lab, m, col, mk in cfg:
        xs = [x for _, x in sc]
        ys = [T[f'{src}_{f}'][m] for f, _ in sc]
        ax.plot(xs, ys, color=col, lw=1.3, marker=mk, ms=3.6, mfc=col if m in 'AC' else 'white', mew=1.0)
        ax.plot([x for _, x in grp], [T[f'{src}_{f}'][m] for f, _ in grp], color=col, lw=0, marker=mk, ms=3.6,
                mfc=col if m in 'AC' else 'white', mew=1.0)
    ax.axvline(1.15, color='#bbbbbb', lw=0.8, ls=':')
    ax.set_xticks([0, .25, .5, .75, 1, 1.3, 1.55])
    ax.set_xticklabels(['0', '1/4', '1/2', '3/4', '1', 'G2', 'G4'])
    ax.set_xlim(-0.08, 1.67)
    ax.set_xlabel(r'dispersion scale $s$  |  group averages')
    ax.set_title(title, loc='left', fontweight='medium')
    ax.grid(True, color='#efefef', lw=.6)
    ax.set_axisbelow(True)
    ax.spines[['top', 'right']].set_visible(False)
axs[0].set_ylabel('largest sampled positive-key distance (km)')
h = [Line2D([], [], color=c, marker=m, ms=3.6, lw=1.3, mfc=c if k in 'AC' else 'white', label=l) for l, k, c, m in cfg]
axs[1].legend(handles=h, loc='upper left', frameon=True, framealpha=.9, edgecolor='#d6d6d6')
fig.tight_layout()
fig.savefig('fig_matched_sensitivity.pdf')
fig.savefig('fig_matched_sensitivity.png', dpi=200)
print('saved')
