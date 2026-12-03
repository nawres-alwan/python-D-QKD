"""Tables (CSV) and figures (PNG and PDF) from the exploratory device-error models.

Reads the timing results written by run_timing.py (output/timing_r*_*.json), recomputes the gain-error scan and
the four combined scenarios of run_scan.py with the same calls, and writes

    output/tables/timing_reach.csv        reach in km of analyses A, B, C, D per timing case
    output/tables/timing_keys.csv         integer key lengths at 0, 10, ..., 200 km per timing case
    output/tables/gain_error_scan.csv     sector error profile and keys at 20 km versus differential gain error
    output/tables/combined_scenarios.csv  four assumed scenarios, both phase conventions
    output/figures/fig_timing_keys.{png,pdf}
    output/figures/fig_gain_error_scan.{png,pdf}

All error magnitudes are assumed (see README.md); nothing here is a measurement or a manuscript result.
Run run_timing.py first (python run_timing.py R SRC for R in 0.5 1 2 4 8 with SP and R in 2 8 with WCP).
"""
import csv
import glob
import json
import math
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import devmodel as d

OUT = os.path.join(d.HERE, 'output')
TAB = os.path.join(OUT, 'tables')
FIG = os.path.join(OUT, 'figures')
os.makedirs(TAB, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

# ------------------------------------------------------------------ style (validated categorical slots 1-3, light surface)
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID, BASE = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
plt.rcParams.update({
    'figure.facecolor': '#ffffff', 'axes.facecolor': '#ffffff', 'savefig.facecolor': '#ffffff',
    'font.size': 9, 'text.color': INK, 'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
    'axes.edgecolor': BASE, 'axes.linewidth': 1.0, 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.8, 'axes.axisbelow': True,
    'legend.frameon': False, 'legend.fontsize': 9, 'axes.titlesize': 10, 'axes.titlecolor': INK,
})


def save(fig, name):
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(FIG, '%s.%s' % (name, ext)), dpi=200, bbox_inches='tight')
    plt.close(fig)


# ------------------------------------------------------------------ timing tables
LABELS = {  # case name in the json -> (label used in the schedule model, label type)
    'sector_sched': ('reference schedule', 'sector label'),
    'sector_iid': ('independent uniform labels', 'sector label'),
    'class_sched': ('reference schedule', 'step-class label'),
    'class_iid': ('independent uniform labels', 'step-class label'),
}
files = sorted(glob.glob(os.path.join(OUT, 'timing_r*_*.json')),
               key=lambda f: (os.path.basename(f).split('_')[2], float(os.path.basename(f).split('_')[1][1:])))
timing = [json.load(open(f)) for f in files]
assert timing, 'run run_timing.py first'

with open(os.path.join(TAB, 'timing_reach.csv'), 'w', newline='') as fh, \
        open(os.path.join(TAB, 'timing_keys.csv'), 'w', newline='') as fk:
    wr = csv.writer(fh); wk = csv.writer(fk)
    wr.writerow(['drift_ps_per_km', 'source', 'label_type', 'label_statistics', 'reach_A_km', 'reach_B_km', 'reach_C_km', 'reach_D_km'])
    wk.writerow(['drift_ps_per_km', 'source', 'label_type', 'label_statistics', 'distance_km', 'key_A', 'key_B', 'key_C', 'key_D'])
    for t in timing:
        for case, (stat, typ) in LABELS.items():
            wr.writerow([t['r'], t['src'], typ, stat] + [t[case]['reach'][m] for m in 'ABCD'])
            for L in sorted(int(x) for x in t[case]['keys']):
                k = t[case]['keys'][str(L)]
                wk.writerow([t['r'], t['src'], typ, stat, L] + [k[m] for m in 'ABCD'])

# ------------------------------------------------------------------ gain-error scan and combined scenarios (as in run_scan.py)
trans = json.load(open(os.path.join(d.REPO, 'psb_schedule', 'reference_schedule_L50000_N2000.json')))['transition_counts']


def rel(k, x):
    return (k[x] - k['A']) / k['A'] if k['A'] else None


scan = []
for mode in ('centered', 'unwrapped'):
    for eps in (0.001, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50):
        e = d.profile(eps=eps, mode=mode); s = d.stats(e); k, _ = d.keys(e, 20)
        scan.append(dict(mode=mode, eps=eps, std=s['std'], emax=s['emax'], retained=s['retained'], jensen=s['jensen_bits'], k=k))
with open(os.path.join(TAB, 'gain_error_scan.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['phase_convention', 'gain_error', 'std_e_m', 'max_e_m', 'retained_sectors', 'jensen_bits', 'key_A_20km', 'key_B_20km', 'key_C_20km', 'key_D_20km', 'rel_gain_C_over_A'])
    for r in scan:
        g = rel(r['k'], 'C')
        w.writerow([r['mode'], r['eps'], '%.6f' % r['std'], '%.6f' % r['emax'], r['retained'], '%.4e' % r['jensen']] +
                   [r['k'][m] for m in 'ABCD'] + ['' if g is None else '%.6f' % g])

SC = {  # same assumed magnitudes as run_scan.py
    'good lab': dict(eps=0.01, c3=0.01, sig=0.001, rho=0.01),
    'mediocre': dict(eps=0.03, c3=0.03, sig=0.005, rho=0.03),
    'poor': dict(eps=0.05, c3=0.05, sig=0.01, rho=0.05),
    'very poor': dict(eps=0.10, c3=0.10, sig=0.03, rho=0.10),
}
with open(os.path.join(TAB, 'combined_scenarios.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['phase_convention', 'scenario', 'gain_error', 'cubic_nonlinearity_rad', 'amplitude_noise', 'intersymbol_residue'] +
               ['e_sector_%d_percent' % m for m in range(8)] +
               ['std_e_m', 'max_e_m', 'key_A_20km', 'key_C_20km', 'rel_gain_C_over_A_20km', 'reach_A_km', 'reach_B_km', 'reach_C_km', 'reach_D_km'])
    for mode in ('centered', 'unwrapped'):
        for name, p in SC.items():
            e = d.profile(mode=mode, trans=trans, **p); s = d.stats(e); k, _ = d.keys(e, 20); r = d.reach(e)
            g = rel(k, 'C')
            w.writerow([mode, name, p['eps'], p['c3'], p['sig'], p['rho']] + ['%.4f' % (100 * x) for x in e] +
                       ['%.6f' % s['std'], '%.6f' % s['emax'], k['A'], k['C'], '' if g is None else '%.6f' % g] + [r[m] for m in 'ABCD'])

# ------------------------------------------------------------------ figure 1: key length versus distance, timing model
SERIES = [('A', 'A  pooled, all sectors', BLUE, '-', 3.0, 'o'),
          ('C', 'C  sector-conditioned, all sectors', ORANGE, (0, (5, 2)), 2.0, 's'),
          ('D', 'D  sector-conditioned, selected sectors', AQUA, (0, (1, 1.5)), 2.2, '^')]
PANELS = [('SP', 2.0), ('SP', 8.0)]
fig, axes = plt.subplots(2, 2, figsize=(7.4, 6.0), sharex=True, sharey=True)
by = {(t['src'], float(t['r'])): t for t in timing}
for i, (src, r) in enumerate(PANELS):
    t = by[(src, r)]
    for j, case in enumerate(('sector_sched', 'class_sched')):
        ax = axes[i][j]
        Ls = sorted(int(x) for x in t[case]['keys'])
        for m, lab, col, ls, lw, mk in SERIES:
            xs = [L for L in Ls if t[case]['keys'][str(L)][m] > 0]
            ys = [t[case]['keys'][str(L)][m] for L in xs]
            ax.plot(xs, ys, color=col, linestyle=ls, linewidth=lw, marker=mk, markersize=6, markevery=4,
                    markeredgecolor='#ffffff', markeredgewidth=1.2, label=lab, solid_capstyle='butt')
        ax.set_yscale('log'); ax.set_xlim(0, 160); ax.set_ylim(1e5, 4e11); ax.set_xticks([0, 40, 80, 120, 160])
        rc = t[case]['reach']
        ax.set_title('%s label, %g ps/km drift' % ('Sector' if j == 0 else 'Step-class', r), loc='left', fontsize=9.5, fontweight='bold')
        ax.text(0.97, 0.96, 'reach A / C / D\n%d / %d / %d km' % (rc['A'], rc['C'], rc['D']), transform=ax.transAxes,
                ha='right', va='top', fontsize=8.5, color=INK, linespacing=1.4)
        if j == 0: ax.set_ylabel('key length (bits, N = 10$^{12}$)')
        if i == 1: ax.set_xlabel('distance (km)')
h, l = axes[0][0].get_legend_handles_labels()
fig.legend(h, l, loc='upper center', ncol=1, bbox_to_anchor=(0.5, 0.0), handlelength=3.2)
fig.suptitle('Key length versus distance for assumed timing drift (single-photon source)', x=0.01, ha='left', fontsize=10.5, fontweight='bold', y=1.0)
fig.tight_layout(rect=(0, 0, 1, 0.98), w_pad=2.5)
save(fig, 'fig_timing_keys')

# ------------------------------------------------------------------ figure 2: gain-error scan
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.5))
MODES = [('centered', 'phase in (-π, π]', BLUE, 'o', '-'), ('unwrapped', 'phase in [0, 2π)', ORANGE, 's', (0, (5, 2)))]
top = 26.0
for mode, lab, col, mk, ls in MODES:
    rows = [r for r in scan if r['mode'] == mode]
    xs = [100 * r['eps'] for r in rows if r['k']['A'] > 0]
    ys = [100 * rel(r['k'], 'C') for r in rows if r['k']['A'] > 0]
    a1.plot(xs, ys, color=col, linestyle=ls, linewidth=2, marker=mk, markersize=6, markeredgecolor='#ffffff', markeredgewidth=1.2, label=lab)
    # A has no key but C does: relative gain undefined, shown on the top edge
    ux = [100 * r['eps'] for r in rows if r['k']['A'] == 0 and r['k']['C'] > 0]
    a1.plot(ux, [top] * len(ux), linestyle='none', marker='^', markersize=7, color=col, markeredgecolor='#ffffff', markeredgewidth=1.0)
    a2.plot([100 * r['eps'] for r in rows], [r['retained'] for r in rows], color=col, linestyle=ls, linewidth=2,
            marker=mk, markersize=6, markeredgecolor='#ffffff', markeredgewidth=1.2, label=lab)
a1.axhline(17.2, color=INK2, linewidth=1.0, linestyle=(0, (2, 2)))
a1.text(0.12, 17.7, 'primary synthetic profile\nof the manuscript: +17.2%', fontsize=8, color=INK2, va='bottom', linespacing=1.3)
a1.text(0.12, top, '▲  A = 0 (no pooled key), C > 0', fontsize=8, color=INK2, ha='left', va='center')
a1.set_xscale('log'); a1.set_xlim(0.1, 100); a1.set_ylim(0, top + 1.5)
a1.set_xlabel('differential gain error (%)'); a1.set_ylabel('key gain of C over A at 20 km (%)')
a1.set_title('Sector-conditioned gain', loc='left', fontsize=9.5, fontweight='bold')
a2.set_xscale('log'); a2.set_xlim(0.1, 100); a2.set_ylim(0, 8.6); a2.set_yticks(range(0, 9))
a2.set_xlabel('differential gain error (%)'); a2.set_ylabel('sectors with e$_m$ ≤ 8% (of 8)')
a2.set_title('Retained sectors', loc='left', fontsize=9.5, fontweight='bold')
a1.legend(loc='center left', bbox_to_anchor=(0.0, 0.36))
fig.suptitle('Assumed differential modulator gain error, single-photon source, V = 0.97', x=0.01, ha='left', fontsize=10.5, fontweight='bold', y=1.02)
fig.tight_layout()
save(fig, 'fig_gain_error_scan')
print('wrote', TAB, FIG)
