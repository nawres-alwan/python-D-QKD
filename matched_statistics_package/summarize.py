import csv, glob, json
from pathlib import Path
R = Path('results')
fams = ['s000', 's025', 's050', 's075', 's100', 'grp2', 'grp4']
tab = {}
Aval = {}
for src in ('SP', 'WCP'):
    for f in fams:
        rows = list(csv.DictReader((R / f'matched_{f}_{src}.csv').open()))
        reach = {}
        for m in 'ABCD':
            pos = [int(r['L_km']) for r in rows if int(r[m]) > 0]
            reach[m] = max(pos) if pos else None
        tab[(src, f)] = reach
        for r in rows:
            Aval.setdefault((src, int(r['L_km'])), set()).add(int(r['A']))
# A must be identical across families at every common distance
bad = [(k, v) for k, v in Aval.items() if len(v) > 1]
print('A varies across families at', len(bad), 'distance points:', bad[:5])
print('family  | ' + ' | '.join(f'{src} A/B/C/D' for src in ('SP', 'WCP')))
for f in fams:
    print(f.ljust(9), ' | '.join('/'.join(str(tab[(src, f)][m]) for m in 'ABCD') for src in ('SP', 'WCP')))
json.dump({f'{k[0]}_{k[1]}': v for k, v in tab.items()}, open('matched_reaches.json', 'w'), indent=1)
