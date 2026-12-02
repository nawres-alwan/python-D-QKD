"""Attach every displayed selection to its exact budget and score certificates.

This builds a provenance index; mathematical verification is performed by the
separate solver-independent verifiers. It does not generate new key bounds.
"""
from pathlib import Path
from fractions import Fraction as F
import csv,hashlib,json
ROOT=Path(__file__).resolve().parent
def readcsv(path):
    return list(csv.DictReader((ROOT/path).open()))
def rid(kind,record):
    payload=json.dumps(record,sort_keys=True,separators=(',',':')).encode()
    return kind+':'+hashlib.sha256(payload).hexdigest()[:24]
entries=[]
sets=[('reference_phase8','reference/phase8/results/finite_key_grid.csv','reference/phase8/results/exact_budgets.json','reference/phase8/results/decoy_certificates.json'),
      ('harmonic','results/harmonic_selected.csv','results/harmonic_budgets.json','results/harmonic_certificates.json'),
      ('refined_static','results/refined_static_selected.csv','results/refined_static_budgets.json','results/refined_static_certificates.json')]
for kind,selected,budfile,certfile in sets:
    budgets=json.loads((ROOT/budfile).read_text());by={}
    for i,z in enumerate(budgets):
        key=(z['scenario'],z['source'],z['L_km'],z['N'],1-F(z['pX_A']),z['method'])
        by.setdefault(key,[]).append((i,z))
    for row_index,row in enumerate(readcsv(selected),start=1):
        key=(row['scenario'],row['source'],int(row['distance_km']),int(row['N']),F(row['pZ']),row['configuration'])
        i,z=max(by[key],key=lambda pair:F(pair[1]['raw']))
        assert z['ell']==int(row['secure_key_bits']) and F(z['cap'])==F(row['cap'])
        entries.append({'id':rid(kind,z),'dataset':kind,'selection_file':selected,'data_row_1based':row_index,
                        'budget_file':budfile,'budget_json_pointer':'/'+str(i),'certificate_file':certfile,
                        'certificate_ids':z['cert_ids'],'scenario':z['scenario'],'source':z['source'],
                        'distance_km':z['L_km'],'N':z['N'],'M':z['M'],'configuration':z['method'],
                        'cap':z['cap'],'alpha':z['alpha'],'key_bits':z['ell']})

budfile='reference/phase9/results/exact_records.json';obj=json.loads((ROOT/budfile).read_text());by={}
for i,z in enumerate(obj['all_budgets']):
    key=(z['profile'],z['source'],z['N'],z['M'],z['cap'],z['gauge'],z['alpha'])
    assert key not in by;by[key]=(i,z)
for selected in ('reference/phase9/results/Table_1_SinglePhoton_Security.csv','reference/phase9/results/Table_2_DecoyState_Security.csv'):
    for row_index,row in enumerate(readcsv(selected),start=1):
        for role in ('pooled','sector'):
            key=(row['profile'],row['source'],int(row['N']),int(row[role+'_M']),row[role+'_cap'],row[role+'_gauge'],row[role+'_alpha'])
            i,z=by[key];assert z['ell']==int(row[role+'_key_bits'])
            entries.append({'id':rid('matched_'+role,z),'dataset':'reference_phase9','selection_file':selected,
                            'data_row_1based':row_index,'role':role,'budget_file':budfile,
                            'budget_json_pointer':'/all_budgets/'+str(i),'certificate_file':budfile,
                            'certificate_container':'/certificates','certificate_ids':z['cert_ids'],
                            'profile':z['profile'],'source':z['source'],'distance_km':50,'N':z['N'],'M':z['M'],
                            'cap':z['cap'],'gauge':z['gauge'],'alpha':z['alpha'],'key_bits':z['ell']})

static={}
for x in entries:
    if x['dataset']=='refined_static':static[x['source'],x['N'],x['configuration']]=x
mapsfile='results/chronology_candidate_mappings.json';maps=json.loads((ROOT/mapsfile).read_text())
mapsby={(x['schedule'],x['policy'],x['source'],x['N'],x['cap']):(i,x) for i,x in enumerate(maps)}
for row_index,row in enumerate(readcsv('results/chronology_selected.csv'),start=1):
    i,m=mapsby[row['schedule'],row['policy'],row['source'],int(row['N']),row['cap']]
    x=static[row['source'],int(row['N']),row['mapped_method']]
    assert x['key_bits']==int(row['secure_key_bits'])==m['ell']
    entries.append({'id':rid('chronology',m),'dataset':'chronology','selection_file':'results/chronology_selected.csv',
                    'data_row_1based':row_index,'schedule':row['schedule'],'policy':row['policy'],
                    'source':row['source'],'distance_km':50,'N':int(row['N']),'blocks':64,
                    'equivalent_static_selection_id':x['id'],'mapped_M':x['M'],
                    'mapping_file':mapsfile,'mapping_json_pointer':'/'+str(i),
                    'budget_file':x['budget_file'],'budget_json_pointer':x['budget_json_pointer'],
                    'certificate_file':x['certificate_file'],'certificate_ids':m['cell_cert_ids'],
                    'cap':row['cap'],'alpha':row['alpha'],'key_bits':int(row['secure_key_bits'])})

out={'scope':'Exact record provenance; each matched table row has both a pooled and a sector budget.',
     'entries':entries,'index_entries':len(entries),'distinct_ids':len({e['id'] for e in entries})}
(ROOT/'results/selected_record_index.json').write_text(json.dumps(out,indent=2)+'\n')
print('Selected-record provenance entries:',len(entries))
