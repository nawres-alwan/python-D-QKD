"""Export exact-record-derived publication tables and concise numerical findings."""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal,localcontext
import csv,json,hashlib
ROOT=Path(__file__).resolve().parent;R=ROOT/'results';T=ROOT/'tables';T.mkdir(exist_ok=True)
P8=ROOT/'reference/phase8/results';P9=ROOT/'reference/phase9/results'
def read(p):return list(csv.DictReader(p.open()))
def write(name,rows):
    with (T/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def dec(x,n=18):
    with localcontext() as c:
        c.prec=80
        z=Decimal(x.numerator)/Decimal(x.denominator)
        return format(z,f'.{n}f')
def comparison(a,b,N):
    a,b,N=int(a),int(b),int(N)
    return {'pooled_key_bits':a,'sector_key_bits':b,'extra_key_bits':b-a,
            'pooled_rate':dec(F(a,N)),'sector_rate':dec(F(b,N)),
            'rate_difference':dec(F(b-a,N)),
            'relative_gain_percent_exact':str(F(100*(b-a),a)) if a else 'NA',
            'relative_gain_percent':dec(F(100*(b-a),a)) if a else 'NA'}
grid=read(P8/'finite_key_grid.csv');h=read(R/'harmonic_selected.csv');cross=read(R/'refined_static_selected.csv')
chron=read(R/'chronology_selected.csv');reach=read(P8/'sampled_reaches.csv');effects=read(P8/'selection_conditioning.csv')
matched=read(P9/'Table_1_SinglePhoton_Security.csv')+read(P9/'Table_2_DecoyState_Security.csv')
parameters=[
('Fibre attenuation','1/5','dB/km','Reference model'),('Detector efficiency','17/20','dimensionless','Effective trusted receiver'),
('Effective background','1/100000000','per lost round','Total effective background; not a detector calibration'),
('Alice Z probability','1/2','probability','Primary design'),('Bob Z probability','1/2','probability','Primary design'),
('WCP intensities','3/5;1/10;1/1000','mean photons','Signal;weak decoy;near vacuum'),
('Intensity probabilities','4/5;1/10;1/10','probability','Fresh independent intensity label'),
('Photon cutoff','10','photon number','Tail retained with normalized relaxed outcomes'),
('Secrecy epsilon','1/250000000','probability','4e-9 weighted accepted-branch criterion'),
('Correctness epsilon','1/250000000','probability','4e-9'),('Reference total epsilon','1/125000000','probability','8e-9; ideal authentication'),
('Honest acceptance failure','1/2000','probability','Independent honest rounds only'),
('Honest keep-bound failure','1/10000','probability','Completeness only'),('Honest error-bound failure','1/10000','probability','Completeness only'),
('Honest hash-decoder failure','1/10000','probability','Theoretical decoder'),('Total honest abort bound','1/1250','probability','8e-4 for positive predeclared length'),
('Physical error classes','8','classes','Fixed underlying source/channel profile'),('Analysis groups','1;2;4;8','groups','Common emitted-round normalization'),
('Static reference distance','50','km','Effective eta=17/200'),('Static nominal errors','.005;.010;.015;.022;.032;.045;.060;.080','probability','Equal class populations'),
('Dynamic retention rule','unclipped e0_m+kappa_m L <= 0.08','predeclared','Same selection mask for pooled-selected and sector-selected'),
('Rényi orders','37 fixed rational candidates','count','Chosen before protocol data'),('Reference reconciliation','universal hash and exhaustive Hamming-ball decoder','construction','Not a practical LDPC implementation')]
write('T01_reference_parameters.csv',[{'parameter':a,'value':b,'unit':c,'scope':d} for a,b,c,d in parameters])
write('T02_sampled_dynamic_endpoints.csv',reach)
dynamic50=[x for x in effects if int(x['distance_km'])==50]
write('T03_dynamic_selection_conditioning.csv',dynamic50)
static=[x for x in grid if x['scenario']=='static' and int(x['N'])==10**12]
write('T04_static_partition_comparison.csv',static)
cx=[]
for source in ['SP','WCP']:
    by={(int(x['N']),int(x['M'])):x for x in cross if x['source']==source}
    ns=sorted({n for n,m in by})
    for m in [2,4,8]:
        positive=[n for n in ns if int(by[n,m]['secure_key_bits'])>int(by[n,1]['secure_key_bits'])]
        first=positive[0] if positive else None;prev=ns[ns.index(first)-1] if first and ns.index(first)>0 else None
        cx.append({'source':source,'M':m,'last_tested_nonpositive_gain_N':prev or 'NA','first_tested_positive_gain_N':first or 'NA',
                   'gain_bits_at_first':int(by[first,m]['secure_key_bits'])-int(by[first,1]['secure_key_bits']) if first else 'NA',
                   'scope':'Sampled sign crossing of sector-minus-pooled integer key; no continuous threshold'})
write('T05_sampled_finite_size_crossovers.csv',cx)
write('T06_matched_comparison.csv',[x for x in matched if x['profile']=='static'])
write('T07_homogeneous_controls.csv',[x for x in matched if x['profile']=='homogeneous'])
write('T08_harmonic_scan.csv',h)
weak=[]
for source in ['SP','WCP']:
    for N in (10**10,10**12,10**14):
        chosen={int(x['M']):x for x in h if x['source']==source and int(x['N'])==N and x['scenario']=='harmonic_A=1/200'}
        weak.append({'source':source,'N':N,'amplitude':'1/200',**comparison(chosen[1]['secure_key_bits'],chosen[8]['secure_key_bits'],N)})
write('T09_weak_heterogeneity_negative_control.csv',weak)
write('T10_chronology_controls.csv',chron)
robust=[x for x in grid if x['source']=='WCP' and int(x['N'])==10**12 and (x['scenario']=='static' or x['scenario'].startswith('robust_'))]
write('T11_characterized_intensity_sensitivity.csv',robust)
write('T12_basis_sensitivity.csv',[x for x in grid if x['scenario'] in ('static','static_biased') and int(x['N'])==10**12])
write('T13_cutoff_sensitivity.csv',[x for x in grid if x['source']=='WCP' and x['scenario'] in ('static','cutoff_6','cutoff_14') and int(x['N'])==10**12])
summary={'date':'2026-11-28','scope':'Declared ideal sequential reference only; all rates per emitted round.',
         'dynamic_50km':dynamic50,'sampled_dynamic_endpoints':reach,'refined_sampled_crossovers':cx,
         'weak_heterogeneity':weak,'static_N1e12':static,
         'matched_N1e12':[x for x in matched if x['profile']=='static' and int(x['N'])==10**12],
         'chronology_N1e12':[x for x in chron if int(x['N'])==10**12],
         'robustness_N1e12':robust,
         'important_distinction':'Phase8-derived scans use Hoeffding/common caps. Matched Phase9 uses different acceptance/candidate/gauge conventions; never mix their rates.'}
(R/'manuscript_findings.json').write_text(json.dumps(summary,indent=2)+'\n')
provenance={
 'T01_reference_parameters.csv':['reference/phase8/results/benchmark_config.json','reference/phase8/phase6_finite_key.py'],
 'T02_sampled_dynamic_endpoints.csv':['reference/phase8/results/exact_budgets.json','reference/phase8/results/sampled_reaches.csv'],
 'T03_dynamic_selection_conditioning.csv':['reference/phase8/results/exact_budgets.json','reference/phase8/results/selection_conditioning.csv'],
 'T04_static_partition_comparison.csv':['reference/phase8/results/exact_budgets.json','reference/phase8/results/finite_key_grid.csv'],
 'T05_sampled_finite_size_crossovers.csv':['results/refined_static_budgets.json','results/refined_static_selected.csv'],
 'T06_matched_comparison.csv':['reference/phase9/results/exact_records.json'],
 'T07_homogeneous_controls.csv':['reference/phase9/results/exact_records.json'],
 'T08_harmonic_scan.csv':['results/harmonic_budgets.json','results/harmonic_certificates.json','results/additional_config.json'],
 'T09_weak_heterogeneity_negative_control.csv':['results/harmonic_budgets.json','results/additional_config.json'],
 'T10_chronology_controls.csv':['results/chronology_definition.json','results/chronology_candidate_mappings.json','results/refined_static_budgets.json'],
 'T11_characterized_intensity_sensitivity.csv':['reference/phase8/results/exact_budgets.json'],
 'T12_basis_sensitivity.csv':['reference/phase8/results/exact_budgets.json'],
 'T13_cutoff_sensitivity.csv':['reference/phase8/results/exact_budgets.json']}
(R/'publication_table_provenance.json').write_text(json.dumps({name:{'table_sha256':hashlib.sha256((T/name).read_bytes()).hexdigest(),'input_files':paths,'exporter':'export_publication_data.py'} for name,paths in provenance.items()},indent=2)+'\n')
print('Exported',len(provenance),'publication data tables.')
print('Weak heterogeneity:',json.dumps(weak,indent=2))
print('Crossovers:',json.dumps(cx,indent=2))
