"""Independently verify chronology definitions and exact coefficient mappings.
Standard library only; does not import the generator or its optimization code.
"""
from fractions import Fraction as F
from pathlib import Path
import csv,json,sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'reference/phase8'))
import verify_certificates as v
P=ROOT/'results';D=10**24
config=json.loads((P/'additional_config.json').read_text())
errors=list(map(F,config['static_profile']));pd=F(config['background']);eta=F(config['eta'])
definitions=json.loads((P/'chronology_definition.json').read_text())
definition={(z['schedule'],z['policy']):z for z in definitions}
certs={z['name']:z for z in json.loads((P/'refined_static_certificates.json').read_text())}
budgets={(z['source'],z['N'],z['method'],z['cap']):z for z in json.loads((P/'refined_static_budgets.json').read_text())}
mappings=json.loads((P/'chronology_candidate_mappings.json').read_text())
cfg=config['source_config'];mu,ps,ga,gb,K,sig,pp,az,weights=v.parameters(cfg);ax=ga*gb
assert (eta,pd,ga,gb,K)==(F(17,200),F(1,10**8),F(1,2),F(1,2),10)

def gain(m,e):
    loss=v.point(1-eta) if m is None else v.expneg(m*eta)
    signal=v.sub(v.point(1),loss);bg=v.scale(loss,pd/2)
    return v.add(v.scale(signal,e),bg),v.add(v.scale(signal,1-e),bg),v.scale(loss,1-pd)

for z in definitions:
    labels=[];classes=[]
    for t in range(8):
        for w in range(8):
            cl=w if z['schedule']=='periodic' else t;classes.append(cl)
            label=0 if z['policy']=='pooled' else (t+w)%8 if z['policy']=='balanced_mixed' else cl if z['policy']=='class_aligned' else t
            labels.append(label)
    assert labels==z['cell_labels'] and classes==z['error_classes']
    assert all(classes.count(c)==8 for c in range(8))
    for label in set(labels):
        indexes=[i for i,x in enumerate(labels) if x==label]
        anchor=sum(errors[classes[i]] for i in indexes)/len(indexes)
        assert anchor==F(z['anchors'][str(label)])
    aligned=z['policy']=='class_aligned' or z['policy']=='time_bin' and z['schedule']=='monotone'
    assert z['mapped_method']==('M8' if aligned else 'M1')

groups={}
for z in mappings:
    definition_row=definition[(z['schedule'],z['policy'])]
    cells=[];moments=[];means=[]
    for i,ident in enumerate(z['cell_cert_ids']):
        label=definition_row['cell_labels'][i];error=errors[definition_row['error_classes'][i]]
        anchor=F(definition_row['anchors'][str(label)])
        if z['source']=='SP':
            _,t,be,bo=ident.split(':');be,bo=F(be),F(bo)
            assert F(t)==anchor
            assert be==v.floor_grid(az/ax*(1+v.log2(anchor)[0]),D)
            assert bo==v.floor_grid(az/ax*(1+v.log2(1-anchor)[0]),D)
            cells.append([F(0),be,bo]);moments.append(ax*max(be**2,bo**2))
            g=gain(None,error);means.append(v.scale(v.add(v.scale(g[0],be),v.scale(g[1],bo)),ax))
        else:
            cert=certs[ident];t,keep,lam,k=v.decode(cert);assert t==anchor and cert['config']==cfg
            rows=[[k+l/w for l in row] for row,w in zip(lam,weights)]
            cells.append([k]+[x for row in rows for x in row])
            moments.append((1-sum(weights))*k*k+sum(w*max(x*x for x in row) for w,row in zip(weights,rows)))
            means.append(v.evaluate(k,lam,[gain(m,error) for m in mu]))
    assert len(cells)==64 and z['N']%64==0
    span=max(max(x) for x in cells)-min(min(x) for x in cells)
    var=min(span**2/4,max(moments));mean=v.scale(v.isum(means),F(1,64))
    b=budgets[(z['source'],z['N'],z['mapped_method'],z['cap'])]
    assert (span,var,mean[0],mean[1])==tuple(F(b[x]) for x in ('range','var','hon_lo','hon_hi'))
    assert z['raw']==b['raw'] and z['ell']==b['ell'] and z['J']==b['J']==(4 if z['source']=='SP' else 24)
    # Same class histogram, same source and same N imply precisely the same
    # honest keep/error probabilities used by the verified common EC cap.
    assert all(definition_row['error_classes'].count(c)==8 for c in range(8))
    key=z['schedule'],z['policy'],z['source'],z['N'];groups.setdefault(key,[]).append(b)
selected=list(csv.DictReader((P/'chronology_selected.csv').open()))
for r in selected:
    N=int(r['N']);b=max(groups[(r['schedule'],r['policy'],r['source'],N)],key=lambda z:F(z['raw']))
    assert int(r['secure_key_bits'])==b['ell'] and r['cap']==b['cap'] and r['alpha']==b['alpha']
    assert int(r['EC_bits'])==b['ec'] and r['rate_bits_per_emitted_round']==v.dec(F(b['ell'],N),15)
    assert int(r['rounds_per_block'])*64==N
result={'status':'PASS','schedule_policy_definitions':len(definitions),'candidate_mappings':len(mappings),
        'selected_rows':len(selected),'solver_used':False,
        'scope':'Synthetic contiguous-block public-label comparison; coefficient-level equivalence to independently certified pooled/static8 models. No measured PSB chronology.'}
(P/'chronology_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
