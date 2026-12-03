import json, os, devmodel as d
trans=json.load(open(os.path.join(d.REPO,'psb_schedule','reference_schedule_L50000_N2000.json')))['transition_counts']
SC={'good lab':dict(eps=0.01,c3=0.01,sig=0.001,rho=0.01),'mediocre':dict(eps=0.03,c3=0.03,sig=0.005,rho=0.03),'poor':dict(eps=0.05,c3=0.05,sig=0.01,rho=0.05),'very poor':dict(eps=0.10,c3=0.10,sig=0.03,rho=0.10)}
print('decoy-state source (WCP), N=1e12, L=10 km: keys A / C / D and (C-A)/A, (D-A)/A')
for mode in ('centered','unwrapped'):
    for name,p in SC.items():
        e=d.profile(mode=mode,trans=trans,**p); k,_=d.keys(e,10,src='WCP')
        f=lambda x:('%+.3f%%'%(100*(x-k['A'])/k['A'])) if k['A'] else 'A=0'
        print('  %-9s %-10s A=%d  C=%s  D=%s'%(mode,name,k['A'],f(k['C']),f(k['D'])))
print('block-length dependence, SP, L=20 km, unwrapped, "poor" and "very poor":')
for N in (10**8,10**10,10**12):
    for name in ('poor','very poor'):
        e=d.profile(mode='unwrapped',trans=trans,**SC[name]); k,_=d.keys(e,20,N=N)
        f=lambda x:('%+.2f%%'%(100*(x-k['A'])/k['A'])) if k['A'] else ('A=0, key>0' if x else 'all 0')
        print('  N=%.0e %-9s A=%d  C:%s  D:%s'%(N,name,k['A'],f(k['C']),f(k['D'])))
