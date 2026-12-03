import devmodel as d, math
tC=(31066017538-26511483947)/26511483947; tD=(41413189480-26511483947)/26511483947
print('paper primary profile at 20 km, SP, N=1e12: C vs A = +%.1f%%, D vs A = +%.1f%%'%(100*tC,100*tD))
def metric(eps,mode,which,L=20):
    e=d.profile(eps=eps,mode=mode); k,_=d.keys(e,L); a=k['A']; x=k[which]
    return (math.inf if x>0 else 0.0) if a==0 else (x-a)/a
for mode in ('centered','unwrapped'):
    for which,targets in (('C',(0.001,0.01,tC)),('D',(0.01,0.10,tD))):
        out=[]
        for th in targets:
            hit=None
            for i in range(1,1001):
                eps=i/1000
                if metric(eps,mode,which)>=th: hit=eps; break
            out.append('%s>=+%.1f%%: eps=%s'%(which+'/A',100*th,'%.1f%%'%(100*hit) if hit else 'never<=100%'))
        print('%-9s '%mode+' | '.join(out))
