"""Check for missed period modes by disjoint integrations with exact prior volumes."""
from draws import *
from sample import run
import sys
edges=[10.,35.,90.,180.,254.,304.,430.,470.,540.,720.,1000.]
N=len(edges)-1
def fit(i):
    b=i%N;j=2+(i//N)%2;rep=i//(2*N)
    f='period%02d'%b
    preset='segment_%s_%s'%(edges[b],edges[b+1])
    # Only B is conditioned on the interval. In M3 the period of A remains free.
    run('206893',j,341270+i,565+55*rep,'rwalk' if rep==0 else 'rslice',1.-.08*rep,
        preset,None,f,.06,78)
def summarize_bands():
    k='206893';m=Model(k);rows=[];full=[]
    for j in [2,3]:
        samples=[];bins=[]
        for i,(l,r) in enumerate(zip(edges,edges[1:])):
            X,M,w,z,Z,E=load(k,j,['period%02d'%i],minruns=2)
            vol=np.log(r/l)/np.log(100.)
            t=HOSTS[j];a=orbit_values(X,M,t,m.nw,t.index('B'))
            assert np.all((a['p']>=l)&(a['p']<=r))
            if j==3:assert M[:,8].min()<l or M[:,8].max()>r
            samples.append(dict(p=a['p'],m=a['m'],K=a['K'],alpha=a['alpha'],e=a['e'],inside=a['apo']<=a['limit'],lw=np.log(w)+z+np.log(vol)))
            q=dict(hd=k,model=j,lo=l,hi=r,vol=vol,logz=z,z1=Z[0],z2=Z[1],spread=np.ptp(Z),nom_err=np.linalg.norm(E)*.5,
                  n=len(w),ess=ess(w),p50=quant(a['p'],w,.5),m50=quant(a['m'],w,.5),K50=quant(a['K'],w,.5))
            bins.append(q)
        tab={l:np.concatenate([s[l] for s in samples]) for l in samples[0]}
        z=logsumexp(tab['lw']);w=probability(tab['lw'])
        assert np.isclose(sum(r['vol'] for r in bins),1.)
        z1,z2=[logsumexp([v[l]+np.log(v['vol']) for v in bins]) for l in ('z1','z2')]
        np.testing.assert_allclose(z,logsumexp([z1,z2])-np.log(2.))
        for b in bins:
            b.update(prob=b['vol']*np.exp(b['logz']-z),prob1=b['vol']*np.exp(b['z1']-z1),prob2=b['vol']*np.exp(b['z2']-z2))
            rows.append(b)
        summary=dict(hd=k,model=j,z=z,z1=z1,z2=z2,ess=ess(w),inside=w@tab['inside'],p470_540=w@((tab['p']>=470)&(tab['p']<=540)),
                 near277=w@(abs(tab['p']/277.59-1.)<.05))
        for a in ('p','m','K','alpha','e'):
            for lab,v in zip(['16','50','84'],quant(tab[a],w,[.16,.5,.84])):summary[a+lab]=v
        full.append(summary)
    write('bands',rows);write('bands_summary',full)
if __name__=='__main__':
    if sys.argv[1]=='summary':summarize_bands()
    else:fit(int(sys.argv[1]))

