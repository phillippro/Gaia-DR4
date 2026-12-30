"""Offset-free diagnostics of matched 23-date CD velocity fits.

Use only *simulated* data at the six new epochs. Split the scrambled
Sobol sample BEFORE forming the projection. Estimate power by averaging
the exact one-dimensional Gaussian measurement distribution over the
other half. These are local design sensitivities, not posterior odds.
"""
from robust_summary import *
from itertools import combinations
from scipy.special import ndtr
from scipy.optimize import brentq
import numpy as np
base='spectral/profiles/mutual/fits/'
names=['single','pro-CC','retro-CC','retro-EC','retro-EE']
def draws():
    data=stack(base+'local_*_1000_*.csv')
    samples={}
    for i,g in group(data,'key').items():
        k=i[0]
        a=[x for x in g if x['scale']=='1.0']
        assert len(a)==256 and set(int(x['ix']) for x in a)==set(range(256))
        use=[r for r in a if r.get('fit')=='1' and (k=='single' or r.get('both')=='1')]
        V=np.array([[float(r['V%d'%j]) for j in range(6)] for r in use])
        assert np.max(abs(V.sum(1)))<.00001
        train=np.array([int(r['ix'])<128 for r in use])
        samples[k]=(V[train],V[~train])
    return samples
def test():
    dates=sorted({x['day'] for x in read(base+'velocities.csv') if x['forecast']=='1'})
    assert len(dates)==6
    v=draws()
    out=[];pairs=[]
    for a,b in combinations(names,2):
        for s in (30.,50.,75.,100.):
            for split in [0,1]:
                X,Y=v[a][split],v[b][split]
                x,y=v[a][1-split],v[b][1-split]
                diff=Y.mean(0)-X.mean(0)
                A=(np.cov(X.T)+np.cov(Y.T))*.5+s*s*np.eye(6)
                w=np.linalg.solve(A,diff)
                w-=w.mean()
                w/=np.linalg.norm(w)
                base0=dict(first=a,second=b,error=s,split=split,n_ref=len(X),n_alt=len(Y),
                      n_ref_validate=len(x),n_alt_validate=len(y))
                def assess(w):
                    assert abs(w.sum())<1.e-9 and abs(w@w-1.)<1.e-9 and diff@w>=0.
                    z=X@w
                    level=brentq(lambda t:np.mean(ndtr((z-t)/s))-.05,z.min()-10.*s,z.max()+10.*s)
                    def power(q):return np.mean(ndtr((q@w-level)/s))
                    assert abs(power(X)-.05)<1.e-9
                    return dict(**base0,threshold=level,training=power(Y),false_positive=power(x),
                          power=power(y),pred_a=(x@w).mean(),pred_b=(y@w).mean(),
                          training_difference=diff@w,training_score=diff@w/np.sqrt(w@A@w),
                          **{d:z for d,z in zip(dates,w)})
                out.append(assess(w))
                # Date pair chosen with training data only.
                trials=[]
                for i,j in combinations(range(6),2):
                    u=np.zeros(6);u[i]=-1.;u[j]=1.
                    u/=np.sqrt(2.)
                    trials.append(dict(start=dates[i],end=dates[j],**assess(u if u@diff>=0. else -u)))
                best=max(trials,key=lambda r:r['training_score'])
                for r in trials:
                    r['selected']=int(r is best);pairs.append(r)
    summary('cd_design_local',out)
    summary('cd_design_twodates',pairs)
def extended():
    a=stack(base+'nearby_*.csv')
    if len(a)<128:return
    rows=[]
    assert len(a)==128
    for k in names[1:]:
        q=[r for r in a if r['key']==k]
        for i in range(16):
            u,h=sorted([r for r in q if int(r['idx'])==i],key=lambda r:abs(int(r['node_change'])))
            for f in ['ix','P','K','Pin','Kin','chi_base']:assert u[f]==h[f]
            assert int(u['node_change'])==0 and abs(int(h['node_change']))==10
        for val in [0,10]:
            z=[r for r in q if abs(int(r['node_change']))==val]
            def num(*fields):return sum(all(r[k]=='1' for k in fields) for r in z)
            g=[r for r in z if r['close']=='1' and r['retain']=='1']
            d=dict(key=k,delta=val,n=len(z),close=num('close'),old=num('old_both'),
                retained=num('retain'),retained_close=num('retain','close'),retained_close_clean=num('retain','clean','close'),
                time_yr=z[0]['years'],max_energy=max(floats(z,'ahead_energy')+floats(z,'behind_energy')))
            if g:
                w=min(g,key=lambda r:float(r['chi']))
                d.update({'example_'+f:w[f] for f in ('ix','P','K','Pin','Kin','chi','node_change','clean')})
            rows.append(d)
    summary('cd_nearby',rows)
    summary('cd_nearby_trials',a)
if __name__=='__main__':
    test()
    extended()

