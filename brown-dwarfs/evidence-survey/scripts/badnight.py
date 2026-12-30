"""Validate a latent extra-noise night in each instrument by literal matrix updates.

A proper Gaussian with a chosen width is integrated on either no night (p=1/2)
or any one night in the series (p=1/2 total). A separate event is permitted
in each independent ground spectrograph and configuration. Gaia retains
its original likelihood. No selected outlier or orbital phase enters this law.
"""
from season137 import *
from influence137 import base_loglike
lib.bad_probs.argtypes=[ptr,ptr,ptr,ptr,ptr];lib.bad_probs.restype=dbl
def query(m,z,s):
    x=np.ascontiguousarray(z,dtype=float);s=np.ascontiguousarray(s,dtype=float)
    a=np.zeros((m.nj,2));p=np.zeros(m.nr)
    assert len(x)==m.nr and len(s)==6+m.nj+m.nshift
    q=lib.bad_probs(m.ptr,addr(x),addr(s),addr(a),addr(p))
    assert abs(q-a[:,0].sum())<.00001
    return a,p
def test():
    rows=[];rng=np.random.default_rng(41502648)
    for key in ('cleanbad20','bothbad20','actbad12','yearbad30','cleanbad0','bothbad20+first'):
        d=make(key);m=build(d);r=key.split('bad')[0]+('+first' if '+' in key else '')
        other=build(make(r))
        for tag in ['n','c','d','cd','cdb']:
            h=HOSTS[model(tag)]
            t=Windows(m,h,1.,tag)
            jac=t.verify()
            val,X=t.batch(rng.uniform(.30,.70,(10,t.dim)),True)
            for x in X[np.flatnonzero(np.isfinite(val))[:2]]:
                z=x[:t.q];s=x[t.q:]
                p,m0=other.score(z,h,s);q,m1=m.score(z,h,s)
                u=m.predict(z,h)[0][m.rcol]
                a,f=query(m,u,s)
                corr=0.;peak=0.;maxerr=0.
                cov=m.R(s)
                for j,k in enumerate(d['ins']):
                    i=d['ii']==j
                    c=cov[np.ix_(i,i)];y=u[i]-d['yr'][i]
                    gl=d['glitch'][j]
                    ell=base_loglike(c,y);n=len(c)
                    terms=[ell]
                    if gl:
                        for idx in range(n):
                            M=c.copy();M[idx,idx]+=gl**2
                            terms.append(base_loglike(M,y)-np.log(n))
                        p0=probability(terms)[1:]
                        peak=max(peak,abs(p0-f[i]).max())
                        mix=logsumexp(terms)-np.log(2.)
                    else:
                        assert sum(f[i])==0.
                        mix=ell
                    corr+=mix-ell
                    ll=-.5*(a[j].sum()+(n-1)*np.log(2*np.pi))
                    maxerr=max(maxerr,abs(mix-ll))
                err=abs(q-p-corr)
                assert max(err,maxerr)<.0001 and peak<.000001,(key,tag,maxerr,peak,err)
                rows.append(dict(setting=key,name=tag,change=q-p,err=err,series=maxerr,prob=peak,jac=jac))
        print(rows[-1],flush=True)
    write('ssglitch_check',rows)
def audit(s,name,rep,n=6144):
    p,info=source(s,name,rep)
    d=make(s,rep%3);m=build(d);h=HOSTS[model(name)]
    rng=np.random.default_rng(info['seed']+121223)
    with np.load(p) as a:
        z=a['x'][resamp(probability(a['lw']),n,rng)]
    q=9+7*len(h)
    P=np.stack([query(m,m.predict(x[:q],h)[0][m.rcol],x[q:])[1] for x in z])
    probs=P.mean(0);rows=[]
    for j,k in enumerate(d['ins']):
        v=np.flatnonzero(d['ii']==j)
        if k=='Gaia':continue
        total=probs[v].sum()
        assert 0<=total<=1.0000001
        for b in v:
            rows.append(dict(setting=s,name=name,rep=rep,instrument=k,t=d['tr'][b],measured=d['yr'][b],
                    probability=probs[b],p_prior=.5/len(v),any_change=total,n=n,per_series=len(v)))
    write('ssprob_'+sid(s)+'_'+name+'_'+str(rep),rows)
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    else:
        settings=sys.argv[2].split(',');names=sys.argv[3].split(',')
        j,b=divmod(int(sys.argv[1]),len(names));r,i=divmod(j,len(settings))
        audit(settings[i],names[b],r)
