"""Robust same-data odds with no epoch selected before the fit.
Prior: 1/2 usual joint noise, 1/2 one unidentified GRAVITY datum
with additional isotropic noise uniform in 8 factor-of-two bins. All dates and both
companions including c compete. Keep fitted jitter, correlations and determinants.
"""
from sample import *
from draws import write,load,probability,quant,ess,resamp
import sys
lib.inflated.argtypes=[ptr,ptr,ptr,ptr];lib.inflated.restype=dbl
scales=.05*2.**np.arange(8)
def change(m,y,s):
    d=np.empty((m.isgr.sum(),8))
    x=lib.inflated(m.ptr,addr(y),addr(s),addr(d))
    return x,d
def checks(seasons=False):
    rows=[]
    for k in ['206893','4747','72946','190406','984']:
        d0=config(k)
        if seasons:d0.update(era=True,free_era=True)
        m=Model(k,data=d0)
        assert all(m.d['keep'][::2][m.isgr])
        assert (m.isgr.sum()>=1 and len(np.unique(m.d['ti'][m.isgr]))==m.isgr.sum())
        for j in [0,1,2,3,4]:
            h=HOSTS[j];p=Posterior(m,h)
            if seasons:p.verify()
            rng=np.random.default_rng(88162+j)
            L,X=p.batch(rng.uniform(.3,.7,(15,p.dim)),True)
            count=0;worst=0.;w2=0.
            for a in np.flatnonzero(np.isfinite(L))[:4]:
                x=X[a];s=x[p.q:];u=x[:p.q]
                y=m.predict(u,h)[0];c,d=change(m,y,s)
                raw=m.chi(u,s,h)[2];tar=m.score(u,h,s)[0]
                assert np.isclose(raw+c,tar,atol=1.e-5,rtol=1.e-8)
                ri=m.d['keep'];res=(y-m.y)[m.icol][ri];C=m.covariance(s)[m.icol,m.icol][np.ix_(ri,ri)]
                def solve(v):return -.5*(res@np.linalg.solve(v,res)+np.linalg.slogdet(v)[1])
                base=solve(C);test=np.zeros_like(d)
                for row,i in enumerate(np.flatnonzero(m.isgr)):
                    a0=np.sum(ri[:2*i]);index=[a0,a0+1] if ri[2*i+1] else [a0]
                    for a1,sd in enumerate(scales):
                        other=C.copy();other[index,index]+=sd**2
                        test[row,a1]=solve(other)-base
                er=np.max(abs(test-d));l=np.logaddexp(0.,logsumexp(test)-np.log(test.size))-np.log(2.)
                worst=max(worst,er);w2=max(w2,abs(c-l))
                count+=1
            assert count>0 and worst<1.e-4 and w2<1.e-4,(k,j,count,worst,w2)
            rows.append(dict(hd=k,model=j,ng=m.isgr.sum(),n=count,max_abs=worst,mix_error=w2))
            print(rows[-1],flush=True)
    write('hierarchy_checks' if seasons else 'robust_checks',rows)
def options():
    return [('206893',j,'base',0.) for j in range(5)]+[('206893',2,'fixed277',0.),('206893',2,'segment_470_540',0.)]+[
           ('4747',j,'base',.40 if j else 0.) for j in range(4)]+[(k,j,'base',0.) for k in ('190406','72946') for j in range(4)]
def fit(i):
    rep,t=divmod(i,len(options()));k,j,p,hill=options()[t]
    run(k,j,8205491+i,[660,780,960][rep],['rwalk','rslice','rwalk'][rep],[1.,.9,1.05][rep],p,None,
        'robust%02d'%t,.052,80+10*rep,hill=hill)
def summarize():
    rows=[];cal=[];sensitivity=[]
    for i,(k,j,tag,hill) in enumerate(options()):
        m=Model(k);h=HOSTS[j];end=m.nw+7*len(h)
        X,M,w,z,Z,err=load(k,j,['robust%02d'%i],2)
        # Compute posterior probability of which date was inflated for every weighted draw.
        y0=m.d['ti'][m.isgr];q=np.zeros((len(X),len(y0)*8+1));q[:,0]=1.
        for a in np.flatnonzero(w>1.e-14):
            x=X[a];c,d=change(m,m.predict(x[:end],h)[0],x[end:])
            q[a]=np.exp(np.r_[0.,d.ravel()-np.log(d.size)]-c-np.log(2.))
        np.testing.assert_allclose(q.sum(1),1.,atol=1.e-7)
        post=w@q;pi=post[1:].reshape(-1,8)
        base=dict(hd=k,model=j,preset=tag,hill=hill,folder='robust%02d'%i)
        for t,d,body in zip(y0,pi,m.d['bb'][m.isgr]):
            cal.append(dict(base,mjd=t,body='B' if body else 'c',prob=sum(d),given_one=sum(d)/pi.sum(),
                          **{'sd_'+str(s):val for s,val in zip(scales,d)}))
        ref=z if j==0 else next(a['logz'] for a in rows if a['hd']==k and a['model']==0)
        r=dict(base,logz=z,delta=z-ref,err=np.linalg.norm(err)/len(err),runs=len(Z),spread=np.ptp(Z),z1=Z[0],z2=Z[1],
               z3=Z[2] if len(Z)>2 else '',ess=ess(w),p_none=post[0],ln_single_none=np.log((1-post[0])/post[0]),
               top_mjd=y0[np.argmax(pi.sum(1))],top_probability=pi.sum(1).max(),noise=quant(X[:,end],w,.5))
        if k=='206893':r['p_60127']=pi[y0==60127.218].sum()
        for a in [0.,.10,.25,.5,.75,1.]:
            w1=w*2.*((1.-a)*q[:,0]+a*(1.-q[:,0]))
            z1=z+np.log(w1.sum());w1/=w1.sum()
            z0=z1 if not j else next(v['logz'] for v in sensitivity if v['hd']==k and v['model']==0 and v['prior_p']==a)
            v=dict(base,prior_p=a,logz=z1,delta=z1-z0,ess=ess(w1),posterior_one=2.*a*(1.-post[0])*np.exp(z-z1))
            if 'B' in h:
                P=M[:,8+3*h.index('B')]
                pm=w1@((P>=470)&(P<=540));near=w1@(abs(P/277.59-1.)<.05)
                v.update(p470_540=pm,near277=near)
                if a==.5:
                    r.update(p470_540=pm,near277=near)
                    if k=='206893':r.update(both500_60127=(w*((P>=470)&(P<=540)))@q[:,1:].reshape(len(w),-1,8)[:,y0==60127.218].sum((1,2)))
            sensitivity.append(v)
        rows.append(r);print(r,flush=True)
    write('robust_evidence',rows);write('robust_dates',cal);write('robust_sensitivity',sensitivity)
if __name__=='__main__':
    if sys.argv[1]=='verify':checks()
    elif sys.argv[1]=='summary':summarize()
    else:fit(int(sys.argv[1]))

