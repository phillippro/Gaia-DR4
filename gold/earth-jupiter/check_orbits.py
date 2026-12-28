"""Numerical consistency of the compiled likelihood, Python model and search assignment."""
import flexible, inject, model as md
import numpy as np
md.load()
for name in ['114783','141399','4203','13931','154345','190360']:
    x=md.observations(name)
    rng=np.random.default_rng(int(name))
    vectors=[];resid=[]
    for i in range(20):
        par=[]
        a=x.ya.copy();r=x.yrv.copy()
        for q in x.planets:
            p,e,w,tp=q.orb
            e=rng.uniform(0,.885)
            ci=rng.uniform(-.998,.998);om=rng.uniform(-np.pi,np.pi)
            par.extend([np.log(p),np.sqrt(e)*np.cos(w),np.sqrt(e)*np.sin(w),w+2*np.pi*((-7-tp)/p%1),np.log(q.k),ci,om])
            alpha=q.k*p*np.sqrt((1-e**2)/(1-ci**2))/(2*np.pi*md.AU)
            u,v,_=md.orbit(x.t,p,e,w,tp)
            a-=alpha*x.pl/x.err*((x.S*np.cos(om)+x.C*np.sin(om))*u+(-x.S*np.sin(om)+x.C*np.cos(om))*ci*v)
            r-=q.k*md.orbit(x.tr,p,e,w,tp)[2]/x.er
        vectors.append(par);resid.append(np.r_[md.resid(x.qa,a),md.resid(x.qr,r)])
    result=flexible.target(x)(np.array(vectors))
    np.testing.assert_allclose(result,resid,atol=2e-8,rtol=1e-8)
    print(name,'maximum absolute difference',np.abs(result-resid).max())
out=np.zeros((3,3,4))
out[0,1:,0]=1.01;out[0,1:,3]=1
out[1,2,0]=1.13;out[1,2,3]=1
assert inject.hits(out,np.ones(2),np.full(2,1.14)).tolist()==[1,3]
print('Orbit and period matching checks passed.')
