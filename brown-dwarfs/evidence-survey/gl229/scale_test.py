"""Wavelength scale sensitivity for directly fitted Gl 229 closure phases.
Common and independent nightly calibrations are alternative error structures.
For a calibration factor 1+d the phase arguments scale exactly as sky/(1+d).
The 0.02 percent case is motivated by Gallenne et al., 2023 (2302.12960).
The two larger dispersions are deliberately conservative sensitivity cases.
"""
from blind import *
from numpy.polynomial.hermite import hermgauss
def parts(p,x,xy,v,g,factor):
    terms=p.components(x,xy/factor,v,g)[0]
    return np.bincount(p.e,weights=-.5*terms.sum(1))
def eval_scale(p,x,xy,v,g,s,n=9):
    delta,w=hermgauss(n)
    ell=np.log(w)-.5*np.log(np.pi)
    old=parts(p,x,xy,v,g,1.)
    out=[]
    for sig in s:
        z=np.array([parts(p,x,xy,v,g,1.+np.sqrt(2.)*sig*d)-old for d in delta])
        out.append([logsumexp(z.sum(1)+ell),sum(logsumexp(z+ell[:,None],axis=0))])
    return np.array(out)
def run(kind,mode,rep,sat,it,n=8192,trial=0):
    start=time.time()
    assert CLOCK=='bary'
    exact();p=model(kind)
    data,Z,z=sample(kind,mode,rep,sat,it)
    w=np.exp(data['masslog']-z)
    rng=np.random.default_rng(830217+kinds.index(kind)*100000+mode*10000+rep*1000+sat*100+trial)
    a=rng.permutation(len(w))
    sel,freq=np.unique(a[dy.resamp(w[a],n,rng)],return_counts=True)
    wt=np.log(freq/float(n))
    sky=[.0002,.001,.002]
    ln=np.zeros((len(sel),len(sky),2))
    tests=[];ref=dy.Model(K).ref
    for j,i in enumerate(sel):
        x=data['x'][i];pv=data['plx'][i];m=data['total'][i]
        st=snapshot(data['sat'][i],m,ref) if sat else None
        xy,v,g=observed(p,x,pv,m,st,data['wide'][i])
        if j<25:
            np.testing.assert_allclose(v,data['v'][i],atol=1.e-5,rtol=0.)
            np.testing.assert_allclose(g,data['cm'][i],atol=1.e-5,rtol=0.)
            # Algebraic scale check including nonzero eccentricity.
            if not sat:
                u=x.copy();u[6]=x[6]/1.001**3
                diff=orbit(u,p.t,pv)[:,:2]-xy/1.001
                assert np.max(abs(diff))<1.e-8
        ln[j]=eval_scale(p,x,xy,v,g,sky)
        if j<64:tests.append(abs(ln[j]-eval_scale(p,x,xy,v,g,sky,17)))
    out=[]
    for k,s in enumerate(sky):
        for t,name0 in enumerate(('common','nights')):
            y=wt+ln[:,k,t];d=logsumexp(y);q=np.exp(y-d)
            r=np.bincount(data['sel'][sel],weights=q)
            rec=dict(kind=kind,mode=mode,rep=rep,sat=sat,it=it,trial=trial,dispersion=s,scope=name0,
                draws=n,retained=len(sel),time_s=time.time()-start,baseZ=Z,ln=z,delta=d,
                ess=1./(q@q),maxw=max(q),eff_wide=1./(r@r),peak_wide=max(r),
                quad99=np.quantile(np.array(tests)[:,k,t],.99))
            for key,val in [('M',data['x'][sel,6]),('total',data['total'][sel]),('third',data['total'][sel]-data['x'][sel,6])]:
                rec[key+'50']=quant(val,q,[.5])[0]
            out.append(rec)
    write('wl_%s_%d_%d_%d_%d_%d'%(kind,mode,rep,sat,it,trial),out)
    print('scale',kind,mode,rep,sat,it,n,[round(r['delta'],3) for r in out],flush=True)
if __name__=='__main__':run(sys.argv[1],*map(int,sys.argv[2:]))
