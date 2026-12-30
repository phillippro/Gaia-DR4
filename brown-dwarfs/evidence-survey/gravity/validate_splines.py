"""Compare the native spline evaluator with rowwise scipy and direct fits.
Can be run on the first calibrated science exposure before an entire visit
is available. Always use the same set of stellar references as in the visit.
"""
from raw_bootstrap import *
import spline_uv
from modes import logbf,totals
def validate(hd,night,ii,variants0=(0,21,20,19,1),radius=35.):
    os.environ['BD_UV']='fast'
    rng=np.random.default_rng(879113)
    ids=[int(q['ix']) for q in associations(hd,night) if q['role']=='on_axis']+list(ii)
    out=[]
    for v in variants0:
        t=time.time()
        lab,s=model(hd,night,v,subset=ids,radius=radius)
        assert s.kernel is not None
        g=s.kernel
        x=s.origin+rng.uniform(-1.,1.,(64,2))*s.radius
        y=s.origin+rng.uniform(-1.,1.,(16,7,2))*s.radius
        w=weights(s,rng,'nested',16)
        z=weights(s,rng,'sign',16)
        checks=[]
        for use in [None,g]:
            s.kernel=use
            a,b=totals(s,x)
            vals=dict(row=s.terms(x),groups=np.array([a,b]),profile=s.get(x),
                data=s.get(x,w[0]),cuts=s.get(x,(s.dits%2)==0),nested=paired(s,y,w),
                signed=paired(s,y,z,True),grid=s.grid(step=s.radius/6.)[1]['all'])
            if v in (0,1):
                vals['evid']=logbf(a,b,.0005,1.)
                vals['boot_terms']=get_grid(s,step=s.radius/6.)[2]
            checks.append(vals)
        e={}
        for k,p in checks[0].items():
            q=checks[1][k]
            assert np.isfinite(p).all() and np.isfinite(q).all()
            den=abs(p)+abs(q)+1.
            err=(abs(p-q)/den).max()
            np.testing.assert_allclose(p,q,rtol=2.e-8,atol=2.e-7)
            e[k]=err
        ae,re=s.check()
        assert ae<.15 and re<2.e-4
        direct=max(abs(s.exact(p)-s.get(p)) for p in x[:5])
        assert direct<.2
        print(hd,lab,len(s.r),max(e.values()),ae,re,direct,time.time()-t,flush=True)
        out.append(dict(hd=hd,night=night,label=lab,nrow=len(s.r),radius=s.radius,ids='/'.join(map(str,ii)),
                        first_direct=direct,abs_error=ae,rel_error=re,worst=max(e.values()),**e))
        del s,g
    save('splinetest_%s_%s'%(night,'_'.join(map(str,ii))),out)
if __name__=='__main__':
    validate(sys.argv[1],sys.argv[2],list(map(int,sys.argv[3:])))

