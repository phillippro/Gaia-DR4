"""Instrument-specific drift in the original AFOE Doppler sequence.
Keep the B-track likelihood, both stellar planets and full normalization.
"""
from accelerate_b import *
import check as reference_orbit
from scipy.stats import norm
@lru_cache(None)
def driftengine():
    a=ct.CDLL(str(P.parent/'lib'/'drift.so'))
    a.ps_drift.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_void_p]
    a.ps_drift.restype=ct.c_double
    return a
class Drift(Improved):
    def __init__(self,c,j):
        super().__init__(c,j)
        assert self.src[-1]=='AFOE00' and len(self.o)<90
        self.u=np.r_[self.u,0.]
        self.o=np.pad(self.o,(0,97-len(self.o)))
        self.op=self.o.ctypes.data;self.up=self.u.ctypes.data
        self.compute=driftengine().ps_drift
        keys=[int(q[5:]) for q in self.tags if q.startswith('drift')]
        assert len(keys)==1
        self.drift=keys[0]
        self.u[88]=self.drift
        if 'late' in self.tags or 'early' in self.tags:
            self.rv[self.rv[:,3]==len(self.src)-1,0]+=.10 if 'late' in self.tags else -.10
            self.engine.ps_free(self.ptr)
            self.ptr=self.engine.ps_create(self.ng,self.ni,len(self.rv),self.K,self.law,
                self.data.ctypes.data,self.rv.ctypes.data,self.meta.ctypes.data)
            self.engine.ps_attach(self.ptr,self.extra,self.nhip,self.cols.ctypes.data)
    def summarize(self,x,p,m,w,q):
        super().summarize(x,p,m,w,q)
        x['drift_prior']=self.drift
        x['drift_gt0']=float(w@norm.cdf(m[:,91]/m[:,92])) if self.drift else 0.
        # Keep the conditional variance in marginal posterior quantiles.
        if self.drift:
            from scipy.optimize import brentq
            for t in [.05,.16,.50,.84,.95]:
                x['slope%d'%round(100*t)]=brentq(lambda z:w@norm.cdf((z-m[:,91])/m[:,92])-t,-1000.,1000.)
        for k,i in [('correction',90),('uncertainty',92),('free_slope',93),('c_slope',94),('se',95),('chi',96)]:
            for tag,val in zip(['05','16','50','84','95'],q(m[:,i],w)):x[k+tag]=val

def validate():
    rng=np.random.default_rng(6840121)
    rows=[]
    for t in ('drift0','drift15','drift50','drift150','drift50-late','drift50-early','cut1-drift50','drift50-cRV','drift50-csky','drift50-narrowc'):
        c='hd89744-ground-hip-afoe-'+t
        for j in range(4):
            a=Drift(c,j)
            k=len(a.src)-1
            t0,y,s,g=a.rv[a.rv[:,3]==k].T
            xx=(t0-t0[-1])/Y
            assert len(t0)==(68 if 'cut1' in t else 69)
            errs=[]
            for i in range(36):
                z=rng.random(a.dim)
                score,p,o=a.get(z)
                if score<-1.e80:continue
                base=np.empty_like(o)
                ll=engine().ps_planet(a.ptr,p.ctypes.data,j,base.ctypes.data)
                u=y.copy()
                for at in ([80,14] if j&1 and p[87]!=2 else [80]):
                    q=p.copy();q[14:21]=p[at:at+7]
                    u-=reference_orbit.displacement(t0,q,1,0)[1][:,2]*KV
                sig=np.hypot(s,p[49+k])
                def val(sd):
                    V=np.diag(sig**2)+(sd*.001)**2*np.outer(xx,xx)
                    sign,det=np.linalg.slogdet(V);assert sign==1.
                    M=np.linalg.solve(V,np.column_stack([np.ones(len(u)),u]))
                    res=u-M[:,1].sum()/M[:,0].sum()
                    return -.5*(det+np.log(M[:,0].sum())+res@np.linalg.solve(V,res))
                q=val(a.drift)-val(0)
                errs.append(max(abs(ll+a.jac+q-score),abs(q-o[90]),abs(o[9]-base[9]-q)))
            assert len(errs)>7 and max(errs)<.0002,(t,j,len(errs),max(errs))
            rows.append(dict(case=c,model=j,maxerr=max(errs),n=len(errs)))
        print(t,max(r['maxerr'] for r in rows[-4:]),flush=True)
    write(P/'drift_check.csv',rows)

if __name__=='__main__':
    if sys.argv[1]=='check':validate()
    else:
        search.Likelihood=Drift;search.ROOT=P.parent/'outputs'/'proposals'
        search.S=P/'proposals';search.main()
