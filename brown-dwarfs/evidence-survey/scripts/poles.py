"""Reintegrate face-on modes by a smooth change of variables. At fixed
apparent astrometric amplitude a stellar companion can evade precise RVs
near i=0 or pi. Resolve the two polar caps separately and include their
prior volume exactly. Integrating each hemisphere back to its equator
leaves the full isotropic prior unchanged. Use two different coordinate
scales and two samplers to check the result.
"""
from resolved_amplitude import *
from numpy.polynomial.legendre import leggauss
class Pole(Signal):
    pole=1
    epsilon=1.e-6
    def __init__(self,*args,**kw):
        super().__init__(*args,**kw)
        self.factor=np.log1p(1./self.epsilon)
        self.ix=self.n+3
    def to_u(self,U):
        t=U[...,self.ix]
        r=self.epsilon*np.expm1(t*self.factor)
        q=U.copy()
        # Condition on one hemisphere. For isotropic orientations r has
        # unit density on [0,1]. The two signs have prior mass 1/2 each.
        q[...,self.ix]=.5*(1.+self.pole*(1.-r))
        return q,np.log(self.epsilon*self.factor)+t*self.factor
    def batch(self,U,ret=False):
        x,jac=self.to_u(U)
        y=super().batch(x,ret)
        if ret:return y[0]+jac,y[1]
        return y+jac
    def __call__(self,u):
        x,jac=self.to_u(u)
        return super().__call__(x)+jac
    def verify(self,n=22,rng=None):
        # Compare to the original cube and check unit prior volume and
        # the first two moments before and after the change of variables.
        base=Signal(self.m,self.h,self.s,self.preset,self.chart)
        base.mask=self.mask
        setlinks(self.m,self.mask)
        err=base.verify()
        rng=np.random.default_rng(220193) if rng is None else rng
        U=rng.uniform(.20,.80,(n,self.dim));P,J=self.to_u(U)
        f,X=self.batch(U,True);g,Y=base.batch(P,True)
        assert np.allclose(f,[self(u) for u in U],rtol=1.e-10)
        np.testing.assert_allclose(g+J,f)
        ok=np.isfinite(f)
        assert np.any(ok)
        np.testing.assert_allclose(X[ok],Y[ok])
        p,w=leggauss(72)
        v=np.broadcast_to(.5*(1.+p[:,None]),(len(w),self.dim)).copy()
        V,det=self.to_u(v);r=1.-abs(2*V[:,self.ix]-1.)
        for power in (0,1,2,3,8):
            assert abs(.5*w@(np.exp(det)*r**power)-1./(1+power))<5.e-12
        return err
def cases():
    # Start with the systems most affected by the small solid angle.
    return [(g,b,pole) for g in (3,4,5,7,8,2,0,1,6) for b in [15,4] for pole in [1,-1]]
def identify(idx):
    rep,t=divmod(idx,len(cases()))
    g,b,p=cases()[t]
    return g,b,p,rep
def rootname(group,b,p):
    return 'pole%02d_%02d%s'%(group,b,'p' if p>0 else 'm')
def setcase(b,p,rep):
    sample.Posterior=Pole
    Signal.mask=Pole.mask=b
    Pole.pole=p;Pole.epsilon=[1.e-7,3.e-5,2.e-6][rep]
def check(annual):
    for idx in range(72):
        g,b,p,rep=identify(idx)
        k,pr,yr=CASES[g]
        if int(yr)!=annual:continue
        setcase(b,p,rep)
        m=Model(k,data=dataset(k,yr))
        s=Pole(m,'B',1.,pr);err=s.verify()
        print(idx,k,g,p,b,err,flush=True)
def fitpole(ix):
    group,b,p,rep=identify(ix)
    k,pr,annual=CASES[group]
    assert annual==(os.environ.get('BD_LINKS')=='flex')
    setcase(b,p,rep)
    sample.run(k,2,1305100+ix,[630,790,1090][rep],['rwalk','rslice','rwalk'][rep],
               [1.,.94,1.06][rep],pr,None,rootname(group,b,p),.054,81+rep*9,data=dataset(k,annual))
def collectpole(group):
    k,pr,annual=CASES[group]
    m=Model(k,data=dataset(k,annual))
    out=[]
    for b in masks:
        folders=([rootname(group,b,p) for p in (1,-1)] if b in [4,15] else ['signal%02d_%02d'%(group,b)])
        pos=[];nrep=[]
        for s in folders:
            q=[v['logz'] for f,v in list_results(k,2,[s])]
            assert len(q)>=2
            pos.append(logsumexp(q)-np.log(len(q)));nrep.append(len(q))
        assert min(nrep)==max(nrep)
        X,M,w,z,Z,E=load(k,2,folders,2)
        assert abs(logsumexp(pos)-np.log(len(pos))-z)<1.e-9
        Z=Z.reshape(len(folders),-1)
        reps=logsumexp(Z,axis=0)-np.log(len(pos))
        ratio=np.exp(X[:,m.nw+1]);mass=scale(X,m.nw)*ratio
        assert ratio.min()>=qlo-1.e-12 and ratio.max()<=qhi+1.e-12
        d=orbit_values(X,M,'B',m.nw,0)
        A=dict(k=k,group=group,annual=int(annual),preset=pr,mask=b,lnZ=z,
           weight_13=w@(mass>13.),ess=ess(w),spread=np.ptp(reps),se=np.linalg.norm(E)/len(E),nrep=len(reps),
           uncorrected=float(next(r['lnZ'] for r in read('sized_%02d'%group) if int(r['mask'])==b)))
        for i,s in enumerate(reps):A['rep%d'%i]=s
        if b in [4,15]:
            A.update(prograde=pos[0],retrograde=pos[1],spread_pro=np.ptp(Z[0]),spread_retro=np.ptp(Z[1]),
                   p_pro=w@(X[:,m.nw+3]>0.))
        sin=np.sqrt(1.-X[:,m.nw+3]**2)
        for key,v in [('p',d['p']),('mB',d['m']),('mA',mass),('alpha',d['alpha']),('K',d['K']),('e',d['e']),
                      ('sin_i',sin),('pole_distance',np.rad2deg(np.arcsin(sin)))]:
            for lab,val in zip(['16','50','84'],quant(v,w,[.16,.5,.84])):A[key+lab]=val
        A['p_lt1deg']=w@(sin<np.sin(np.deg2rad(1.)))
        out.append(A)
    base={'206893':['scale00'],'190406':['scale12'],'72946':['scale16'],'4747':['scale20'],
          '13724':['supplement']}.get(k,['main','slice','third'])
    _,_,_,null,_,_=load(k,0,base,2)
    for q in out:
        q.update(null=null,ln_vs_null=q['lnZ']-null,lnB_vs_mask=out[0]['lnZ']-q['lnZ'])
    write('poles_%02d'%group,out)
if __name__=='__main__':
    method=sys.argv[1];idx=int(sys.argv[2])
    if method=='check':check(idx)
    if method=='fit':fitpole(idx)
    if method=='summary':collectpole(idx)
    if method=='third':
        group,b=divmod(idx,2)
        fit(72+4*group+2*b)
