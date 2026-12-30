"""Independent Gl 229 Ba/Bb fits. Keep all seven velocity pairs unless
explicitly masked. No likelihood for the outer mass, no satellite here.
All comparisons to the wide mass are internal consistency diagnostics.
"""
from phase_checks import *
from omission import evaluate
import sys
# The index is part of the reproducible seed. Do not reorder cases.
cases=['bluelab','redlab','greenlab','cleanfeb','reconfeb','evenfeb','oddfeb','nodrop','spectrum',
       'laterscale','latescale','febscale','sep20','sep50','noFebRV','onlydiff','noRV','shortwave',
       'nightplate','angular','fullscale','rem10','rem11','rem12','rem13','rem14','rem15','rem16',
       'drop0','drop1','drop2','drop3','drop4','drop5','drop6','combiplate','longwave','laternarrow',
       'rvdouble','minwave','ang20','ang50','higherr','newflux','tightplate','cleanplate','coarseplate']
class Test(Phase):
    def __init__(self,kind):
        exact()
        assert CLOCK=='bary' and SET=='all'
        suf=kind.endswith('_shared');case=kind.removesuffix('_shared')
        assert case in cases,kind
        super().__init__(dict(bluelab='blue',redlab='red',greenlab='other',nodrop='strict',
                             spectrum='vary',newflux='vary').get(case,'base'))
        self.kind=kind;self.key=case;self.shared=300. if suf else 0.
        e=self.e; idx=np.arange(len(e))
        assert np.array_equal(np.bincount(e),[12,4,3,1,2,6,8])
        ok=np.ones(len(e),bool)
        if case.startswith('drop'):ok=e!=int(case[4:])
        if case in ('cleanfeb','cleanplate'):ok=(e!=6)|(idx>=31)
        if case=='reconfeb':ok=idx<31
        if case=='evenfeb':ok=(e!=6)|(idx%2==0)
        if case=='oddfeb':ok=(e!=6)|(idx%2==1)
        if case=='laternarrow':ok=e!=5
        if case=='higherr':
            # Discard channels once without using model residuals.
            for i,r in enumerate(self.rec):
                m=np.mean(r[:,17:20],axis=1)
                self.rec[i]=r[m<=np.median(m)]
        if case in ('longwave','shortwave'):
            # Only switch the final night to an independently fitted band.
            other=Phase('other' if case=='longwave' else 'blue')
            for i in idx[e==6]:self.rec[i]=other.rec[i]
        if case=='minwave':
            # Interleave channels to reduce the impact of oversampling.
            self.rec=[x[::3] for x in self.rec]
        self.rec=[self.rec[k] for k in idx[ok]]
        self.t=self.t[ok];self.e=e[ok];self.uv=np.ascontiguousarray(self.uv[ok])
        self.nt=len(self.rec);self.allt=np.r_[self.t,tr];self.live=np.ones(self.nt,bool)
        self.ns=np.array(list(map(len,self.rec)),np.int32)
        self.data=np.ascontiguousarray(np.vstack(self.rec),float)
        self.args=(self.nt,self.ns.ctypes.data,a(self.data),a(self.uv))
        assert self.nt==ok.sum() and self.ns.min()>0 and len(self.data)==self.ns.sum()
        self.retain=None
        if case=='noFebRV':self.retain=tr>=60370.
        if case.startswith('rem1'):self.retain=np.arange(7)!=int(case[4:])
        self.spec=[];self.pos=[];self.night=False
        def add(name,l,h,c):
            j=self.dim
            self.lo=np.r_[self.lo,l];self.scale=np.r_[self.scale,h-l]
            self.dim+=1;self.init=np.r_[self.init,c];self.names.append(name)
            return j
        if case in ('laterscale','latescale','febscale','fullscale','combiplate','angular','newflux',
                    'tightplate','cleanplate','coarseplate','laternarrow'):
            w={'tightplate':.002,'laternarrow':.003,'coarseplate':.02}.get(case,.01)
            sub=self.e>=dict(febscale=6,laterscale=5,laternarrow=6).get(case,0)
            self.spec.append((sub,add('scale',1-w,1+w,1.)))
            if case in ('latescale','combiplate'):
                self.spec.append((self.e>=5,add('newscale',.99,1.01,1.)))
        if case=='nightplate':
            for epoch in range(7):self.spec.append((self.e==epoch,add('plate'+str(epoch),.99,1.01,1.)))
        if case in ('sep20','sep50','ang20','ang50'):
            # Bound each unknown 2D translation by a symmetric uniform prior
            # in each coordinate. Cross-check the final night on its own.
            w=float(case[-2:])*.001
            for epoch in range(7) if case.startswith('ang') else [6]:
                self.pos.append((self.e==epoch,add('east'+str(epoch),-w,w,0.),add('north'+str(epoch),-w,w,0.)))
        if case in ('combiplate','angular'):
            self.night=True
            self.T=np.eye(7)[self.e].T
            assert all(self.T.sum(1)>0)
            add('night_fraction',0.,1.,.2)
    def cparg(self,x,xy):
        A=super().cparg(x,xy)
        for q,j in self.spec:A[q,:2]/=x[j]
        for q,j,k in self.pos:A[q,:2]+=x[[j,k]]
        return A
    def components(self,x,xy,vel,common=0.):
        A=self.cparg(x,xy)
        if self.night:
            raw=np.empty((self.nt,5));extra(*self.args,a(A),0.,a(raw),1)
            cp=combine_blocks(raw,self.ns,x[9],x[9]*x[-1],self.T)
        else:cp=self.cp(A,x[9])
        if self.key=='noRV':z=0.
        elif self.key=='onlydiff':
            d=rv_y[:,1]-rv_y[:,0]-vel
            v=np.sum(rv_e**2,axis=1)+2*x[10]**2
            z=-.5*np.sum(d*d/v+np.log(v))
        elif self.key=='rvdouble':
            # Instrument-specific calibration stress (both lines' errors).
            r=vel[:,None]*np.array([-x[7],1.-x[7]])+np.broadcast_to(common,(7,))[:,None]
            resid=rv_y-r;iv=1./(4.*rv_e**2+x[10]**2)
            tmp=iv/(1.+self.shared**2*iv.sum(1)[:,None])
            d=resid-(tmp*resid).sum()/tmp.sum()
            z=-.5*((iv*d*d).sum()-(self.shared**2*(iv*d).sum(1)**2/(1.+self.shared**2*iv.sum(1))).sum()
                     -np.log(iv).sum()+np.log1p(self.shared**2*iv.sum(1)).sum()+np.log(tmp.sum()))
        else:z=evaluate(vel,x[7],x[10],common,self.shared,self.retain)
        return cp,z
def check():
    rows=[]
    for kind in cases:
        rng=np.random.default_rng(126809+cases.index(kind))
        for suf in ('','_shared'):
            p=Test(kind+suf)
            base=Phase('shared' if suf else 'base')
            assert abs(p.function(p.init)-p.function(p.transform((np.array([*p.init[:2],np.cos(p.init[2]*RAD),*p.init[3:10],*np.log(p.init[10:p.j_end]),*p.init[p.j_end:]])-p.lo)/p.scale)))<1e-7
            if p.spec or p.pos:
                if not p.night and p.nt==36:assert abs(p.function(p.init)-base.function(base.init))<1e-6
            for i in range(3):
                x=p.init if not i else p.transform(rng.uniform(size=p.dim))
                z=orbit(x,p.allt);A=p.cparg(x,z[:p.nt])
                cp,rv=p.components(x,z[:p.nt],z[p.nt:,2])
                fast=p.cp(A,x[9])
                # Direct NumPy model for all channels, plus an independent
                # dense Gaussian comparison for one case of each kind.
                direct=[]
                for j,d in enumerate(p.rec):
                    o=reference_code(d,p.uv[j],A[j,:2],A[j,2])
                    direct.append(whiten(d,o,A[j,3],x[9],not i and j==0))
                err=np.max(abs(np.array(direct)-fast))
                assert err<1.e-5 and abs(p.function(x)-rv+.5*cp.sum())<2e-7
                if not p.night:assert np.max(abs(cp-fast))<1e-8
                rows.append(dict(kind=p.kind,n=p.nt,nch=sum(p.ns),dim=p.dim,trial=i,err=err,
                                 lnrv=rv,lnCP=-.5*cp.sum(),lnL=p.function(x)))
    write('split_validation',rows)
    print(len(rows),max(q['err'] for q in rows))
def run(case,rep,live):
    key=case.removesuffix('_shared')
    p=Test(case);seed=6920321+cases.index(key)*100+10*int(bool(p.shared))+rep
    tag=case+'_%02d'%rep
    rng=np.random.default_rng(seed)
    alg='rslice' if rep%2 else 'rwalk'
    s=time.time()
    def progress(r,n,c,**kw):
        if n%3000==0:print(tag,n,c,r.logz,r.delta_logz,time.time()-s,flush=True)
    ns=dynesty.NestedSampler(p.function,p.transform,p.dim,nlive=live,bound='multi',sample=alg,walks=52,slices=6,rstate=rng)
    ns.run_nested(dlogz=.075,print_func=progress)
    r=ns.results
    z=dict(variant=case,task=rep,live=live,alg=alg,seed=seed,lnZ=r.logz[-1],lnZe=r.logzerr[-1],
           maxlogl=r.logl.max(),ncall=r.ncall.sum(),time=time.time()-s,files=p.nt,epochs=len(set(p.e)),channels=sum(p.ns))
    print(z,flush=True)
    store(tag,p,r.samples,r.logwt,r.logl,z)
def selection(names):
    if names=='common':
        return [c+q for c in ('bluelab','redlab','greenlab','cleanfeb','angular','combiplate','tightplate','laterscale','ang20','late'+'scale','newflux','cleanplate') for q in ('','_shared')]
    if names=='other':
        return [c+'_shared' for c in cases if c+'_shared' not in selection('common')]
    return names.split(',')
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    else:
        o=selection(sys.argv[1]);i=int(sys.argv[2]);run(o[i%len(o)],i//len(o)+int(sys.argv[4]),int(sys.argv[3]))
