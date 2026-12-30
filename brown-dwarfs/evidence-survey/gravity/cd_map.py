"""Conditional phase maps from cross spectra; scores are diagnostics, not likelihoods.
Each exposure pair shares one or more frames with others and points are correlated.
No per-DIT correction can be recovered from these time-averaged products.
"""
from cd_phase import *
class Scans:
    def __init__(self,items):
        self.grid=np.arange(-47.,47.01,.025)
        self.items=[]
        for r in items:
            if r['strength']<.65 or r['n']<32:continue
            v=r['r'];k=r['k']
            # Coherent sum versus sky delay. Envelope evaluated at lower frequency.
            carrier=k.mean()
            g=np.arange(-48.,48.01,.4)
            envelope=np.exp(1j*np.outer(g,k-carrier))@v
            phi=np.interp(self.grid,g,envelope)*np.exp(1j*self.grid*carrier)
            self.items.append(dict(v=phi.real,q=r['Q'],kind=r['kind'],b=r['b'],i=r['i'],j=r['j'],
               weight=np.sqrt(r['n'])*r['strength']))
        self.values=np.array([r['v'] for r in self.items])
        self.A=np.array([r['q'] for r in self.items])
        self.weights=np.array([r['weight'] for r in self.items])
    def inside(self,ids):
        return np.array([r['i'] in ids and r['j'] in ids for r in self.items])
    def of(self,kind):
        return np.array([r['kind']==kind for r in self.items])
    def score(self,x,ok):
        q=self.A[ok]@x
        u=(q+47.)/.025;k=np.minimum(np.maximum(0,np.floor(u).astype(int)),len(self.grid)-2)
        f=np.clip(u-k,0.,1.)
        sel=np.flatnonzero(ok)
        return self.weights[ok]@((1.-f)*self.values[sel,k]+f*self.values[sel,k+1])/self.weights[ok].sum()
    def diff(self,x,ok):
        q=self.A[ok]@x
        idx=np.clip(((q+47.)/.025).round().astype(int),1,len(self.grid)-2)
        sel=np.flatnonzero(ok)
        grad=(self.values[sel,idx+1]-self.values[sel,idx-1])/.05
        return self.A[ok].T@(self.weights[ok]*grad)/self.weights[ok].sum()
    def peaks(self,ok,which=0,center=None,limit=22.,step=.25):
        c=np.zeros(4) if center is None else center.copy()
        s=slice(2*which,2*which+2)
        x,y=np.meshgrid(*[np.arange(-limit,limit+.01,step)]*2)
        p=np.stack([x.ravel(),y.ravel()])
        score=np.zeros(p.shape[1])
        for w,v,a in zip(self.weights[ok],self.values[ok],self.A[ok]):
            q=(a[s]@p)+a@c
            score+=w*np.interp(q,self.grid,v)
        score=score.reshape(x.shape)/self.weights[ok].sum()
        sel=score==maximum_filter(score,5)
        vals=score[sel];a=vals.argsort()[::-1][:18]
        best=[]
        for dx,dy in zip(x[sel][a],y[sel][a]):
            start=c.copy();start[s]+=[dx,dy]
            def fun(v):
                trial=start.copy();trial[s]=v
                return -self.score(trial,ok)
            wp=minimize(fun,start[s],method='Nelder-Mead',options={'initial_simplex':start[s]+[[0.,0.],[.09,0.],[0.,.09]],'xatol':.002})
            start[s]=wp.x
            best.append((-wp.fun,start))
        return sorted(best,reverse=True,key=lambda a:a[0]),(x,y,score)
    def maxima(self,ids):
        ok=self.inside(ids)
        pcal,mc=self.peaks(ok&self.of('std'),1,limit=22.,step=.20)
        pscience,ms=self.peaks(ok&self.of('target'),limit=25.,step=.25)
        allp=[]
        def par(x):return -self.score(x,ok)
        for j,(v,x0) in enumerate(pcal[:8]):
            q,mp=self.peaks(ok&(~self.of('std')),0,x0,limit=18.,step=.30)
            if j==0:target=q;image=mp
            for _,x in q[:6]:
                res=minimize(par,x,method='L-BFGS-B',jac=lambda z:-self.diff(z,ok),
                    bounds=[(-28.,28.)]*4,options={'ftol':1.e-9})
                allp.append((-res.fun,res.x))
        aa=[]
        for v,k in sorted(allp,key=lambda a:-a[0]):
            if not aa or min(np.linalg.norm(k-x[1]) for x in aa)>.75:aa.append((v,k))
        return dict(std=pcal,rotation=pscience,fixed=target,joint=aa),[mc,ms,image]
def run(it):
    y=it%2;band=it//2
    a=get(y)
    lo,hi,normalized=[(2.04,2.41,True),(2.04,2.22,True),(2.22,2.41,True),(2.04,2.41,False)][band]
    tab=groups(y,a,lo=lo,hi=hi,normalized=normalized)
    if band==0:
        rows=[{k:v for k,v in r.items() if k not in ['Q','k','r']}|dict(zip(['tx','ty','cx','cy'],r['Q'])) for r in tab]
        save('cd_delays_%s'%y,rows)
    scan=Scans(tab)
    ids=SOURCES[y]+CAL[y]
    rows=[]
    opt=[None]+([i for i in ids if i in SOURCES[y] or y==0] if band==0 else [])
    for drop in opt:
        sel=[i for i in ids if i!=drop]
        ok=scan.inside(sel)
        results,maps=scan.maxima(sel)
        for name,peaks in results.items():
            for r,(val,x) in enumerate(peaks[:8]):
                ab=x[:2]+PUBLISHED[y];c=x[2:]+CAL0[y]
                at=x.copy();at[:2]=0.
                row=dict(epoch=y,variant=band,omit=drop,kind=name,rank=r+1,east=ab[0],north=ab[1],cal_east=c[0],cal_north=c[1],
                   dE=x[0],dN=x[1],distance=np.linalg.norm(x[:2]),score=val,target_score=scan.score(x,ok&~scan.of('std')),
                   at_published=scan.score(at,ok&~scan.of('std')),std_score=scan.score(x,ok&scan.of('std')))
                rows.append(row)
            print(y,band,drop,name,round(peaks[0][0],3),peaks[0][1].round(3),flush=True)
        if drop is None and band==0:
            np.savez_compressed(D/('cdmap_%s.npz'%y),**{str(i)+k:v for i,g in enumerate(maps) for k,v in zip(['x','y','f'],g)})
    save('cd_ranks_%s'%it,rows)
if __name__=='__main__':run(int(sys.argv[1]))
