"""Kinematic two-orbit validation of two benchmark systems. The astrometric parallax is sampled conditionally."""
from direct import *
class Pair:
    def __init__(self,store,host,fit_data):
        anch=groups(read(D/'anchors.csv'),'host')[host]
        rows=groups(read(R/'rv_modes.csv'),'host')[host]
        self.rows=rows
        assert len(anch)==len(rows)==2
        tag=anch[0]['star'];star=int(tag)
        self.M=float(store.cal[star]['msun'])
        sky=self.sky=store.gaia(star)
        s=self.s=fit_data[tag+'_s']
        v=store.rvdata(star);rv=Fit(v,anch,float(store.cal[star]['jitter']))
        self.t=v['day'];self.t0=rv.t0
        self.rvQ=basis(rv.X/s[:,None])
        self.rv=project(self.rvQ,v['y']/s)
        self.A=basis(np.delete(sky.L,4,axis=1))
        self.y=project(self.A,sky.raw); self.pl=project(self.A,sky.L[:,4])
        self.dof=len(self.y)-self.A.shape[1]-1
        self.prior=rv.prior.reshape(2,5)
        self.cen=rv.z.reshape(2,5)
        self.lb=np.column_stack([rv.lo.reshape(2,5)[:,:2],np.tile([-.98,-.98,-np.inf,-4.4,-np.inf],(2,1))]).ravel()
        self.ub=np.column_stack([rv.hi.reshape(2,5)[:,:2],np.tile([.98,.98,np.inf,4.4,np.inf],(2,1))]).ravel()
        lp,lk,e,w,l=fit_data[tag+'_x'].reshape(2,5).T
        B=sky.vectors(np.exp(lp),e,w,l-w-C*self.t0/np.exp(lp))
        coeff=np.linalg.lstsq(B.transpose(0,2,1).reshape(len(B),-1),sky.data,rcond=None)[0].reshape(2,4)
        A=coeff[:,:2];a=np.linalg.norm(A,axis=1)
        ci=np.clip((A*coeff[:,2:]).sum(1)/np.maximum(a*a,1.e-12),-.94,.94)
        om=np.arctan2(A[:,1],A[:,0])
        self.init=np.column_stack([lp,lk,e*np.cos(w),e*np.sin(w),l,np.arctanh(ci),om])
    def arrays(self,X):
        s=self.sky
        rv=np.zeros((len(self.t),len(X)))
        al=np.zeros((len(s.day),len(X)))
        penalty=[]
        for j in range(2):
            lp,lk,ec,es,l,u,node=X[:,7*j:7*(j+1)].T
            p=np.exp(lp);K=np.exp(lk);e0=np.hypot(ec,es);e=np.minimum(e0,.98)
            w=np.arctan2(es,ec);phase=l-w-C*self.t0/p
            ci=np.tanh(u)
            rv+=K*orbital(self.t[:,None],p,e,w,phase)[2]
            x,y,_=orbital(s.day[:,None],p,e,w,phase)
            rho=K*p*86400.*np.sqrt((1-e*e)/(1.-ci**2))/(C*AU)
            al+=rho*((x*np.sin(node)+ci*y*np.cos(node))*s.s[:,None]+(x*np.cos(node)-ci*y*np.sin(node))*s.c[:,None])
            penalty.extend([(lp-self.cen[j,0])/self.prior[j,0],(lk-self.cen[j,1])/self.prior[j,1],
                             (e-self.cen[j,2])/self.prior[j,2],np.maximum(0.,e0-.98)*1.e3])
        r=self.rv[:,None]-project(self.rvQ,rv/self.s[:,None])
        col=self.pl[:,None]+project(self.A,s.whiten(al))
        a=np.sum(col**2,axis=0)
        plx=np.sum(col*self.y[:,None],axis=0)/a
        v=self.y[:,None]-col*plx
        return r,v,np.array(penalty),a,plx
    def residual(self,x):
        r,v,p,_,_=self.arrays(x[None,:])
        return np.r_[r[:,0],v[:,0],p[:,0]]
    def seed(self):
        # More than one angular starting direction guards against a reflected mode.
        trials=[];loc=np.array([5,6,12,13])
        for v in [None,(.5,.5),(-.5,-.5),(-.5,.5),(.5,-.5)]:
            zz=self.init.copy().ravel()
            if v is not None:zz[[5,12]]=v
            def angular(z):
                zz[loc]=z
                return self.residual(zz)
            s=least_squares(angular,zz[loc],bounds=(self.lb[loc],self.ub[loc]),ftol=1.e-7,max_nfev=40)
            zz[loc]=s.x
            trials.append((s.cost,zz.copy()))
        full=[]
        for _,z in sorted(trials,key=lambda u:u[0]):
            if full and min(np.linalg.norm(z[loc]-r.x[loc]) for r in full)<.15:continue
            out=least_squares(self.residual,z,x_scale='jac',bounds=(self.lb,self.ub),max_nfev=100,ftol=1.e-9)
            full.append(out)
            if len(full)>=3:break
        best=min(full,key=lambda r:r.cost)
        norm=np.diag(np.tile([.02,.20,.20,.20,.15,.4,.12],2))
        self.center=best.x.copy()
        self.cov=np.linalg.inv(best.jac.T@best.jac+norm)
        self.cov=(self.cov+self.cov.T)/2
        self.alt=min([v.cost-best.cost for v in full if v is not best]+[np.inf])
    def density(self,X):
        ids=[4,6,11,13]
        e=np.hypot(X[:,[2,9]],X[:,[3,10]])
        ok=(e<.98).all(1)&(X>self.lb).all(1)&(X<self.ub).all(1)&(abs(X[:,ids]-self.center[ids])<np.pi).all(1)
        l=np.full(len(X),-np.inf)
        if ok.any():
            a,b,c,d,plx=self.arrays(X[ok]);nu=24.
            extra=-.5*np.log(e[ok]**2+.015**2).sum(1)-2*np.log(np.cosh(X[ok][:,[5,12]])).sum(1)
            l[ok]=extra-.5*((a*a).sum(0)+(c*c).sum(0)+np.log(d)+(nu+self.dof)*np.log1p((b*b).sum(0)/nu))
        return l
    def estimate(self,seed,N=6144):
        g=rng('pairs',seed,self.rows[0]['host'])
        cen=self.center.copy();cov=self.cov.copy()
        for n in [1536,2048,N]:
            eps=g.normal(size=(n,14))@np.linalg.cholesky(cov).T/np.sqrt(g.chisquare(12,size=(n,1))/12.)
            pts=cen+eps
            proposal=-13.*np.log1p(np.sum((eps@np.linalg.inv(cov))*eps,axis=1)/12.)
            log=np.concatenate([self.density(x) for x in np.array_split(pts,max(1,n//256))])-proposal
            assert np.isfinite(log).any()
            w=np.exp(log-logsumexp(log));neff=1./(w@w)
            cen=w@pts
            cov=((pts-cen).T*w)@(pts-cen)*1.08+.04*self.cov
            cov=(cov+cov.T)/2
        m=self.M*(1.+.05*g.normal(size=n))
        # Carry the same draw of stellar mass and parallax into both components.
        from posteriors import save_draws,systematic,NDRAW
        sub=systematic(w,g,NDRAW//2)
        rvres,alres,pen,norm,plx=self.arrays(pts[sub])
        plx=plx+g.standard_t(24+self.dof,len(sub))*np.sqrt((24+np.sum(alres**2,axis=0))/(24+self.dof)/norm)
        self.samples=[]
        output=[]
        for k,r in enumerate(self.rows):
            self.samples.append(save_draws(pts[sub,k*7:k*7+7],m[sub],plx,self.t0,np.arange(len(sub))))
            lp,lk,ec,es,l,u,node=pts[:,k*7:k*7+7].T
            e=np.minimum(.98,np.hypot(ec,es))
            ci=np.tanh(u)
            q=fromK(np.exp(lp),m,np.exp(lk),e,ci)
            v=dict(host=r['host'],planet=r['planet'],seed=seed,proposals=n,ess=neff,max_weight=w.max(),
                alternate_cost=self.alt,passed=int(neff>=250 and max(w)<.035))
            for field,y in [('mass',q),('P',np.exp(lp)),('ecc',e),('inc',np.rad2deg(np.arccos(ci)))]:
                for lo,num in zip((16,50,84),qtile(y,w)):v[field+str(lo)]=num
            v.update(above20=w[q>=20].sum(),under5=w[q<5].sum())
            output.append(v)
        return output
def run():
    store=Store();fit=load(R/'rv_modes.npz')
    rows=[];start=time.monotonic()
    saved=[];bodies=[];field=load(R/'mass_samples.npz')['fields']
    for target in ['HD202206','HD168443','HD66428','HD30177']:
        a=[]
        pair=Pair(store,target,fit);pair.seed()
        for seed in [1,2]:
            tt=pair.estimate(seed)
            print(target,seed,[round(t['mass50'],3) for t in tt],round(tt[0]['ess']),round(time.monotonic()-start,1),flush=True)
            a.append(pair.samples)
            for row in tt:row['all_rv_modes_ok']=int(all(r['usable']=='1' for r in pair.rows))
            rows.extend(tt)
            save(R/'two_orbits.csv',rows)
        if all(r['passed'] and r['all_rv_modes_ok'] for r in rows[-4:]):
            saved.extend(np.concatenate(a,axis=2))
            bodies.extend(r['planet'] for r in pair.rows)
        np.savez_compressed(R/'two_orbits.npz',planet=np.array(bodies),samples=np.array(saved).astype('f4'),
            fields=np.r_[field.astype('U12'),np.array(['parallax'])])
if __name__=='__main__':run()
