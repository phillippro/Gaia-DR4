"""Simultaneous epoch fits on selected benchmark orbits. Exact Keplerian for the focal orbit.
Other measured signals enter as local linear nuisance directions, never as extra draws of the same data.
"""
from rvfit import *
from scipy.special import logsumexp
from scipy.stats import multivariate_t
from scipy.optimize import least_squares
import argparse,time
BENCH=['HD224538','HD217786','HD222582','HD168443','HD202206','HD39091','HD221287','HIP2247','HD13931','HD213240']
class Direct:
    def __init__(self,st,modes,rvt,anchors,host,catalog,grid,extra=0.,hip=True,orbit=None):
        family=modes[host]
        row=next(a for a in family if a['role']!='nuisance' and int(a['usable']) and (orbit is None or orbit==a['planet']))
        tag=row['star'];i=int(tag)
        self.ms=float(st.rows[i]['msun'])
        self.host=host;self.key=row['planet'];self.row=row
        v=st.rvdata(i)
        opt=Fit(v,anchors[host],float(st.cal[i]['jitter']))
        self.s=rvt[tag+'_s']
        self.t=v['day'];self.t0=opt.t0
        self.sky=sky=st.gaia(i,with_hip=hip,floor=.10 if extra else .05,extra=extra)
        slot=int(row['slot'])
        self.xidx=np.s_[5*slot:5*slot+5]
        here=np.arange(5*slot,5*slot+5)
        x0=rvt[tag+'_x'];sibling=np.setdiff1d(np.arange(len(x0)),here)
        signals,J=model(opt.t,x0)
        others=signals.sum(1)-signals[:,slot]
        # Marginalize the other planets' local RV covariance by augmenting the design with the same weak regularizer.
        lin=np.c_[opt.X,J[:,sibling]]/self.s[:,None]
        if len(sibling):
            reg=np.zeros((len(sibling),lin.shape[1]))
            reg[:,opt.X.shape[1]:]=np.diag(1./opt.prior[sibling])
            lin=np.vstack([lin,reg])
        self.Q=basis(lin)
        self.yr=project(self.Q,np.r_[(v['y']-others)/self.s,np.zeros(len(sibling))])
        self.extra=len(sibling);self.nrv=len(v['y'])
        acols=[np.delete(sky.L,4,axis=1)]
        for oth in family:
            if oth==row:continue
            P,K,E,W,ph=[float(oth[v]) for v in ('p','K','e','w','phase')]
            size=sky.plx*K*P*86400*np.sqrt(1.-E**2)/(C*AU)
            if size>.006:
                acols.append(sky.whiten(sky.vectors(P,E,W,ph,whiten=False)[:,:,0]))
        self.A=basis(np.column_stack(acols))
        self.y=project(self.A,sky.raw)
        self.col=project(self.A,sky.L[:,4])
        self.nd=len(self.y)-self.A.shape[1]-1
        self.ydof=len(self.yr)-self.Q.shape[1]
        self.cen=opt.z[self.xidx];self.sig=opt.prior[self.xidx]
        self.lb=opt.lo[self.xidx];self.ub=opt.hi[self.xidx]
        self.minvec=np.r_[self.lb[:2],-.98,-.98,-np.inf,-4.5,-np.inf]
        self.maxvec=np.r_[self.ub[:2],.98,.98,np.inf,4.5,np.inf]
        lp,lk,e,w,longitude=x0[self.xidx]
        k=int(catalog[self.key]['key'])
        init=grid['unfiltered'][k]
        om=init[7]
        # Start at the dominant node, then check the reflected and near-edge-on modes.
        cc=np.abs(np.angle(np.exp(1j*(om[:,None]-om[None,::16]))))
        node=om[np.argmin(np.median(cc,axis=1))]
        z=np.median(np.arctanh(init[6]))
        self.initial=np.array([lp,lk,e*np.cos(w),e*np.sin(w),longitude,z,node])
        self.sx=np.r_[max(.00005,float(row['dp'])/float(row['p'])),.08,.10,.10,.10,.35,.35]
    def residuals(self,X):
        lp,lk,ec,es,l,u,node=X.T
        K=np.exp(lk);p=np.exp(lp);ci=np.tanh(u)
        w=np.arctan2(es,ec)
        r=np.hypot(ec,es);e=np.minimum(.98,r)
        ph=l-w-C*self.t0/p
        rv=K*orbital(self.t[:,None],p,e,w,ph)[2]
        if self.extra:
            rv=np.vstack([rv/self.s[:,None],np.zeros((self.extra,len(X)))])
        else:rv/=self.s[:,None]
        vr=self.yr[:,None]-project(self.Q,rv)
        s=self.sky
        xx,yy,_=orbital(s.day[:,None],p,e,w,ph)
        # The orbital angular displacement scales exactly with parallax, including the Hipparcos term.
        al=(xx*np.cos(node)-yy*ci*np.sin(node))*s.c[:,None]+(xx*np.sin(node)+yy*ci*np.cos(node))*s.s[:,None]
        rho=K*p*86400.*np.sqrt((1.-e**2)/(1.-ci**2))/(C*AU)
        par=self.col[:,None]+project(self.A,s.whiten(al*rho))
        norm=np.sum(par**2,axis=0)
        plx=np.sum(par*self.y[:,None],axis=0)/norm
        va=self.y[:,None]-par*plx
        penalties=np.stack([(lp-self.cen[0])/self.sig[0],(lk-self.cen[1])/self.sig[1],(e-self.cen[2])/self.sig[2],
                     np.maximum(r-.98,0.)*1e3])
        return vr,va,penalties,plx,norm
    def residual(self,x):
        vr,va,pr,_,_=self.residuals(x[None,:])
        return np.concatenate([vr[:,0],va[:,0],pr[:,0]])
    def density(self,x):
        valid=np.all(x>self.minvec,axis=1)&np.all(x<self.maxvec,axis=1)
        e=np.hypot(x[:,2],x[:,3])
        valid&=(e<.98)
        # Restrict this validation to one local angular copy. Longitude and node each have period 2 pi.
        valid&=np.all(abs(x[:,[4,6]]-self.best[None,[4,6]])<np.pi,axis=1)
        ll=np.full((len(x),5),-np.inf)
        if not valid.any():return ll
        vr,va,pr,plx,norm=self.residuals(x[valid])
        nu=24
        ra=np.sum(va**2,axis=0)
        rr=np.sum(vr**2,axis=0)
        # Flat in parallax over its support, multiplicative AL scale integrated analytically.
        # Moderate the eccentricity-vector Jacobian only in the near-circular core.
        log=-.5*(rr+np.sum(pr**2,axis=0)+np.log(norm)+(nu+self.nd)*np.log1p(ra/nu))
        log-=.5*np.log(e[valid]**2+.015**2)+2.*np.log(np.cosh(x[valid,5]))
        ll[valid]=np.column_stack([log,plx,norm,ra,rr])
        return ll
    def optimum(self):
        results=[]
        for u,om in ((self.initial[5],self.initial[6]),(-self.initial[5],self.initial[6]+np.pi),(0.,self.initial[6])):
            init=self.initial.copy();init[5:]=u,om
            v=least_squares(self.residual,init,bounds=(self.minvec,self.maxvec),x_scale=self.sx,max_nfev=140,
                            ftol=3.e-10,xtol=1.e-11)
            results.append(v)
        x=min(results,key=lambda v:v.cost)
        self.best=x.x
        precise=x.jac.T@x.jac+np.diag([.01,.1,1.,1.,.1,.6,.6])
        self.cov=np.linalg.inv(precise)
        self.cov=.5*(self.cov+self.cov.T)
        self.cost=x.cost
        return x
    def recover(self,seed,N=6144,defensive=False):
        g=rng('direct-MC',self.host,seed)
        center=self.best.copy()
        cov=self.cov*1.1
        ess=[]
        for j in range(3):
            n=N if j==2 else max(1024,N//3)
            z=g.normal(size=(n,len(center)))
            shift=z@np.linalg.cholesky(cov).T/np.sqrt(g.chisquare(8,size=(n,1))/8.)
            x=center+shift
            logproposal=-.5*(8+len(center))*np.log1p(np.sum((shift@np.linalg.inv(cov))*shift,axis=1)/8.)
            if defensive:
                # A defensive mixture covers tails along the poorly determined e/phase direction.
                from scipy.special import gammaln
                components=[(.62,center,cov,8),(.20,center,cov*3,5),(.18,self.best,self.cov*5,4)]
                x=[]
                choices=g.choice(len(components),n,p=[o[0] for o in components])
                for idx,(_,m,C0,df) in enumerate(components):
                    count=sum(choices==idx)
                    x.append(m+(g.normal(size=(count,len(center)))@np.linalg.cholesky(C0).T)/
                                       np.sqrt(g.chisquare(df,size=(count,1))/df))
                x=np.vstack(x)
                terms=[];d=len(center)
                for pr,m,C0,df in components:
                    norm=np.log(pr)+gammaln(.5*(df+d))-gammaln(.5*df)-.5*(d*np.log(df*np.pi)+np.linalg.slogdet(C0)[1])
                    terms.append(norm-.5*(df+d)*np.log1p(np.sum(((x-m)@np.linalg.inv(C0))*(x-m),axis=1)/df))
                logproposal=logsumexp(np.vstack(terms),axis=0)
            target=np.vstack([self.density(x[k:k+384]) for k in range(0,len(x),384)])
            ratio=target[:,0]-logproposal
            assert np.isfinite(ratio).any(), self.host
            prob=np.exp(ratio-logsumexp(ratio))
            ess.append(1./(prob@prob))
            center=prob@x
            cov=((x-center).T*prob)@(x-center)
            cov=cov*1.12+.06*self.cov
            cov=.5*(cov+cov.T)
        lp,lk,ec,es,l,u,om=x.T
        p=np.exp(lp);e=np.minimum(.98,np.hypot(ec,es))
        m=self.ms*np.maximum(.5,1.+.05*g.normal(size=n))
        ci=np.tanh(u)
        valid=prob>1.e-15
        q=fromK(p[valid],m[valid],np.exp(lk[valid]),e[valid],ci[valid])
        inc=np.rad2deg(np.arccos(ci[valid]))
        plx,norm,ra,rr=target[valid,1:].T
        plx+=g.normal(size=len(plx))*np.sqrt((24+ra)/(24+self.nd)/norm)
        rec=dict(host=self.host,planet=self.key,seed=seed,proposals=n,ess=ess[-1],ess_fraction=ess[-1]/n,
                 maximum_weight=max(prob),dof_sky=self.nd,dof_rv=self.ydof,visits=self.sky.n,nights=self.nrv,hip=int(self.sky.h))
        rows=[]
        for k,val in [('q',q),('p',p[valid]),('e',e[valid]),('incl',inc),('parallax',plx),
                         ('rv_red',rr/max(1,self.ydof-5)),('sky_red',ra/max(1,self.nd-2))]:
            for f,v in zip((16,50,84),qtile(val,prob[valid])):
                rec[k+str(f)]=v
            rows.append(val)
        rec['prob_5_20']=sum(prob[valid][(q>=5.)&(q<20.)])
        rec['nonlinear_rv_ok']=int(ess[-1]>=250 and max(prob)<.035)
        self.draws=(x[valid],m[valid],plx,prob[valid])
        return rec,np.column_stack(rows+[prob[valid]])

def run(hosts=None,n=6144,outdir=R,kind='base',defensive=False):
    store=Store();modes=groups(read(R/'rv_modes.csv'),'host')
    data=load(R/'rv_modes.npz');anchors=groups(read(D/'anchors.csv'),'host')
    grid=load(R/'mass_samples.npz')
    cat=by(read(R/'masses.csv'),'planet')
    start=time.monotonic();out=[];check=[]
    outdir.mkdir(exist_ok=True,parents=True)
    for host in hosts or BENCH:
        obj=Direct(store,modes,data,anchors,host,cat,grid,extra=.05 if kind=='soft' else 0.,hip=kind!='gaia')
        opt=obj.optimum()
        u=cat[obj.key]
        med=[]
        for j in [11,19]:
            r,s=obj.recover(j,N=n,defensive=defensive)
            out.append(r);med.append(r['q50'])
            print(host,j,round(r['q50'],2),round(r['ess']),round(r['maximum_weight'],4),round(time.monotonic()-start,1),flush=True)
        check.append(dict(host=host,planet=obj.key,grid_flag=u['ast_flag'],grid_q50=u['raw_q50'],adopted=u['q50'],
             rep1=med[0],rep2=med[1],difference=abs(med[1]-med[0]),min_ess=min(v['ess'] for v in out[-2:]),
             passed=int(all(v['nonlinear_rv_ok'] for v in out[-2:]) and abs(med[1]-med[0])<.03*np.mean(med))))
        save(outdir/('direct_'+kind+'.csv'),out)
        save(outdir/('direct_checks_'+kind+'.csv'),check)
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--defensive',action='store_true')
    cli.add_argument('--hosts',nargs='+');cli.add_argument('--n',type=int,default=6144)
    cli.add_argument('--outdir',type=Path,default=R);cli.add_argument('--kind',choices=['base','soft','gaia'],default='base')
    run(**vars(cli.parse_args()))
