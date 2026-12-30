"""Reintegrate nuisance velocities. Condition on imaged orbits and absolute astrometry.

The guide is a mixture of a blind period-eccentricity-phase scan, two
independent orbit histories, a circular scan and a defensive prior. It
defines a fully normalized histogram. Hold the guide fixed during the
evidence calculation and include the Jacobian for the velocity amplitudes.
"""
from velocity_integral import *
from rv_quadrature import Noise
from scipy.ndimage import gaussian_filter

class Adaptive(RVProposal):
    def __init__(self,m,g,fit,source,tau,random,settings='coarse'):
        start=time.time()
        super().__init__(m,fit,tau,.80)
        # Shift the phase to an information-weighted date. Integrate
        # the complete phase circle whether or not this guide is good.
        v=np.zeros(len(self.t))
        for ix,c in self.parts:v[ix]=np.diag(c)
        self.epoch=self.dt@v/v.sum()
        self.scale=1.12
        self.ndepth=dict(test=(5,10,4),coarse=(6,16,8),fine=(8,24,13),deep=(10,32,16))[settings]
        ne,na,q=self.ndepth
        nf=int(np.ceil(.099*np.ptp(self.t)*q))
        self.num=(nf,ne,na);self.u=np.linspace(0.,1.,ne+1)
        self.f=np.log(np.linspace(.001,.1,nf+1));self.dx=np.diff(self.f)
        self.base=np.broadcast_to(self.dx[:,None,None]/(np.log(100.)*ne*na),self.num).copy()
        freq=np.interp(self.f,self.edges,self.cdf)
        circular=np.broadcast_to(np.diff(freq)[:,None,None]/(ne*na),self.num)
        assert abs(self.base.sum()-1.)<1.e-10 and abs(circular.sum()-1.)<1.e-10
        post=np.zeros(self.num)
        for j in (1,3):
            H,R,W,_=reference(m,g,source,j)
            lp,_,e,_,_,_,ell=H[:,m.nw:m.nw+7].T
            phase=(ell/TWOPI+self.epoch*np.exp(-lp))%1.
            z=np.histogramdd(np.c_[-lp,e/.8,phase],bins=[self.f,self.u,np.linspace(0.,1.,na+1)],weights=W)[0]
            assert abs(z.sum()-1.)<1.e-7
            post+=z/2.
        # A separate coarse integration locates eccentric aliases which
        # may not have been sampled by either A or AB nested fit.
        N=self.base.size;raw=np.empty(N)
        offset=random.uniform(.22,.78,3)
        for k in range(0,N,1024):
            ix=np.arange(k,min(k+1024,N))
            h,b,c=np.unravel_index(ix,self.num)
            p=np.exp(-(self.f[h]+self.dx[h]*offset[0]))
            e=.8*(b+offset[1])/ne
            phi=TWOPI*((c+offset[2])/na-self.epoch/p)
            V=design_rv(self.dt,p,e,phi)
            A=self.coeffs(V)
            ll,x,y=power(A,tau)
            # Proposal-only regularizer, favoring the lower masses which
            # have more prior density per area in the velocity plane.
            raw[ix]=ll-.65*np.log1p((x*x+y*y)/max(.25,.20*tau)**2)
        self.maxkin=raw.max()
        R=raw.reshape(self.num)
        def blur(z,sd):
            w=gaussian_filter(z,sd,mode=('reflect','reflect','wrap'))
            return w/w.sum()
        def normalized(t):
            p=probability(t*R+np.log(self.base));return p
        self.prob=.20*self.base+.12*circular+.23*blur(post,[1.25,.85,.95])+.28*blur(normalized(.91),[.88,.65,.70])+.17*blur(normalized(.57),[1.8,.95,1.35])
        assert abs(self.prob.sum()-1.)<1.e-10 and (self.prob>=.20*self.base).all()
        self.c=np.r_[0.,np.cumsum(self.prob.ravel())];self.c[-1]=1.
        self.dt_guide=time.time()-start
    def sample(self,U):
        # Use the extra independent uniform for position inside the
        # selected frequency cell (avoids roundoff in narrow intervals).
        j=np.searchsorted(self.c,U[:,0],side='right')-1
        ix,b,c=np.unravel_index(j,self.num)
        lp=-self.f[ix]-U[:,1]*self.dx[ix];p=np.exp(lp)
        e=.80*(b+U[:,2])/self.num[1];ci=2.*U[:,3]-1.;node=TWOPI*U[:,4]
        phase=(c+U[:,5])/self.num[2]
        ell=TWOPI*((phase-self.epoch/p)%1.)
        rate=np.log(self.base.ravel()[j]/self.prob.ravel()[j])
        V=design_rv(self.dt,p,e,ell)
        G=self.coeffs(V);_,a,b=power(G,self.tau)
        L0=np.sqrt(G[0]+self.tau**-2);L1=G[1]/L0;L2=np.sqrt(G[2]+self.tau**-2-L1**2)
        L0/=self.scale;L1/=self.scale;L2/=self.scale
        z=ndtri(np.clip(U[:,7:9],1.e-14,1.-1.e-14))
        d=z[:,1]/L2;x=a+(z[:,0]-L1*d)/L0;y=b+d
        fac=speed(self.ma,p,ci);frac=.25
        u=U[:,6]<frac
        rad=fac[u]*MLO*np.exp(LOGM*U[u,7])
        x[u]=rad*np.sin(TWOPI*U[u,8]);y[u]=rad*np.cos(TWOPI*U[u,8])
        rad=np.hypot(x,y)
        d2=(L0*(x-a)+L1*(y-b))**2+(L2*(y-b))**2
        over=L0*L2*LOGM*rad**2*np.exp(-.5*d2)
        mass=rad/fac
        rate-=np.log(frac+(1.-frac)*over)
        assert rate.max()<=np.log(20.)+1.e-8
        rate[(mass<MLO)|(mass>MHI)]=-np.inf
        om=np.mod(np.arctan2(x,y),TWOPI)
        pos=np.c_[lp,np.log(np.maximum(mass,1.e-100)),e,ci,node,om,ell]
        # Signed stellar velocity of the proposed orbit at 1 solar mass.
        # Restoring the parent mass scales the whole velocity by M^(-2/3).
        dv=(V[:,:,0]*x[:,None]+V[:,:,1]*y[:,None])*self.ma**(2./3.)
        return pos,rate,dv,phase
def residual(m,X,j):
    h=HOSTS[j];n=m.nw+7*len(h)
    Y=np.asarray([m.d['yr']-m.predict(z[:n],h)[0][m.rcol] for z in X])
    for i in range(m.nj):
        k=m.d['ii']==i
        Y[:,k]-=Y[:,k].mean(1)[:,None]
    return Y
def evaluate(noise,Y,step=768):
    return np.vstack([noise.calc(Y[i:i+step]) for i in range(0,len(Y),step)])
def verify_noise(m,x,y,meta,n):
    # Compare at the original single jitter vector, with no extra effects.
    s=x[n:]
    obs=Noise(m.d,m.k,1,1,custom=False,red=s[3],jitter=s[6:6+m.nj]).calc(y[None])[0,0]
    target=-.5*(meta[16]+meta[19])
    return abs(obs-target)
def main(token,tag,order,kind,tau,nr,nj,n_sources=3):
    key,case=token.split('.')
    rep=int(os.environ['SLURM_ARRAY_TASK_ID'])
    src=rep%n_sources
    seed=int.from_bytes(hashlib.sha256(str(('integrate_noise',token,tag,rep)).encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    tic=time.time()
    m,g=loadmodel(key,case,src)
    fit=[reference(m,g,src,j) for j in (0,2)]
    noise=Noise(m.d,m.k,nr,nj);nt=len(noise.labels)
    fine=Noise(m.d,m.k,2*nr,2*nj)
    print(key,case,rep,kind,tau,nr,nj,seed,'n',m.nr,'begin',flush=True)
    prop=Adaptive(m,g,fit[0],src,tau,rng,kind)
    N=2**order;step=512
    stream=qmc.Sobol(9,scramble=True,seed=rng)
    h0=dict(key=key,case=case,hd=m.k,tag=tag,rep=rep,src=src,seed=seed,n=N,guide=kind,
           tau=tau,red=nr,jitter=nj,proposal_size=prop.base.size,proposal_time=prop.dt_guide,
           guide_peak=prop.maxkin,shift=prop.epoch)
    print(h0,flush=True)
    assert order>=10
    sets=[resamp(f[2],N,rng) for f in fit]
    n=m.nw;points=[];bases=[];old=[];cal=[];den=[];errs=[]
    for r,j in enumerate([0,2]):
        h=HOSTS[j];q=n+7*len(h)
        X,M,W,t=fit[r]
        ids,rev=np.unique(sets[r],return_inverse=True)
        y=residual(m,X[ids],j)
        l0=evaluate(noise,y)
        old.append((y,l0,rev))
        indices=rng.choice(len(ids),min(len(ids),16),replace=False)
        err=abs(l0[indices]-fine.calc(y[indices])).max()
        state=max(verify_noise(m,X[ids[k]],y[k],M[ids[k]],q) for k in indices)
        assert state<.00001,state
        errs.append([state,err,0.,0.,0.])
        # Including the effects of each velocity covariate both with
        # and without a stellar orbit prevents counting its evidence twice.
        norm=l0[rev]-l0[rev,:1]
        den.append(norm)
        for b,lab in enumerate(noise.labels):
            P=probability(norm[:,b]);pk=np.bincount(sets[r],weights=P)
            bases.append(dict(h0,label=lab,baseline=h or '0',ln=logsumexp(norm[:,b])-np.log(N),
                              ess=ess(pk),peak=max(pk)))
        print('base',h or '0',len(ids),time.time()-tic,errs[r],flush=True)
    for l in range(0,N,step):
        U=stream.random(step)
        zz,wt,dv,phase=prop.sample(U)
        yes=np.isfinite(wt);vals=np.full((2,step,nt),-np.inf)
        for r,j in enumerate([0,2]):
            h=HOSTS[j];q=n+7*len(h);y,v,rev=old[r]
            X,M,W,t=fit[r];ix=sets[r][l:l+step][yes]
            R=rev[l:l+step][yes];z=zz[yes]
            s=X[ix];full=np.c_[s[:,:n],z,s[:,n:]]
            obj,meta=m.batch(full,'A'+h)
            ok=obj>-1.e90
            if not ok.any():continue
            # Take the change of the full physical prior and all sky
            # measurements from the native model. Replace only the RV term.
            sky=meta[:,20]-M[ix,20]-.5*(meta[:,[14,15,17,18]]-M[ix][:,[14,15,17,18]]).sum(1)
            y1=y[R]-dv[yes]/M[ix,4:5]**(2./3.)
            u=noise.calc(y1)
            delta=sky[:,None]+u-v[R,:1]
            if l==0:
                np.testing.assert_allclose(m.batch(s,h)[0],M[ix,21],rtol=1.e-10,atol=1.e-6)
                for k in np.flatnonzero(ok)[:12]:
                    a=verify_noise(m,full[k],y1[k],meta[k],q+7)
                    b=check(m,z[k],s[k],j)
                    errs[r][2]=max(errs[r][2],a);errs[r][3]=max(errs[r][3],b)
            if l==0 or (l//step)%48==0:
                # Check both high-impact and typical likelihoods.
                active=np.flatnonzero(ok)
                high=active[np.argsort(-(delta[active,0]+wt[yes][active]))[:10]]
                near=active[delta[active,0]>-22.]
                select=np.unique(np.r_[high,near[:12]])
                more=fine.calc(y1[select])-fine.calc(y[R[select]])[:,:1]
                err=abs(more-(u[select]-v[R[select],:1]))
                errs[r][4]=max(errs[r][4],err.max())
            delta[~ok]=-np.inf
            vals[r,yes]=delta+wt[yes,None]
        points.append(np.c_[zz,phase,wt,vals.transpose(1,0,2).reshape(step,2*nt)])
        if l and (l//step)%128==0:print(l,time.time()-tic,errs,flush=True)
    T=np.vstack(points)
    emax=np.max(errs,axis=0)
    assert emax[0]<.00001 and emax[2]<.00001 and emax[3]<1.e-6,emax
    info=dict(h0,source_err=emax[0],source_quad=emax[1],target_err=emax[2],rv_err=emax[3],
              log_quad=emax[4],prior_norm=np.exp(logsumexp(T[:,8])-np.log(N)),
              prior_ess=ess(probability(T[:,8])),good=np.isfinite(T[:,8]).mean(),elapsed=time.time()-tic)
    print(info,flush=True)
    name='_'.join([key,case,tag,str(rep)])
    out=O/'rvq';out.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(out/(name+'.npz'),sample=T,labels=noise.labels,sets=sets,base=den)
    summarize(name,T,info,sets,den,bases,noise.labels,fit)

def summarize(name,T,info,sets,den,bases,labels,fit):
    rates=[];aliases=[];peak=[];bins=[]
    P=np.exp(T[:,0]);mass=np.exp(T[:,1]);e=T[:,2];ci=T[:,3];N=len(P)
    for r,link in enumerate(['A0','AB_B']):
        ix=sets[r];ma=fit[r][1][ix,4]
        K=speed(ma,P,ci)*mass/np.sqrt(1.-e**2)
        for b,label in enumerate(labels):
            y=T[:,9+r*len(labels)+b]
            num=logsumexp(y)-np.log(N);norm=logsumexp(den[r][:,b])-np.log(N)
            w=probability(y);par=np.bincount(ix,weights=w)
            logB=num-norm
            seg=logsumexp(y.reshape(16,-1),axis=1)-logsumexp(den[r][:,b].reshape(16,-1),axis=1)
            row=dict(info,link=link,label=label,ln=logB,numerator=num,denominator=norm,bf=np.exp(logB),
                     ess=ess(w),peak=w.max(),parent_ess=ess(par),parent_peak=par.max(),
                     blocks=seg.std(ddof=1)/4.,low=seg.min(),high=seg.max(),
                     drop=np.exp(logB)*(1.-w.max())*N/(N-1))
            for k,var in [('P',P),('mass',mass),('K',K),('e',e)]:
                for x,z in zip(('05','50','95'),quant(var,w,(.05,.50,.95))):row[k+x]=z
            rates.append(row)
            common=dict(seed=info['seed'],link=link,label=label)
            for k,(L,H) in enumerate([(10.,17.),(17.,19.),(19.,20.),(20.,30.),(30.,40.),(40.,60.),(60.,100.),
                                      (100.,150.),(150.,250.),(250.,338.),(338.,354.),(354.,380.),(380.,700.),(700.,1000.)]):
                sel=(P>=L)&(P<H)
                val=w[sel].sum()
                bins.append(dict(common,l=L,h=H,k=k,fraction=val,ess=ess(w[sel]) if val>0. else 0.))
            for k,i in enumerate(np.argsort(-w)[:12]):
                peak.append(dict(common,rank=k+1,parent=ix[i],weight=w[i],P=P[i],K=K[i],e=e[i],omega=T[i,5],
                       phase=T[i,6],mass=mass[i],ci=ci[i]))
            # Report nearby peaks in units of long-baseline cycles, using
            # a nonoverlapping selection to avoid duplicate aliases.
            if label=='nominal':
                span={'72946':8400.,'13724':8400.,'4747':10400.,'190406':13000.}.get(info['hd'],7000.)
                t=span/P
                edges=np.arange(np.floor(t.min())-1,np.ceil(t.max())+1,.18)
                hist=np.histogram(t,edges,weights=w)[0]
                middle=.5*(edges[1:]+edges[:-1])
                for k in range(12):
                    i=hist.argmax()
                    if hist[i]<.0001:break
                    h=abs(t-middle[i])<.45
                    aliases.append(dict(common,rank=k+1,span=span,period=span/middle[i],lo=span/(middle[i]+.45),
                            hi=span/(middle[i]-.45),prob=w[h].sum(),ess=ess(w[h]),e=quant(e[h],w[h],[.5])[0]))
                    hist[abs(middle-middle[i])<.9]=0.
            print(label,link,np.exp(logB),ess(w),max(w),ess(par),flush=True)
    for k,s in [('rate',rates),('base',bases),('alias',aliases),('peak',peak),('bins',bins)]:
        write('rvq_'+k+'_'+name,s)
if __name__=='__main__':
    _,token,tag,k,kind,tau,nr,nj=sys.argv
    main(token,tag,int(k),kind,float(tau),int(nr),int(nj))

