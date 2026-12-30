"""Replace or supplement a measured acceleration by a Kepler orbit.

In the A model the outer body orbits the stellar binary barycentre
(Jacobi coordinates). Its motion shifts the primary velocity and
position. In the B control change the sign of the same sky signal
and omit its contribution to the primary spectrograph. A second
pair of priors is defined by a physical, dark object around B.
"""
from residual_path import *
from old13 import match,exact,verify
class Long(Residual):
    def __init__(self,key,case,frame,setup,law,rg,rep):
        super().__init__(key,case,frame,'planet','wide',rg,rep)
        self.name=law;self.dest=setup
        self.host=law.split('-')[0];self.satellite=self.host in ('B','AC')
        self.on_A=self.host in ('A','AC')
        self.mask=5 if self.on_A else 3
        assert self.host in ('A','B','AC','BC')
        assert self.base and len(self.dates)==0 and self.offset==17
        self.g1=build(key,setup)
        self.p0,self.p1=(700.,36525.) if key=='w13'else (3000.,60000.)
        if 'very'in law:self.p1*=3.
        if 'short'in law:self.p0,self.p1=150.,3000.
        self.mm=(.3,500.)
        if 'planet'in law:self.mm=(.3,13.)
        if 'bd'in law:self.mm=(13.,80.)
        if 'star'in law:self.mm=(80.,500.)
        if self.satellite:self.mm=(.001*self.b0,.1*self.b0)
        self.emax=.8 if 'lowe'not in law else .30
        self.slow='novel'in law
        self.blocks.extend([[10,11],[10,11,12],[11,12,13,16],[10,11,13,14,15,16],[13,14,15,16],[0,1,2,3,4,5,6],[7,10,11,12,13,14,15,16]])
    def extra(self,a):
        x,z=self.params(a)
        ms=starmass(self.key,a[:,9])
        m=vf.mphys(x[:,0],x[:,1],x[:,4],ms,np.sqrt(1.-a[:,5]**2))[0]
        p=self.p0*(self.p1/self.p0)**a[:,10]
        mass=self.mm[0]*(self.mm[1]/self.mm[0])**a[:,11]
        e=self.emax*a[:,12]
        ref=ms+m/J if not self.satellite else self.b0/J+np.zeros(len(a))
        axis=np.cbrt((ref+mass/J)*(p/Y)**2)
        alpha=mass/(ref*J+mass)*axis
        X=np.c_[p/(1.-vf.LB),e,a[:,13]/T,alpha,2.*a[:,14]-1.,a[:,15],a[:,16]]
        z[:,16:]=X;z[:,9:16]=X;z[:,14]+=np.pi
        v=velocities(X)
        # Compute the corresponding masses for the SAME sky ellipse.
        asrc=vf.mphys(p,e,v[:,4],ms+m/J,np.sqrt(1.-X[:,4]**2))[0]
        a0=np.cbrt((ms+m/J)*(x[:,0]/vf.Y)**2)
        a1=np.cbrt((ms+(m+asrc)/J)*(p/vf.Y)**2)
        admit=a1*(1.-e)>5.*a0*(1.+x[:,1])
        return x,z,v,mass,admit,m,ms
    def evaluate(self,a):
        p=self.g.logp(a[:,:5]/self.g.step)
        b=a[:,self.bounded+[7,8]]
        good=np.isfinite(p)&(abs(a[:,5])<1.)&(b.min(1)>0.)&(b.max(1)<1.)
        p[~good]=-np.inf
        idx=np.flatnonzero(good);ll=np.zeros(len(a));d=self.d
        for sect in vf.chunks(idx,1024):
            ii=idx[sect]
            x,z,v,mass,admit,m,ms=self.extra(a[ii])
            L=solve(self.h,z,1)[:,0]
            J1=solve(self.g1,z,self.mask)[:,0]
            r=d.v-vf.rv(d.t,x)
            base=d.loglike(r);p[ii]+=L+base
            if self.on_A and not self.slow:
                # At P >= 150 days the short exposures change an
                # individual prediction negligibly. Check this below.
                ll[ii]=d.loglike(r-vf.rv(d.t,v))-base+J1-L
            else:ll[ii]=J1-L
        assert np.isfinite(ll).all()
        return p,ll
    def sample(self,n):
        # Uniform orbital quantiles, translated to angular coordinates
        # by Residual.sample. A full redraw of the external mass prior.
        a=super().sample(n)
        u=self.rg.random((1<<15,7));f=a[self.rg.integers(n,size=len(u))].copy()
        f[:,10:]=u
        for j in [13,15,16]:f[:,j]=T*(f[:,j]-.5)
        self.admit=self.extra(f)[4].mean()
        return a
    def result(self,a,Z,meta,path,name):
        g=self.g1;d=self.d
        x,z,spec,mass,admit,m,ms=self.extra(a)
        n=len(a);obs=solve(g,z,self.mask)
        qr=verify(g,z,self.mask,obs)
        vel=checkrv(spec[:12],z[:12,16:])
        parity=max(np.max(abs(check.matrix(q[16:])[:2]+check.matrix(q[9:16])[:2]))for q in z[:12])
        exposure=np.max(abs(inner_prediction(d,spec[:100])-vf.rv(d.t,spec[:100])))
        assert parity<1.e-10 and vel<.0001 and exposure<.01,(parity,vel,exposure)
        p,e,t,w,K=spec.T
        ci=z[:,20];si=np.sqrt(1.-ci*ci)
        ma=vf.mphys(p,e,K,ms+m/J,si)[0];mb=vf.mphys(p,e,K,self.b0/J,si)[0]
        assert np.max(abs(mass/(mb if self.satellite else ma)-1.))<1.e-7
        axis=np.cbrt((ms+(m+ma)/J)*(p/Y)**2)
        a0=np.cbrt((ms+m/J)*(x[:,0]/Y)**2)
        guard=(1.-e)*axis/(a0*(1.+x[:,1]))
        gap=(np.arange(n)+.5)/n
        tnew=np.array([2457936.875,2461407.,2461772.])
        delta=vf.rv(vf.tdb(tnew),spec)
        alpha=z[:,19]*obs[:,1]
        vals={'P':p,'K':K,'e':e,'mA':ma,'mB':mb,'alpha':alpha,'ainner':a0,'axis':axis,'ratio':guard,
              'ja':z[:,0],'jb':z[:,1],'pi':obs[:,1],'m0':m,'P0':x[:,0],'i':np.degrees(np.arccos(-ci)),
              'delta_v':delta[:,1]-delta[:,0],'slope28':delta[:,2]-delta[:,1]}
        alt={'none':np.zeros(n)}
        if self.key in ('w13','w03'):
            for cat,sig,mean in [('T2',3.,True),('T2',8.,True),('T2',14.,True),('T1',1.5,True),('T1',4.,True),('T1',8.,True),('T2',3.,False)]:
                h=match(build(self.key,self.dest),cat,sig,mean)
                f=exact(h,z,self.mask)
                qr=max(qr,verify(h,z,self.mask,f))
                alt[cat+'_'+str(sig)+('' if mean else '_inst')]=f[:,0]-obs[:,0]
        more={}
        # Conditional addition of a second object on B. No frequency
        # or phase is shared with the orbit of the stellar binary.
        if self.on_A:
            for band in ['short','wide']:
                zs=z.copy();samples=[]
                for j in range(5):
                    zs[:,9:16]=inner(band,None,self.rg.random((n,7)),self.b0)[0]
                    pos=solve(g,zs,7)
                    zs[:,14]+=np.pi
                    neg=solve(g,zs,7)
                    if j==0:qr=max(qr,verify(g,zs,7,neg))
                    samples.append(np.logaddexp(pos[:,0],neg[:,0])-np.log(2.)-obs[:,0])
                more[band]=logsumexp(samples,0)-np.log(len(samples))
        rows=[];bins=[]
        for cat,L in alt.items():
            wt=vf.norm(L)
            r=dict(**meta,catalog=cat,logz=Z+vf.logmean(L),base=Z,predict=vf.logmean(L),ess=1./(wt@wt),peak=max(wt),
                   ess_anchor=self.ess,unique=self.unique,gap=self.gap,qr=qr,velocity=vel,parity=parity,exposure=exposure,
                   Plo=self.p0,Phi=self.p1,elo=0.,ehi=self.emax,Mlo=self.mm[0],Mhi=self.mm[1],B0=self.b0,
                   guard_prior=self.admit,guard=wt@admit,planet=wt@(ma<13.),bd=wt@((ma>=13.)&(ma<80.)),star=wt@(ma>=80.))
            if self.admit>0. and r['guard']>0.:r['screen_Z']=r['logz']+np.log(r['guard']/self.admit)
            for k,u in vals.items():vf.qstats(r,k,u,wt)
            rows.append(r)
            # With Tycho on A the minuscule B effect reported here
            # uses a Gaia-only sky ratio. Restrict it to matched data.
            if cat=='none':
                for label,v in more.items():
                    w2=vf.norm(v)
                    r['B_'+label]=vf.logmean(v);r['ess_'+label]=1./(w2@w2)
            for lo,hi in [(.3,13.),(13.,80.),(80.,500.)]:
                u=(ma>=lo)&(ma<hi)
                massprior=max(0.,np.log(min(hi,self.mm[1])/max(lo,self.mm[0]))/np.log(self.mm[1]/self.mm[0]))
                if self.satellite or massprior<=0.:continue
                take=wt@u
                xx=dict(**meta,catalog=cat,lo=lo,hi=hi,npost=u.sum(),prior=massprior,post=take)
                if take>0.:
                    pr=wt[u]/take
                    xx.update(logz=r['logz']+np.log(take/massprior),ess=1./(pr@pr),guard=pr@admit[u])
                    for lab in ['P','mA','slope28']:vf.qstats(xx,lab,vals[lab][u],pr)
                bins.append(xx)
        F=lambda q:list(dict.fromkeys(k for r in q for k in r))
        vf.save(path/('fit_'+name+'.csv'),rows,F(rows))
        if bins:vf.save(path/('bins_'+name+'.csv'),bins,F(bins))
        print(name,'lnZ',Z,'P,m,A,guard',rows[0]['P50'],rows[0]['mA50'],rows[0]['alpha50'],rows[0]['guard'],
              'T1',[(r['catalog'],round(r['predict'],3))for r in rows],flush=True)
        return dict(z=z,x=x,spec=spec,mass=mass,ma=ma,mb=mb,ms=ms,m0=m,axis=axis,guard=guard,obs=obs,**alt,**more)
def run(tag,config,rep,power,ngen):
    key,case,frame,dest,law=config.split('/')
    seed=vf.nums(f'longcomp{tag}_{config}_{rep}_{power}_{ngen}');rg=np.random.default_rng(seed)
    t=Long(key,case,frame,dest,law,rg,rep)
    a,Z,log=temper(t,1<<power,ngen)
    lab=config.replace('/','_')+'_'+str(rep)
    r=dict(key=key,rv=case,frame=frame,dest=dest,law=law,rep=rep,seed=seed,N=len(a),sweeps=ngen,steps=len(log),
              min_acc=min(r['acceptance']for r in log),mean_acc=np.mean([r['acceptance']for r in log]),parents=log[-1]['unique'],sec=log[-1]['seconds'])
    path=vf.OUT/tag;path.mkdir(exist_ok=True,parents=True)
    store=vf.STORE/tag;store.mkdir(exist_ok=True,parents=True)
    vf.save(path/('stages_'+lab+'.csv'),log)
    result=t.result(a,Z,r,path,lab)
    np.savez_compressed(store/(lab+'.npz'),a=a,**result)
if __name__=='__main__':
    tag,cfg,power,ngen=sys.argv[1:5];i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));a=cfg.split(',');rep,j=divmod(i,len(a))
    run(tag,a[j],rep,int(power),int(ngen))
