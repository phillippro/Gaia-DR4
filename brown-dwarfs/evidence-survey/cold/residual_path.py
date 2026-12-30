"""Conditional integration of an additional star signal.

The initial measure is the full joint posterior of the established
orbit, or the zero-signal sky jitter posterior when it is absent.
Bridge to the new joint likelihood using reversible ensemble updates
at intermediate temperatures. Integrate stellar velocities at each
trial. The additional dark object on B uses an independent orbit.
"""
from starsmc import *
from inner_field import anchor,planet
from attach14 import velocities,inner_prediction,fromaligned
from singles import null
class Residual(Target):
    def __init__(self,key,case,frame,law,band,rg,rep):
        self.base=key not in ('w20','w25','w27','w32')
        if self.base:super().__init__(key,case,frame,'A',rg)
        else:
            self.key=key;self.case=case;self.frame=frame;self.rg=rg
            self.d=vf.dataset(key,case);self.h=build(key,frame)
            self.blocks=[[7],[8],[7,8]];self.periodic=[]
        self.flipok=False
        self.law=law;self.band=band;self.rep=rep
        self.b0=75. if key=='w02'else float(systems[key]['fiducial_B_jupiter'])
        self.flag=1 if self.base else 0
        self.maxwell=(key=='w14'or not self.base)and law=='planet'
        # Normalized star mass, then the seven orbital quantiles,
        # then a possible Maxwell-speed quantile, then the JD offsets.
        self.offset=18 if self.maxwell else 17
        self.dates=np.flatnonzero([r.get('timing','')=='JD_day' for r in self.d.rows])
        self.periodic.extend([13,15,16])
        self.bounded=[9,10,11,12,14]+list(range(17,self.offset+len(self.dates)))
        self.blocks.extend([[9],[10],[10,13],[10,13,16],[11,14],[12,13,16],[14,15],[13,16],[12,13],[14,15,16],list(range(10,self.offset))])
        if self.maxwell:self.blocks.append([11,17])
        if len(self.dates):self.blocks.extend([list(range(self.offset,self.offset+len(self.dates))),[10,13,16]])
        self.issue=0.;self.gap=0.
    def sample(self,n):
        rg=self.rg;k=self.key
        a=np.zeros((n,self.offset+len(self.dates)))
        if self.base:
            fn=fromaligned if k=='w14'else anchor
            v,self.unique,self.ess=fn(k,self.frame,self.case,self.rep,n,rg)
            x,z=v['x'],v['z']
            g=self.g
            p,e,t,w,K=x.T
            a[:,:7]=np.c_[np.log(p/g.p),rl.wrap(w+T*(g.epoch-t)/p-g.lam),e*np.cos(w),e*np.sin(w),np.log(K/g.k),z[:,6],rl.wrap(z[:,7])]
        else:
            z,ref,zero,dz,qr=null(self.h,rg.random(n))
            self.unique=len(np.unique(z[:,:2],axis=0));self.ess=n
            self.issue=max(qr,dz)
        a[:,7:9]=np.log(z[:,:2]/.006)/9.
        a[:,9:]=rg.random((n,a.shape[1]-9))
        for j in (13,15,16):a[:,j]=T*(a[:,j]-.5)
        if self.base:
            xx,zz=self.params(a)
            self.gap=max(abs(solve(self.h,zz,1)[:,0]-v['keep'][:,0]))
            assert self.gap<2.e-5,self.gap
        self.admit=np.mean(self.extra(a)[4])
        return a
    def extra(self,a):
        u=a[:,10:17].copy()
        u[:,[3,5,6]]=u[:,[3,5,6]]/T+.5
        ms=np.clip(.75+.06*ndtri(a[:,9]),.5,1.) if self.key=='w14'else starmass(self.key,a[:,9])
        if self.base:
            x,z=self.params(a)
            m=vf.mphys(x[:,0],x[:,1],x[:,4],ms,np.sqrt(1.-a[:,5]**2))[0]
        else:
            x=None;m=np.zeros(len(a))
            z=np.zeros((len(a),23));z[:,2]=z[:,9]=1.
            z[:,:2]=.006*np.exp(9.*a[:,7:9])
        admit=np.ones(len(a),bool)
        if self.maxwell:
            p=10.*30.**u[:,0]if self.band=='wide'else .5*80.**u[:,0]
            edge=.2*100.**u[:,1]*np.sqrt(2.*vf.gammaincinv(1.5,a[:,17]))
            e=u[:,2]*np.clip(1.-.006/np.cbrt(ms*(p/vf.Y)**2),.001,.70)
            mass,axis=vf.mphys(p,e,edge,ms)
            extra=np.c_[p/(1.-vf.LB),e,u[:,3]-.5,axis,2.*u[:,4]-1.,T*u[:,5],T*u[:,6]]
        elif self.law=='planet':extra,mass,admit=planet(u,x,m,ms,self.band=='wide')
        else:
            assert self.law=='mirror'
            extra,mass=inner(self.band,None,u,self.b0)
            extra[:,5]+=np.pi
        z[:,16:]=extra
        spec=velocities(extra)
        return x,z,spec,mass,admit,m,ms
    def evaluate(self,a):
        if self.base:p=self.g.logp(a[:,:5]/self.g.step)
        else:p=np.zeros(len(a))
        b=a[:,self.bounded+[7,8]]
        ok=np.isfinite(p)&(abs(a[:,5])<1.)&(b.min(1)>0.)&(b.max(1)<1.)
        p[~ok]=-np.inf
        ell=np.zeros(len(p))
        idx=np.flatnonzero(ok)
        d=self.d;t0=d.t
        for sect in vf.chunks(idx,1024):
            ii=idx[sect]
            x,z,spec,mass,admit,m,ms=self.extra(a[ii])
            obs=solve(self.h,z,self.flag)[:,0];changed=solve(self.h,z,self.flag+4)[:,0]
            if self.base:r=d.v-vf.rv(d.t,x)
            else:r=np.broadcast_to(d.v,(len(ii),d.n))
            if len(self.dates):
                assert not self.base
                t=np.broadcast_to(t0,r.shape).copy();t[:,self.dates]+=a[ii,self.offset:]-.5
                r=r-(t-t0)*d.acc/vf.Y;d.t=t
            shift=inner_prediction(d,spec)
            d.t=t0
            l0=d.loglike(r)+obs
            p[ii]+=l0
            ell[ii]=d.loglike(r-shift)+changed-l0
        assert np.isfinite(ell).all()
        return p,ell
    def wrap(self,a):
        if not self.base:a[:,:7]=0.
        return super().wrap(a)
    def result(self,a,meta,path,name):
        x,z,spec,mass,admit,m,ms=self.extra(a)
        h=self.h
        obs=solve(h,z,self.flag+4)
        qr=checks(h,z,obs,self.flag+4)
        vel=checkrv(spec[:8],z[:8,16:])
        f=self.flag+6
        rg=self.rg
        disp=[];par=0.
        for j in range(6):
            sat,mb=inner(self.band,None,rg.random((len(a),7)),self.b0)
            z[:,9:16]=sat
            direct=solve(h,z,f)
            z[:,14]+=np.pi
            alt=solve(h,z,f)
            if j==0:
                qr=max(qr,checks(h,z,alt,f))
                par=max(abs(check.matrix(z[i,9:16])[:2]+check.matrix(sat[i])[:2]).max()for i in range(9))
            disp.append(np.logaddexp(alt[:,0],direct[:,0])-np.log(2.)-obs[:,0])
        assert max(qr,par,self.issue)<2.e-5 and vel<.001,(qr,vel,par,self.issue)
        disp=logsumexp(disp,0)-np.log(len(disp))
        w=np.full(len(a),1./len(a));q=vf.norm(disp)
        r=dict(**meta,unique=self.unique,ess_anchor=self.ess,gap=self.gap,qr=qr,velocity=vel,parity=par,rule=self.issue,
              add_B=vf.logmean(disp),B_ess=1./(q@q),B_peak=max(q),admit_prior=self.admit,admit=admit.mean())
        if self.admit>0. and sum(admit)>0:
            r['screen_Z']=r['Z']+np.log(admit.mean()/self.admit)
            r['screen_B']=vf.logmean(disp[admit])
        for k,v in [('period',spec[:,0]),('K',spec[:,4]),('e',spec[:,1]),('massscale',mass),('cos',z[:,20]),('alpha',z[:,19]*obs[:,1]),('ja',z[:,0]),('jb',z[:,1])]:
            vf.qstats(r,k,v,w)
        if x is not None:
            for k,v in [('P0',x[:,0]),('m0',m),('e0',x[:,1])]:vf.qstats(r,k,v,w)
        # Group the aliases using one resolution element of either the
        # complete time baseline or 2000 days, whichever is longer.
        freq=1./spec[:,0];width=1./max(np.ptp(self.d.t),2000.)
        retain=np.ones(len(a),bool)
        lab=[]
        for i in range(10):
            if not retain.any():break
            s=np.sort(freq[retain]);u=np.searchsorted(s,s+width)-np.arange(len(s))
            j=np.argmax(u)
            idx=retain&(freq>=s[j])&(freq<s[j]+width)
            k=1./np.median(freq[idx])
            ra=dict(**meta,order=i+1,center=k,power=idx.mean(),e=np.median(spec[idx,1]),K=np.median(spec[idx,4]),screen=admit[idx].mean())
            if i==0:r.update(mode=k,mode_fraction=idx.mean())
            lab.append(ra);retain[idx]=False
        vf.save(path/('mode_'+name+'.csv'),lab)
        vf.save(path/('fit_'+name+'.csv'),[r])
        print(name,'logZ',r['Z'],'mode',r['mode'],r['mode_fraction'],'ab',r['add_B'],'time',r['sec'],flush=True)
        return dict(z=z[:,:9],spec=spec,massscale=mass,admit=admit,b=disp,star=ms,m0=m)
def run(tag,config,rep,power,ngen):
    key,case,frame,law,band=config.split('/')
    seed=vf.nums(f'cond_smc{tag}_{config}_{rep}_{power}_{ngen}');rg=np.random.default_rng(seed)
    t=Residual(key,case,frame,law,band,rg,rep)
    a,Z,log=temper(t,1<<power,ngen)
    lab=config.replace('/','_')+'_'+str(rep)
    base=dict(key=key,rv=case,frame=frame,law=law,band=band,rep=rep,seed=seed,N=len(a),sweeps=ngen,steps=len(log),
              min_acc=min(r['acceptance']for r in log),mean_acc=np.mean([r['acceptance']for r in log]),parents=log[-1]['unique'],Z=Z,sec=log[-1]['seconds'])
    path=vf.OUT/tag;path.mkdir(exist_ok=True,parents=True)
    store=vf.STORE/tag;store.mkdir(exist_ok=True,parents=True)
    vf.save(path/('stages_'+lab+'.csv'),log)
    result=t.result(a,base,path,lab)
    np.savez_compressed(store/(lab+'.npz'),a=a,**result)
if __name__=='__main__':
    tag,cfg,power,ngen=sys.argv[1:5];i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));a=cfg.split(',');rep,j=divmod(i,len(a))
    run(tag,a[j],rep,int(power),int(ngen))
