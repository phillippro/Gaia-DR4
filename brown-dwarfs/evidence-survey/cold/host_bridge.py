"""Re-fit the outer orbit and a possible planet on A2 together.

An SMC path starts with a new importance integral in the 8-dimensional
state of A. Its endpoint allows an A2 signal. Both ends are restricted
to exactly the same joint prior domain in all 15 coordinates, including
the outer pericentre screen. The earlier-flux and B data are included
once, by endpoint integration. No cached parent orbits or weights.
"""
from rate_arc import Rate,prior,elements,norm,predict,host,Spectrum,WIN,save,calibrate_posterior
from host_signal import Joint,params,vector,orbit,copy_orbit,Y,J,RJ,Companion
from host_adaptive import formal,weights
from dual_series import terms,Single
import mass_light as light
from functools import lru_cache
light.observed=lru_cache(None)(light.observed)
from ao_motion import qstats
from types import SimpleNamespace
from scipy.special import gammaln,ndtri,gammaincinv,logsumexp
from scipy.stats import qmc
from itertools import product
import numpy as np
import sys,os,zlib,time
LOG=np.log(600.)
BANDS=dict(all=[(.5,300.)],short=[(76.,86.)],long=[(152.,169.)],other=[(.5,76.),(86.,152.),(169.,300.)],
           next=[(201.,222.)],low=[(.5,76.)],mid=[(86.,152.)],high=[(169.,300.)])
def resample(w,n,rng):
    # Randomize the order before cumulative resampling. Duplicate
    # ancestors can otherwise stay coupled through successive steps.
    j=rng.permutation(len(w))
    v=np.cumsum(w[j]);v[-1]=1.
    k=np.searchsorted(v,(np.arange(n)+rng.random())/n,side='right')
    return j[k[rng.permutation(n)]]
def summarize(w):
    return float(1./(w@w)),float(max(w))
class Fit:
    def __init__(self,form,band,mirror,rep,seed):
        self.form=form;self.mirror=mirror;self.rep=rep;self.seed=seed
        self.band=band;self.rng=np.random.default_rng(seed)
        self.infrared='--infrared'in sys.argv
        self.edges=np.log(np.array(BANDS[band])/.5)/LOG
        self.F=np.r_[0.,np.cumsum(np.diff(self.edges,axis=1).ravel())]
        self.width=self.F[-1]
        self.a=a=host('h30',form)
        self.g=Rate(a,rep,11+rep%3,14+rep%4)
        self.B=Companion(a,'w30')
        self.runs=0;self.spot=0.;self.mirrorErr=0.
    def physical(self,x):
        u=formal(x[:,8:])
        j=np.searchsorted(self.F[1:],u[:,1]*self.width,side='right')
        u[:,1]=self.edges[j,0]+self.width*u[:,1]-self.F[j]
        return u
    def propose(self,z):
        g=self.g;df=g.df
        j=np.searchsorted(g.prob.cumsum(),z[:,0])
        y=ndtri(z[:,3:9])*np.sqrt(df/(2.*gammaincinv(df/2.,z[:,9,None])))
        q=g.center[j]+np.einsum('nij,nj->ni',g.C[j],y)
        return np.c_[q,g.low[j]+z[:,1:3]*g.width[j]]
    def cells(self,q):
        g=self.g
        k=np.searchsorted(g.edge[1:],q[:,7],side='right')
        j=np.searchsorted(g.vedge[1:],q[:,6],side='right')
        return j+k*(len(g.vedge)-1)
    def density(self,q):
        g=self.g;df=g.df
        idx=self.cells(q)
        y=np.einsum('nij,nj->ni',g.inv[idx],q[:,:6]-g.center[idx])
        logq=gammaln(.5*(df+6.))-gammaln(df*.5)-3.*np.log(df*np.pi)
        logq-=.5*(df+6.)*np.log1p((y*y).sum(1)/df)
        return logq+np.log(g.prob[idx])-np.log(g.width[idx].prod(1))-g.ld[idx]
    def small(self,u):
        t=SimpleNamespace(m=np.full(len(u),50.),N=len(u),plx=np.full(len(u),self.a.plx),checkshort=0.)
        return Joint.small(t,u,'high')
    def auxiliary(self,M,F):
        if not self.infrared:return np.zeros(len(M))
        # Positive proposal tilt only. Keep support beyond the empirical
        # relation and undo the tilt separately for every endpoint.
        z,h,o=light.coordinates('w30',M,F,self.a.plx,self.a.L)
        return np.logaddexp(np.log(.004),light.conditioned(z,h,o,.128,False))
    def model(self,x,full=False):
        a=self.a;g=self.g
        out=np.zeros((len(x),3));out[:,0]=-np.inf
        i=np.flatnonzero((x[:,4]>-30.)&(x[:,4]<0.)&(norm(x[:,:2])>1.)&
            (x[:,6]>=-1.)&(x[:,6]<1.)&(x[:,7]>=0.)&(x[:,7]<g.edge[-1]))
        if not len(i):return out
        ep,pr,(xyz,vel,mu,mt),el=prior(a,x[i,:8])
        if not len(ep):return out
        use=i[ep]
        h,*_=elements(xyz,vel,mu,el)
        F=x[use,5];d={'h':h,'mass':mt,'frac':F}
        o=params(a,d,mt,2)
        u=self.physical(x[use])
        par=np.full(len(u),a.plx)
        hs=o['host']
        if self.mirror:
            logscale=np.log((hs/50.)**(2./3.)/o['beta'])/np.log(13.)
            start=np.maximum(0.,-logscale)
            width=np.maximum(0.,np.minimum(1.,1.-logscale)-start)
            u[:,0]=start+width*u[:,0]
            b=self.small(u)
            aa=copy_orbit(o,u,par,b,-1./o['beta'],50.)
            self.mirrorErr=max(self.mirrorErr,np.max(abs(b['par'][:,3:]+o['beta']*aa['par'][:,3:])))
            assert self.mirrorErr<1.e-8
        else:
            width=np.ones(len(u))
            aa=orbit(o,.5*600.**u[:,1],u[:,2:7],par,13.**u[:,0])
        peri=(hs/J*aa['par'][:,0]**2)**(1./3.)*(1.-aa['par'][:,1])
        good=(width>0.)&(aa['guard']>=5.)&(aa['mp']>=1.)&(aa['mp']<=13.)&(
              peri>=np.maximum(3.*RJ,2.*.0046505*(hs/J)**.8))
        if not good.any():return out
        j=use[good]
        s=a.vector(a.c.project(predict(h[good],a.t)),F[good])
        v=vector(o,dict(par=aa['par'][good]))
        out[j,0]=pr[ep[good]]+np.log(width[good])+self.auxiliary(mt[good],F[good])
        out[j,1]=a.met.solve(s)
        out[j,2]=a.met.solve(s+v)
        self.runs+=len(j)
        if full:
            assert good.all()and len(j)==len(x)
            return out,d,o,aa,(b if self.mirror else None),s,v
        return out
    def start(self,power,N):
        z=qmc.Sobol(17,seed=self.seed).random_base2(power)
        x=np.c_[self.propose(z[:,:10]),z[:,10:]]
        t=np.concatenate([self.model(x[j:j+768])for j in range(0,len(x),768)])
        k=np.isfinite(t[:,0]);w=np.where(k,t[:,0]+t[:,1]-self.density(x),-np.inf)
        l0=logsumexp(w)-np.log(len(x))+np.log(self.width)
        total=weights(w)
        # Verify the proposal density and unperturbed likelihood
        # against the independent construction for the outer pair.
        h,*_=self.g.simulate(z[:2048,:10])
        j=h['indices'];use=k[j]
        assert sum(use)>0
        q=self.a.met.solve(h['power'])
        diff=w[j[use]]-q[use]-h['weight'][use]-self.auxiliary(h['mass'][use],h['F'][use])
        if self.mirror:
            a=h['mass'][use]*h['F'][use]
            diff-=np.log(1.-abs(np.log((a/50.)**(2./3.)/self.a.L)/np.log(13.)))
        self.spot=np.max(abs(diff));assert self.spot<1.e-5,self.spot
        self.base=dict(tilt=int(self.infrared),start=len(x),valid=sum(k),base_ess=summarize(total)[0],base_peak=max(total),check=self.spot)
        i=resample(total,N,self.rng)
        return x[i],t[i],i,l0
    def update(self,x,t,beta,turn):
        n=len(x);rng=self.rng;g=self.g
        # In each half the complementary population is held fixed.
        # Difference vectors have a sign-symmetric distribution.
        # Wrapped short-period coordinates retain Lebesgue measure.
        order=rng.permutation(n);rates=np.zeros(5,int);trials=rates.copy()
        for j,ref in ((order[:n//2],order[n//2:]),(order[n//2:],order[:n//2])):
            m=len(j);y=x[j].copy()
            typ=rng.choice(5,m,p=[.20,.20,.17,.23,.20])
            for k in range(5):
                z=np.flatnonzero(typ==k);r=len(z);trials[k]+=r
                if not r:continue
                if k==0:
                    y[z,:8]=self.propose(rng.random((r,10)))
                elif k==1 or k==2 or k==3:
                    # Differential evolution on outer, joint, or planet
                    # coordinates alone. Keep both global and small jumps.
                    u,v=rng.choice(ref,(2,r))
                    delta=x[u]-x[v]
                    delta[:,12:]=(delta[:,12:]+.5)%1.-.5
                    if k==1:delta[:,8:]=0.
                    if k==3:delta[:,:8]=0.
                    base=2.38/np.sqrt(2.*{1:8,2:15,3:7}[k])
                    y[z]+=delta*rng.choice([base,base*.4,1.],(r,1),p=[.42,.46,.12])
                else:
                    step=.0006/self.width
                    scale=np.array([.10,step,.12,.10,.058,.058,.08])
                    y[z,8:]+=rng.normal(size=(r,7))*scale*rng.choice([.4,1.,3.],(r,1))
                    # Occasional refresh of a single short-orbit coordinate.
                    u=z[rng.random(r)<.4];c=rng.integers(8,15,len(u))
                    y[u,c]=rng.random(len(u))
            y[:,8:]%=1.
            new=self.model(y)
            df=new-t[j]
            gain=df[:,0]+(1.-beta)*df[:,1]+beta*df[:,2]
            u=typ==0
            if u.any():gain[u]+=self.density(x[j[u]])-self.density(y[u])
            assert not np.isnan(gain).any()
            ok=np.log(rng.random(m))<gain
            rates+=np.bincount(typ[ok],minlength=5)
            x[j[ok]]=y[ok];t[j[ok]]=new[ok]
        return rates,trials
    def endpoint(self,label,root,x,t,parents,ln,side,ng=1):
        parts=[];d={};aa={};b={};powers=[]
        for i in range(0,len(x),768):
            tmp,q,o,pa,pb,s,v=self.model(x[i:i+768],True)
            parts.append(tmp)
            for p,u in [(q,d),(pa,aa),(pb,b)]:
                if p is not None:
                    for k,z in p.items():u.setdefault(k,[]).append(z)
            powers.append(s+v if side else s)
        assert np.max(abs(np.concatenate(parts)-t))<1.e-5
        for sel in (d,aa,b):
            for k,v in sel.items():sel[k]=np.concatenate(v)
        a=self.a
        power=np.concatenate(powers)
        # Independent precision tests on both typical and high-gain states.
        ix=np.r_[np.arange(10),np.argsort(t[:,2]-t[:,1])[-10:]]
        ref=Spectrum(a.c,a.form,228)
        direct=a.met.test(power[ix])
        quad=np.max(abs(a.met.solve(power[ix])-ref.solve(power[ix])))
        assert quad<2.e-4,quad
        F=d['frac'];n=len(x)
        z=dict(power=power,F=F)
        o=params(a,d,d['mass'],2)
        B=self.B;bench=Single('w30',o,B,'long')
        sa=aa['par']if side else None
        ends=['A','both']if side else ['null','B']
        if side and self.mirror:ends=ends[:1]
        vals={key:[]for key in ends}
        raw={}
        for j in range(ng):
            ca,jit,*_=calibrate_posterior(a,z,np.arange(n),self.rng)
            p=ca[:,4];K=terms('w30',a,d,p)
            if not self.mirror:b=self.small(self.rng.random((n,7)))
            for k,key in enumerate(ends):
                sb=b['par']if k else None
                lh=B.value(p,B.project(sb)if k else 0.)
                mix=bench.solve(ca,sa,sb,test=(j==0))
                vals[key].append(dict(host=np.zeros(n),Gaia=lh,long=mix,**{t:mix+v for t,v in K.items()}))
            for k,v in dict(cal=ca,jit=jit,b=b['par'],m=b['mp']).items():raw.setdefault(k,[]).append(v)
        sets={k:np.stack(v)for k,v in raw.items()}
        var=dict(planet=aa['mp'],pA=aa['par'][:,0]*Y,amp=aa['amp'],guard=aa['guard'],ecc=aa['par'][:,1],
              mass=d['mass'],F=F,Po=d['h'][:,0],eo=d['h'][:,1],order=1.*(F<=.5))
        tilt=self.auxiliary(d['mass'],F)
        st=dict(x=x,t=t,parent=parents,ln=ln,h=d['h'],tilt=tilt,sa=aa['par'],**var,**sets)
        rows=[]
        for j,key in enumerate(ends):
            for name in vals[key][0]:
                if j and name=='host':continue
                alt=np.stack([v[name]for v in vals[key]])-tilt
                st[key+'_'+name]=alt
                lw=logsumexp(alt,axis=0)-np.log(ng)
                w=weights(lw)
                wp=np.bincount(parents,w)
                l=np.log(len(w))
                q=dict(**label,side=side,model=key,method=name,width=self.width,ng=ng,ln=ln+logsumexp(lw)-l,
                    endpoint=logsumexp(lw)-l,host=ln,post_ess=1./(w@w),peak=max(w),parent_ess=1./(wp@wp),
                    parent_max=max(wp),test=direct,quad=quad,plates=bench.err,mirror=self.mirrorErr,**self.base)
                for k,v in var.items():qstats(q,k,v,w)
                for k,L,H in [('p80',76,86),('p161',152,169),('p215',201,222)]:
                    q[k]=w@((var['pA']>=L)&(var['pA']<H))
                q['ordered']=w@(F<=.5);q['cap']=w@(aa['mp']>12.)
                rows.append(q)
        np.savez_compressed(root/('state_'+label['stem']+'_'+str(side)+'.npz'),**st)
        return rows
    def run(self,tag,power,num,sweeps,ng,ret):
        start=time.time();N=2**num
        root=WIN/tag;root.mkdir(exist_ok=True)
        stem='_'.join(map(str,[self.form,self.band,self.mirror,self.rep]))
        lab=dict(tag=tag,stem=stem,form=self.form,band=self.band,matched=self.mirror,rep=self.rep,
                 seed=self.seed,N=N,moves=sweeps,target=ret)
        x,t,i,l0=self.start(power,N)
        print(lab,self.base,l0,self.a.n,round(time.time()-start,3),flush=True)
        result=self.endpoint(lab,root,x,t,i,l0,0,ng)
        beta=0.;gain=0.;diag=[]
        while beta<1.:
            a=t[:,2]-t[:,1]
            def ess(d):
                w=weights(d*a)
                return 1./(w@w)
            lo=0.;hi=1.-beta
            if ess(hi)<N*ret:
                for it in range(28):
                    b0=(lo+hi)*.5
                    if ess(b0)<N*ret:hi=b0
                    else:lo=b0
            db=hi
            w=weights(db*a)
            step=logsumexp(db*a)-np.log(N)
            gain+=step;beta=min(1.,beta+db)
            q=dict(**lab,round=len(diag)+1,beta=beta,delta=db,step=step,gain=gain,ess=1./(w@w),peak=max(w),
                mean0=np.mean(a),mean1=w@a,max=max(a),var=np.var(a))
            j=resample(w,N,self.rng)
            x,t,i=x[j],t[j],i[j]
            r,h=np.sum([self.update(x,t,beta,u)for u in range(sweeps)],axis=0)
            wp=np.bincount(i)/N
            period=.5*600.**self.physical(x)[:,1]
            q.update(accept=sum(r)/sum(h),parent=1./(wp@wp),unique=len(np.unique(i)),parent_max=max(wp),
                    after=np.mean(t[:,2]-t[:,1]),F=np.mean(x[:,5]),postF=np.median(x[:,5]),
                    p80=np.mean((period>76.)&(period<86.)),p161=np.mean((period>152.)&(period<169.)),
                    runs=self.runs,seconds=time.time()-start)
            for k,u in enumerate(('ind','outer','joint','inner','local')):q[u]=r[k]/max(1,h[k])
            diag.append(q)
            print(q['round'],*[round(q[k],4)for k in ('beta','gain','mean0','after','accept','parent','p80','p161','seconds')],flush=True)
            assert len(diag)<128
        result+=self.endpoint(lab,root,x,t,i,l0+gain,1,ng)
        save(root/('steps_'+stem+'.csv'),diag)
        save(root/('end_'+stem+'.csv'),result)
        for mode in ('host','Gaia','long','broadK','K'):
            z={r['model']:r for r in result if r['method']==mode}
            print(mode,*[round(r['ln']-z['null']['ln'],5)for r in z.values()],
                  round(z['A']['post_ess'],1),round(z['A']['parent_ess'],1),flush=True)
if __name__=='__main__':
    tag,forms,bands,matched,power,num,sweeps,ng,goal=sys.argv[1:10]
    tasks=list(product(forms.split(','),bands.split(','),map(int,matched.split(','))))
    r,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(tasks))
    f,b,m=tasks[i]
    seed=zlib.crc32(f'path_{tag}_{f}_{b}_{m}_{r}'.encode())
    Fit(f,b,m,r,seed).run(tag,int(power),int(num),int(sweeps),int(ng),float(goal))
