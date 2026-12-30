"""Concentrate the integral on J2325's aliased stellar-planet solutions.

The proposal lives on the original seven-dimensional uniform cube after
a measure-preserving reparameterization of the sky angles. The stellar
mass coordinate is restricted analytically when the mirror on B must
also remain in the allowed mass range. Distinct pilot and science draws.
The pilot trains densities only. No fitted frequency is added as a datum.
"""
import os,sys,zlib
import numpy as np
from scipy.special import logsumexp
from scipy.stats import qmc
from scipy.ndimage import gaussian_filter1d
from types import SimpleNamespace
from collections import defaultdict
from itertools import product
from plate_signal import aggregate,add,plate,PlateCompanion
from host_signal import Joint,params,vector,orbit,copy_orbit,WIN,save
from host_link import Y,T
L=np.log(600.);H=np.log(13.)
COLUMNS=[0,2,3,4,5,6]
def formal(x):
    # Input angles in cycles are respectively lambda+, lambda-, M.
    # These are the phases of the prograde and retrograde terms of
    # an apparent circular orbit. The two Euler solutions are exactly
    # equivalent for sky data, even with nonzero eccentricity.
    u=x.copy()
    plus=x[:,4];minus=x[:,5];anomaly=x[:,6]-.5
    u[:,4]=np.mod(.5*(plus-minus)-anomaly,1.)
    u[:,5]=.5*(plus+minus)
    return u
def weights(l):
    w=np.exp(l-logsumexp(l))
    assert np.isfinite(w).all()
    return w
def limit(l,minimum):
    # Clip the pilot weight only, to stop the proposal from collapsing.
    # It is sufficient that the final sampling density is evaluable.
    a=l[np.isfinite(l)]
    if len(a)<minimum*2:return np.ones(len(l))/len(l)
    lo=np.quantile(a,.10);hi=np.max(a)
    for _ in range(28):
        m=(hi+lo)*.5;w=weights(np.minimum(l,m))
        if 1./(w@w)<minimum:hi=m
        else:lo=m
    return weights(np.minimum(l,lo))
class One:
    def __init__(self,p,b=None):
        self.bounds=b if b is not None else np.linspace(0.,1.,len(p)+1)
        self.d=np.diff(self.bounds)
        assert np.min(self.d)>0. and np.min(p)>0.
        self.p=p/p.sum()
        self.q=self.p/self.d
        self.c=np.r_[0.,np.cumsum(self.p)]
        self.c[-1]=1.
    def generate(self,x):
        j=np.searchsorted(self.c,x,side='right')-1
        y=self.bounds[j]+self.d[j]*(x-self.c[j])/self.p[j]
        return y
    def density(self,x):
        t=np.searchsorted(self.bounds,x,side='right')-1
        assert min(t)>=0 and max(t)<len(self.q)
        return self.q[t]
class Guide:
    def __init__(self):
        self.breaks=np.array([.5,35.,49.,57.,70.,76.,86.,103.,135.,152.,169.,188.,201.,222.,250.,300.])
        early=np.geomspace(.5,35.,116)[:-1]
        late=1./np.linspace(1./35.,1./300.,482)
        b=np.log(np.r_[early,late]/.5)/L
        b[[0,-1]]=[0.,1.]
        self.b=b
        p=.5*600.**((b[1:]+b[:-1])*.5)
        v=.16*np.diff(b)
        for mu,s,w in [(161.,5.,.44),(81.,2.3,.24),(215.,9.,.16)]:
            d=np.exp(-.5*((p-mu)/s)**2)*np.diff(b)
            v+=w*d/sum(d)
        self.reference=v.copy()
        self.proposal=One(v,b)
        self.tables={}
        for key in range(len(self.breaks)-1):
            for k in COLUMNS:
                u=(np.arange(36)+.5)/36.
                # Bias toward the upper end, retaining a floor.
                prob={0:.2+7.*u**4,2:.6+(1.-u)**2}.get(k,1.+0.*u)
                self.tables[key,k]=One(prob)
    def bins(self,f):
        return np.searchsorted(self.breaks,.5*600.**f,side='right')-1
    def generate(self,z):
        q=np.empty_like(z)
        q[:,1]=self.proposal.generate(z[:,1])
        t=self.bins(q[:,1])
        assert min(t)>=0 and max(t)<len(self.breaks)-1
        for i in np.unique(t):
            idx=t==i
            for k in COLUMNS:q[idx,k]=self.tables[i,k].generate(z[idx,k])
        return q
    def density(self,q):
        t=self.bins(q[:,1])
        out=self.proposal.density(q[:,1])
        for i in np.unique(t):
            idx=t==i;ii=np.flatnonzero(idx)
            d=np.ones(len(ii))
            for k in COLUMNS:d*=self.tables[i,k].density(q[ii,k])
            out[ii]*=d
        return out
    def select(self,u,s,spill):
        q=u.copy();g=s>=spill
        q[g]=self.generate(u[g])
        d=spill+(1.-spill)*self.density(q)
        assert np.min(d)>=spill and np.max(q)<1. and np.min(q)>=0.
        return q,-np.log(d)
    def learn(self,x,l,stage):
        # Density in log period. Smooth in a grid that resolves the
        # phase drift over the full Gaia baseline near the aliases.
        w=limit(l,[180.,140.,110.,95.][min(stage,3)])
        a=np.histogram(x[:,1],self.b,weights=w)[0]
        q=gaussian_filter1d(a,[1.3,.85,.65,.53][min(stage,3)])
        self.proposal=One(.12*self.reference+.88*q,self.b)
        t=self.bins(x[:,1])
        for i in range(len(self.breaks)-1):
            h=t==i
            if h.sum()<128 or np.isfinite(l[h]).sum()<96:continue
            eta=limit(l[h],min(80.,h.sum()/6.))
            for k in COLUMNS:
                circ=k>3
                y=x[h,k]
                vals=np.histogram(y,bins=36,range=(0.,1.),weights=eta)[0]
                mean=gaussian_filter1d(vals,[2.3,1.6,1.1,.88][min(stage,3)],
                     mode='wrap' if circ else 'reflect')
                self.tables[i,k]=One(.10/36.+.90*mean)
        return 1./(w@w)
class Search:
    def __init__(self,tag,src,form,rep,level,match,primary=2):
        self.tag=tag;self.src=src;self.form=form;self.rep=rep
        self.n=1<<level;self.level=level;self.primary=primary;self.match=match
        self.seed=zlib.crc32(f'{tag}_{src}_{form}_{rep}_{level}_{match}_{primary}'.encode())
        self.rng=np.random.default_rng(self.seed)
        self.g=g=Joint(src,'h30',form,rep,self.seed,self.n,'standard',50.)
        self.obj=o=params(g.a,g.A.d,g.A.d['mass'],primary)
        self.scale=(o['host']/50.)**(2./3.)/o['beta']
        length=np.log(self.scale)/H
        self.minb=np.maximum(0.,-length)
        self.width=np.maximum(0.,np.minimum(1.,1.-length)-self.minb)
        if not match:
            self.width=np.ones(self.n);self.minb*=0.
        self.adj=np.log(np.maximum(1.e-150,self.width))
        self.table=Guide()
        self.audit=0.
    def cube(self,u,frac):
        start=0 if self.match else 7
        z=u[:,:14].copy()
        x,logw=self.table.select(z[:,start:start+7],u[:,14],frac)
        v=formal(x)
        v[:,0]=np.where(self.width>0.,self.minb+x[:,0]*self.width,0.)
        z[:,start:start+7]=v
        return z,x,self.adj+logw,logw
    def pilot(self,u,flag):
        g=self.g;a=self.obj
        if self.match:
            b=g.small(u,'high')
            v=copy_orbit(a,u,g.plx,b,-1./a['beta'],g.m)
        else:v=orbit(a,.5*600.**u[:,8],u[:,9:14],g.plx,13.**u[:,7])
        x=vector(a,v)
        gain,ca=g.A.change(x)
        ok=(v['guard']>=5.)&(v['mp']>=1.)&(v['mp']<=13.)
        score=gain+g.B.value(ca[:,4])
        if flag:
            q,t,_,_,use,c=g.solve(u,'high',self.primary,self.match)
            self.audit=max(self.audit,max(abs(t['A']-score)),max(abs(q['planet']-v['mp'])))
            assert self.audit<2.e-6 and not np.any(use&~ok)
        return np.where(ok&(self.width>0.),score,-np.inf)
    def samples(self,dim,stage):
        seed=zlib.crc32(f'sobol_{self.seed}_{stage}'.encode())
        table=qmc.Sobol(15,seed=seed).random_base2(dim+self.level).reshape(-1,self.n,15)
        for v in table:
            self.rng.shuffle(v)
            yield v
    def train(self,steps,width):
        history=[]
        for j in range(steps):
            blocks=[];terms=[];mu=[]
            for k,v in enumerate(self.samples(width,j)):
                u,z,adj,logw=self.cube(v,.18)
                a=self.pilot(u,j==k==0)
                blocks.append(z);terms.append(adj+a);mu.append(np.exp(logw))
            X=np.vstack(blocks)
            ln=np.concatenate(terms);w=weights(ln)
            low=self.table.learn(X,ln,j)
            p=.5*600.**X[:,1]
            r=dict(step=j,N=len(w),norm=np.mean(mu),raw_ess=1./(w@w),peak=max(w),
                clipped=low,period=p[np.argmax(w)],mode=np.sum(w*(abs(p-161.)<10.)),
                gain=logsumexp(ln)-np.log(len(ln)))
            print('pilot',r,flush=True)
            history.append(r)
        return history
    def science(self,repeat,steps,width,spill):
        ph=self.train(steps,width)
        g=self.g;m=PlateCompanion(g.B,plate('w30','reference'))
        sky=g.A.r0[:,4];base=m.value(sky)
        choices={k:defaultdict(list)for k in ('Gaia','reference')}
        variables=defaultdict(list);errs=0.
        check=defaultdict(list);records=defaultdict(list)
        for j,z in enumerate(self.samples(repeat,'final')):
            u,x,adj,corr=self.cube(z,spill)
            q,v,r0,r,ok,guard=g.solve(u,'high',self.primary,self.match)
            assert max(abs(r0))+max(abs(r))==0.
            good=ok&(self.width>0.)
            assert not np.any(ok&~good)
            add(variables,dict(m=q['m'],period=q['period'],planet=q['planet'],pA=q['pA'],guard=guard,pass5=good,adjust=adj))
            sp=m.project(g.last_par);pa=g.last_pa
            l=dict(null=base,A=m.value(pa)+q['common'],B=m.value(sky,sp))
            if not self.match:l['both']=m.value(pa,sp)+q['common']
            if j==0:errs=m.test(pa[:18],tuple(a[:18]for a in sp))
            add(choices['Gaia'],v);add(choices['reference'],l)
            add(check,dict(corr=corr,weight=adj,x=x))
            add(records,dict(ok=good,pg=q['pA'],ma=q['planet'],mb=q['m'],f=q['f'],jy=g.A.j,par=pa,
                 state=g.A.d['mass'],alpha=q['ampA'],change=q['common'],delta=pa-sky,ref=l['A']+adj,gn=v['A']+adj))
        w=np.exp(np.concatenate(check['corr']));X=np.vstack(check['x'])
        dev=max(abs(w@X/w.sum()-.5))
        lab=dict(tag=self.tag,key='w30',kind=self.form,vis='all',law='high',matched=self.match,component=0,primary=self.primary,
            rep=self.rep,seed=self.seed,N=self.n,repeat=1<<repeat,guided=1,nrv=0,error=max(errs,self.audit),
            mirror=g.equal,check=g.error,axis=g.checkshort,normalization=w.mean(),cubic=dev,spill=spill,training=steps,
            pilot=1<<width,self_mass=self.width.mean())
        out=aggregate(self.tag,lab,variables,choices)
        h={k:np.concatenate(v)for k,v in records.items()}
        ix=np.flatnonzero(h['ok'])
        details=[];grid=[]
        z=weights(h['ref'][ix])
        for rank,t in enumerate(np.argsort(-z)[:16]):
            details.append(dict(**lab,rank=rank+1,weight=z[t],**{k:v[ix[t]]for k,v in h.items()if k!='ok'}))
        for left,right in zip(self.table.breaks[:-1],self.table.breaks[1:]):
            k=(h['pg'][ix]>=left)&(h['pg'][ix]<right)
            row=dict(**lab,left=left,right=right,count=k.sum(),total=len(k),fraction=z[k].sum(),sq=np.sum(z[k]**2))
            for key in ['ref','gn']:
                val=h[key][ix];v=weights(val)
                row['frac_'+key]=v[k].sum()
            grid.append(row)
        path=WIN/self.tag
        for name,rows in [('training',[dict(lab,**q)for q in ph]),('dominant',details),('aliases',grid)]:
            if rows:save(path/f'{name}_{self.form}_{self.primary}_{self.match}_{self.rep}.csv',rows)
        for r in out:
            if r['guard']==5.:print('main',self.form,self.match,r['method'],r['A']-r['null'],r['A_ess'],r['A_peak'],dev,w.mean(),flush=True)
if __name__=='__main__':
    tag,forms,sites,matches,level,train,width,repeat,spill=sys.argv[1:10]
    grid=list(product(forms.split(','),map(int,sites.split(',')),map(int,matches.split(','))))
    rep,k=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(grid))
    form,primary,match=grid[k]
    src='rMass'if form=='common'else ('rCal'if tag.startswith('guideTry')else 'rPS')
    obj=Search(tag,src,form,rep,int(level),match,primary)
    obj.science(int(repeat),int(train),int(width),float(spill))
