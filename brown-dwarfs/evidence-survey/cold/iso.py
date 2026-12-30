"""A coeval two-object brightness model for the wide systems.

Interpolate both cooling grids only within their tabulated regions. Blend
log L linearly between models with a cubic taper over their common interval
in mass. This is a sensitivity model near the stellar boundary, not a new
evolutionary grid. A Sonora-only fit removes that interpolation entirely.
"""
import importlib.util
from pathlib import Path
import sys
# extended/scale.py is a different module used by the stellar RV fits.
here=str(Path(__file__).resolve().parent)
sys.path.insert(0,here)
spec=importlib.util.spec_from_file_location("cooling_grids",Path(here)/"scale.py")
grid_module=importlib.util.module_from_spec(spec)
spec.loader.exec_module(grid_module)
sys.path.pop(0)
load_tables,relation_grid,COL,rd,MS,BANDS,evolve=(getattr(grid_module,n) for n in "load_tables relation_grid COL rd MS BANDS evolve".split())
import math, numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
from scipy.special import logsumexp
from bisect import bisect_right
from functools import lru_cache
from itertools import product
PARS=['age','m1','m2','F','logL','T1','T2','G','K','Jmag','W1','bG','bK','bJ','bW','cG','cK','L1','L2','cold']
def at(tables,t,m):
    a=sorted(tables)
    i=max(0,min(len(a)-2,bisect_right(a,t)-1));l,h=a[i:i+2]
    f=math.log(t/l)/math.log(h/l)
    assert -.00000001<=f<=1.00000001
    def col(t):
        x=tables[t].T
        assert x[0,0]<=m[0] and x[0,-1]>=m[-1]
        return np.stack([np.interp(m,x[0],z)for z in x[1:3]],axis=1)
    if t in tables:return col(t)
    return col(l)*(1-f)+col(h)*f
class Coeval:
    def __init__(self,model):
        self.family=model
        self.rel=relation_grid()
        self.rc=[(x[0,0],x[-1,0],(len(x)-1)/np.ptp(x[:,0]),x[:,1].tolist()) for x in self.rel.values()]
        self.raw=load_tables('p000' if model=='hybrid' else model)
        self.bh=load_tables('emp')
        self.single=single=model!='hybrid'
        self.hi=.08*MS if single else 110.
        self.a=np.unique([.2,10.]+[t for d in (self.raw,self.bh)for t in d if .2<t<10.])
        # Include every original mass and age knot. Therefore interpolation
        # on this rectangular mesh is exactly the original linear scheme.
        x={8.,.08*MS}
        if not single:x.update((.072*MS,110.))
        x.update(m for tab in (self.raw,self.bh)for q in tab.values()for m in q[:,0] if 8.<m<self.hi)
        self.m=np.array(sorted(x))
        self.la=np.log(self.a).tolist();self.mm=self.m.tolist()
        self.rows=[]
        for t in self.a:
            son=np.minimum(self.m,.08*MS)
            base=at(self.raw,t,son)
            if not single:
                bhac=np.maximum(self.m,.072*MS)
                b=at(self.bh,t,bhac)
                base=np.column_stack((base,b))
            self.rows.append(base)
        self.data=np.array(self.rows);self.used=self.data.tolist()
    def value(self,logt,m):
        i=max(0,min(len(self.la)-2,bisect_right(self.la,logt)-1))
        j=max(0,min(len(self.mm)-2,bisect_right(self.mm,m)-1))
        u=(logt-self.la[i])/(self.la[i+1]-self.la[i])
        w=(m-self.mm[j])/(self.mm[j+1]-self.mm[j])
        a,b=self.used[i][j:j+2];c,d=self.used[i+1][j:j+2]
        def y(k):return (1.-u)*((1.-w)*a[k]+w*b[k])+u*((1.-w)*c[k]+w*d[k])
        if self.single or m<=.072*MS:return y(0),y(1)
        if m>=.08*MS:return y(2),y(3)
        r=(m-.072*MS)/(.008*MS);r=r*r*(3.-2.*r)
        return (1.-r)*y(0)+r*y(2),(1.-r)*y(1)+r*y(3)
    def exact(self,age,m):
        z=[]
        if m<=.08*MS:z.append(evolve(age,self.family,self.raw,self.rel,np.array([m])))
        if not self.single and m>=.072*MS:z.append(evolve(age,'emp',self.bh,self.rel,np.array([m])))
        if len(z)==1:return z[0]['L'][0],z[0]['T'][0]
        b=(m/MS-.072)/.008;r=b*b*(3.-2.*b)
        return tuple((1.-r)*z[0][k][0]+r*z[1][k][0] for k in ['L','T'])
    @staticmethod
    def mag(u,curve,cap):
        lo,hi,sc,r=curve
        if u<lo:return r[0] if cap else 99.
        if u>hi:return float('nan')
        a=(u-lo)*sc;i=min(int(a),len(r)-2);a-=i
        return r[i]*(1.-a)+r[i+1]*a
    def check(self,rng):
        err=[0.]
        for i in range(300):
            age=np.exp(rng.uniform(math.log(.2),math.log(10.)))
            m=rng.uniform(*[(.072*MS,.08*MS),(8.,self.hi)][i%2])
            a,b=self.value(math.log(age),m)
            c,d=self.exact(age,m)
            err.extend([abs(a-c),abs(b-d)/1000.])
            for k,r in zip(BANDS,self.rc):
                u=self.rel[k]
                if u[0,0]<=c<=u[-1,0]:err.append(abs(self.mag(a,r,False)-np.interp(c,*u.T)))
        assert np.max(err)<1.e-9
        return max(err)
@lru_cache(None)
def getgrid(model):return Coeval(model)
class Scene:
    def __init__(self,k,mode):
        tags=set(mode.split('_'))
        self.key=k;self.variant=mode;self.tags=tags
        assert not tags-{'std','son','sub','dark','grey','faint','yred','m050','p050','both','wide','tight','span','low','young','noPS','loosePS','floor','nodg','logq','hi','screen','onlyG','bol'}
        source=next(x for x in rd(COL/'obs.csv') if x['key']==k)
        lo,hi=[float(source[i]) for i in ('lo','hi')]
        if 'young' in tags:lo=.2
        self.lot,self.dtd=math.log(lo),math.log(hi/lo)
        self.yG,self.yK,self.yL=[float(source[t])for t in ('G','K','logL')]
        self.useK=k!='w09'and'onlyG'not in tags
        self.onlyL='bol'in tags
        if self.onlyL:assert k in ('w04','w12')and np.isfinite(self.yL)
        self.law=next((tag for tag in ('p050','m050')if tag in tags),'p000' if 'son'in tags else 'hybrid')
        self.grid=getgrid(self.law)
        self.cap='faint'in tags
        self.top=80. if 'sub'in tags else self.grid.hi
        self.deltas=(.40,.20) if 'nodg'not in tags else (0.,0.)
        self.logq='logq'in tags
        self.rho=.25
        self.sg,self.sk,self.sl=(.55,.38,.14)if 'wide'in tags else (.20,.14,.065) if 'tight'in tags else (.35,.22,.09)
        if 'wide'in tags:self.deltas=(.7,.35)
        if 'tight'in tags:self.deltas=(.22,.12)
        self.white=1./math.sqrt(1.-self.rho**2)
        self.norm=0. if self.onlyL else -math.log(self.sg*math.sqrt(2.*math.pi))
        if self.useK and not self.onlyL:self.norm-=math.log(self.sk*math.sqrt(2.*math.pi)/self.white)
        if self.onlyL:self.norm=-math.log(self.sl*math.sqrt(2.*math.pi))
    def point(self,c):
        logt=self.lot+self.dtd*c[0]
        m1=40.+(self.top-40.)*c[1]
        # At fixed m1 a uniform mass ratio is a uniform secondary mass.
        # Eight Jupiter masses is inside all grid branches at all ages.
        m2=8.+(m1-8.)*c[2] if not self.logq else 8.*(m1/8.)**c[2]
        a,b=self.grid.value(logt,m1)
        if a>self.grid.rc[0][1]or a<self.grid.rc[0][0]:return None
        d,e=self.grid.value(logt,m2)
        if d>self.grid.rc[0][1]:return None
        cg=self.deltas[0]*ndtri(min(1.-1e-15,max(1.e-15,c[3])))
        ck=self.deltas[1]*ndtri(min(1.-1e-15,max(1.e-15,c[4])))
        total=[];ratios=[]
        for i,z in enumerate(self.grid.rc):
            p=self.grid.mag(a,z,False)
            q=self.grid.mag(d,z,self.cap)+(cg if i==0 else ck)
            v=10.**(-.4*(q-p));ratios.append(v/(1.+v))
            total.append(p-2.5*math.log10(1.+v))
        L=math.log10(10.**a+10.**d)
        row=(math.exp(logt),m1,m2,m2/(m1+m2),L,b,e,*total,*ratios,cg,ck,a,d,int(d<self.grid.rc[0][0]))
        return row
    def lphot(self,q):
        age,m1,m2,F,L,t1,t2,G,K=q[:9]
        if self.onlyL:return self.norm-.5*((L-self.yL)/self.sl)**2
        x=(G-self.yG)/self.sg
        if not self.useK:return self.norm-.5*x*x
        y=((K-self.yK)/self.sk-self.rho*x)*self.white
        return self.norm-.5*(x*x+y*y)
    def integrate(self,power,seed):
        x=qmc.Sobol(5,seed=seed).random_base2(power)
        a=[];z=[]
        for c in x:
            r=self.point(c)
            if r is None:continue
            z.append(self.lphot(r));a.append(r)
        total=logsumexp(z);weights=np.exp(z-total)
        c0=np.asarray(a)
        return total-math.log(len(x)),len(z)/len(x),weights@(c0[:,1]<=80.),weights@(c0[:,2]<=13.),weights@(c0[:,19]>0.),weights@((c0[:,3]-c0[:,11])**3*(c0[:,1]+c0[:,2])>=10.)

