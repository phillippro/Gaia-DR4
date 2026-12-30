"""Multi-band Gaussian measurement model. All times in observer days, all fluxes in AB19 units."""
import csv,json
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.special import log_ndtr,ndtr,ndtri,logsumexp,erf
from scipy.linalg import cho_factor,cho_solve

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
RES=ROOT/'results'
BANDS='griG'
SET=json.loads((DATA/'settings.json').read_text())
U=SET['flux_unit_microjy']
Z=SET['redshift']
def rows(name,base=DATA):
    with (base/name).open(encoding='utf-8-sig') as fp:
        return list(csv.DictReader(fp))

def write(name,values):
    values=list(values)
    with (RES/name).open('w',newline='') as fp:
        w=csv.DictWriter(fp,list(dict.fromkeys(k for r in values for k in r)),lineterminator='\n')
        w.writeheader()
        for row in values:
            w.writerow({k:(format(v,'.12g') if isinstance(v,(np.floating,float)) else v) for k,v in row.items()})

@lru_cache(None)
def grid(key):
    a=[r for r in rows('response.csv') if r['family']==key]
    return np.array([[float(r[f]) for f in ('parameter',*BANDS)] for r in a]).T

def spectrum(x,key='pl'):
    a=grid(key)
    return np.column_stack([np.interp(x,a[0],f) for f in a[1:]])

def logrange(a,b):
    left,right=np.where(a>0,-b,a),np.where(a>0,-a,b)
    x=log_ndtr(right)
    return x+np.log(-np.expm1(np.minimum(-1e-300,log_ndtr(left)-x)))

def integrate(q,z,cap,scale=np.inf,lo=0.):
    """Integral of exp(a*z-a^2*q/2) with uniform [lo,cap] or truncated half-normal."""
    h=q+scale**-2
    h=np.maximum(h,1e-24)
    s=1/np.sqrt(h)
    m=z/h
    val=.5*(z*s)**2+np.log(s)+logrange((lo-m)/s,(cap-m)/s)
    if np.all(np.isinf(scale)):
        val+=.5*np.log(2*np.pi)-np.log(cap-lo)
        val=np.where((q<1.e-15)&(abs(z)<1.e-9),0.,val)
    else:
        assert lo==0.
        val+=np.log(2/scale)-np.log(erf(cap/(np.sqrt(2)*scale)))
    return val,m,s

def draws(m,s,cap,u,lo=0.):
    a=(lo-m)/s
    b=(cap-m)/s
    flip=a>0
    p=(1-u)*ndtr(np.where(flip,-b,a))+u*ndtr(np.where(flip,-a,b))
    r=ndtri(np.clip(p,1e-300,1-1e-15))
    return np.clip(m+s*np.where(flip,-r,r),lo,cap)

CASES={'base':{},'rough':dict(kernel='rough'),'matern':dict(kernel='matern'),
       'prior':dict(kernel='before'),'rapid':dict(kernel='short'),'broad':dict(kernel='broad'),
       'long':dict(kernel='long'),'difference':dict(extract='subtracted',field=.25),
       'catalog':dict(extract='catalog'),'field':dict(correct=True),
       'loose':dict(floor=.022),'color':dict(color=.025),'mixed':dict(coherence=.7)}
class Event:
    """Final entry is always visit 35, never part of the training likelihood."""
    def __init__(self,case='base',**kwargs):
        params=CASES[case].copy()
        params.update(kwargs)
        self.case=case
        self.setup(**params)
    def setup(self,extract='forced',kernel='archive',field=.035,floor=.011,correct=False,
              color=None,coherence=1.,covariance=None,rise_transit=None):
        a=rows(extract+'.csv')
        if rise_transit is not None:
            assert a[-1]['id']=='35'
            selected=[v for v in rows('transits.csv') if v['visit']=='35' and v['transit']==rise_transit]
            if len(selected)!=1:raise ValueError('Unknown rise transit')
            tr=selected[0]
            factor=10.**(-.4*(25.7189-19.))
            a[-1].update(t=tr['t'],value=float(tr['g'])*factor,quoted_e=float(tr['g_e'])*factor)
        r=lambda k:np.array([o[k] for o in a])
        f=r('field'); b=self.b=r('band'); self.ids=r('id')
        t=self.t=r('t').astype(float)
        self.bi=np.array([BANDS.index(k) for k in b])
        self.g=g=b=='G'
        self.m=int((~g).sum())
        assert not g[:self.m].any() and np.all(g[self.m:]) and self.ids[-1]=='35'
        y=self.flux=r('value').astype(float)
        e=self.e=np.hypot(r('quoted_e').astype(float),floor*g)
        if correct:
            for row in rows('field.csv'):
                if int(row['n'])>=10:
                    j=np.flatnonzero(self.ids==row['visit']).item()
                    k=1+float(row['med'])
                    e[j]=np.hypot(e[j],y[j]*float(row['sigma_med']))/k
                    y[j]/=k
        self.base=np.array([SET['pivot'][s] for s in b])
        self.y=y-self.base
        self.p=p=(SET['kernels'][kernel] if covariance is None else covariance).copy()
        if color is not None:p['colour']=color
        d=abs(t[:,None]-t)
        lam=np.array([480,625,780,635])[self.bi]
        sc=p['sigma']*(lam/625.)**(-p['beta'])
        h=d/p['tau']
        cor={'ou':lambda:np.exp(-h),'rough':lambda:np.exp(-h**.7),
             'matern':lambda:(1+np.sqrt(3)*h)*np.exp(-np.sqrt(3)*h)}[p['kind']]()
        same=b[:,None]==b
        night=np.floor(t+.5)
        self.noise=np.diag(e**2)+.007**2*(.35+.65*same)*(night[:,None]==night)*(~g)[:,None]*(~g)
        self.gp=np.outer(sc,sc)*cor*np.where(g[:,None]==g,1.,coherence)+p['colour']**2*same*np.exp(-d/p['tc'])
        self.cal=(.30**2+field**2*(f[:,None]==f))*same
        self.C=c=self.noise+self.gp+self.cal
        self.prec=cho_solve(cho_factor(c[:-1,:-1]),np.eye(len(t)-1))
        gain=c[-1,:-1]@self.prec
        self.sd=np.sqrt(c[-1,-1]-gain@c[:-1,-1])
        self.zero=self.base[-1]+gain@self.y[:-1]
        self.obs=y[-1]
        self.innov=np.r_[-gain,1.]/self.sd
        self.Y=(self.obs-self.zero)/self.sd
        self.z=self.prec@self.y[:-1]
        self.gt={}
        for j in np.flatnonzero(g):
            trans=[v for v in rows('transits.csv') if v['visit']==self.ids[j]]
            if rise_transit is not None and self.ids[j]=='35':trans=selected
            w=np.array([float(v['g_e'])**-2 for v in trans])
            ts=np.array([float(v['t']) for v in trans])
            self.gt[j]=ts,w/w.sum()
            assert abs(ts@w/w.sum()-t[j])<2.e-6,(j,t[j],ts@w/w.sum())

class Nodes:
    """Compress only template evaluation. Preserve all data, including within-night covariance."""
    def __init__(self,ev,level=0):
        self.ev=ev
        self.level=level
        keys={}
        for i,t in enumerate(ev.t):
            if ev.g[i] or not level:k=('row',i)
            else:
                k0=0 if t<18 else (1 if t<76 else 2)
                dt={1:(5.,.35,5.),2:(10.,.65,10.),3:(14.,1.,14.)}[level][k0]
                k=(k0,int(np.floor((t+.4)/dt)))
            keys.setdefault(k,[]).append(i)
        ts=[]; dest=[]; gw=[]; bi=[]; labels=np.empty(len(ev.t),int)
        for key,ids in keys.items():
            i=ids[0]
            if ev.g[i]:
                t,w=ev.gt[i]
                labels[i]=len(bi)
                bi.append(3)
                dest.extend([labels[i]]*len(t));gw.extend(w);ts.extend(t)
            else:
                ti=len(ts)
                ts.append(np.average(ev.t[ids],weights=ev.e[ids]**-2))
                seen={}
                for j in ids:
                    k=ev.bi[j]
                    if k not in seen:
                        seen[k]=len(bi);bi.append(k);dest.append(seen[k]);gw.append(1.)
                    labels[j]=seen[k]
        # The compact curve has one magnification per time node, with
        # different SEDs for measurements of different bands at that node.
        idx=[]; i=0; c=0; more=[]
        for key,ids in keys.items():
            j=ids[0]
            if ev.g[j]:
                t,w=ev.gt[j];idx.append(i)
                if len(w)>1:more.append((c,i,w))
                i+=len(w);c+=1
            else:
                n=len(np.unique(labels[ids]));idx.extend([i]*n);c+=n;i+=1
        self.idx=np.array(idx);self.more=more; self.bi=np.array(bi)
        self.t=np.array(ts)
        self.labels=labels
        assert labels[-1]==len(bi)-1 and i==len(ts)
        if not level:
            self.Q=ev.prec; self.az=ev.z; self.k=ev.innov
        else:
            P=np.eye(len(bi))[labels]
            z=P[:-1,:-1]
            self.Q=(z.T@ev.prec)@z
            self.az=z.T@ev.z
            self.k=P.T@ev.innov
    def collapse(self,x):
        y=x[:,self.idx].copy(order='C')
        for j,i,w in self.more:
            y[:,j]=x[:,i:i+len(w)]@w
        return y
    def colored(self,x,sed):
        return self.collapse(x)*sed[:,self.bi]
    def stat(self,h,training=True):
        a=h[:,:-1]
        out=(np.einsum('ij,ij->i',a@self.Q,a),a@self.az)
        if training:return out
        return (*out,h@self.k)
