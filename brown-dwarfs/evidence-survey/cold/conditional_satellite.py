"""Satellite evidence from the B track as a function of parallax.

Hold the distance fixed when applying the Kepler scaling and use a
calibration discrepancy for the two measured parallaxes. With only a
shared parallax, every model on A gives a positive weighted average of
the same profile, with weights from the null on B. This identity does
not apply to a shared attitude model or truncations that couple A and B.
"""
from host_link import Companion,Linear,predict,J,T,Y,RJ,rd,save,WIN,P,product,qstats
import os,zlib,sys
from types import SimpleNamespace
import numpy as np
from scipy.special import logsumexp
from scipy.stats import qmc

def config(key,setting,mass=0.,order=44):
    src=next(r for r in rd(P/'targets.csv')if r['key']==key)
    p0={'w23':21.59,'w30':20.75}.get(key,round(float(src['plx_A']),3))
    m=mass or float(src['fiducial_B_jupiter'])
    assert p0>4. and m>10.
    a=SimpleNamespace(plx=p0,t=np.array([-100.]))
    mode=setting if setting in ('strict','agis','median','all')else 'standard'
    B=Companion(a,key,mode,dict(tight=.04,loose=3.).get(setting,.2),setting=='scaled',order)
    B.m=m
    if setting in ('quadratic','angular','combined'):
        A=B.linear.A;extra=[]
        if setting in ('quadratic','combined'):extra.append(B.t[:,None]**2*B.U)
        if setting in ('angular','combined'):
            h=np.arctan2(*B.U.T)[:,None]*np.array([2.,3.,5.])
            extra.extend([np.cos(h),np.sin(h)])
        B.linear=Linear(np.column_stack([A[:,:-1]]+extra+[A[:,-1]]),B.sigma,.025,12.,.2,order)
    return B

def orbit(B,u,law):
    # m is the TOTAL at B. Reject mass inversions via the prior limit.
    hi=min(13.,B.m*.50)
    mp=hi**u[:,0] if law=='high'else B.m*.001*100.**u[:,0]
    p=.5*600.**u[:,1];r=(B.m/J*(p/Y)**2)**(1./3.)
    e=u[:,2]*np.minimum(.70,1.-3.*RJ/r)
    assert min(e)>=0. and max(mp)<.5*B.m
    c=2.*u[:,3]-1.;w=T*u[:,4];node=T*u[:,5]
    a,b=np.cos(node),np.sin(node);g,d=np.cos(w),np.sin(w)
    alpha=r*(mp/B.m)
    h=np.c_[p/Y,e,u[:,6]-.5,alpha[:,None]*np.c_[a*g-b*c*d,b*g+a*c*d,-a*d-b*c*g,-b*d+a*c*g]]
    return B.project(h),np.c_[mp,p,alpha]
class Profile:
    def __init__(self,B,p):
        self.B=B;self.p=p;L=B.linear
        self.ur=(L.K@B.u).T;self.pr=(L.K@B.pf).T
        self.F=B.u-(p-B.plx)[:,None]*B.pf
        self.baseline=L.terms(self.F)
        self.ln=logsumexp(self.baseline,axis=1)
        self.w=self.baseline-self.ln[:,None]
        self.check=L.test(self.F)
        self.fine=Linear(L.A,B.sigma,.025,12.,L.S,max(84,len(L.j)+38))
        self.quad=max(abs(logsumexp(self.fine.terms(self.F),axis=1)-self.ln))
        self.proj=0.
    def likelihood(self,g,test=False):
        B=self.B;L=B.linear
        q=(g**2@L.w.T-((g@L.W).reshape(len(g),len(L.j),-1)**2).sum(2))
        u=g@self.ur;v=g@self.pr
        assert q.min()>-1.e-8
        ans=[]
        for i,p in enumerate(self.p):
            ans.append(logsumexp(self.w[i]+p*u-(p*(p-B.plx))*v-(.5*p*p)*q,axis=1))
            if test:
                sl=np.arange(min(21,len(g)))
                r=self.F[i]-p*g[sl];ref=ans[-1][sl]+self.ln[i]
                self.proj=max(self.proj,max(abs(B.value(np.full(len(sl),p),p*g[sl])-ref)))
                self.quad=max(self.quad,max(abs(logsumexp(self.fine.terms(r),axis=1)-ref)))
                self.check=max(self.check,L.test(r))
        assert max(self.proj,self.check)<2.e-6
        return np.stack(ans,axis=1)
def relative(l):
    z=logsumexp(l);w=np.exp(l-z)
    return dict(ln=z-np.log(len(l)),ess=1./(w@w),peak=max(w),
                half=logsumexp(l[:len(l)//2])-logsumexp(l[len(l)//2:])),w
def run(tag,key,setting,mb,rep,power,dense):
    B=config(key,setting,mb,96 if tag=='condHigh'else 44)
    stream='condWide'if tag=='condHigh'else tag
    seed=zlib.crc32(f'{stream}_{key}_{rep}'.encode())
    u=qmc.Sobol(7,seed=seed).random_base2(power)
    off=np.array([0.,.125,.25,.375,.5,.625,.75,.875,1.,1.25,1.5,1.75,2.,2.5,3.] if dense else [0.,.25,.5,1.,2.])
    p=B.plx+np.r_[-off[:0:-1],off]
    s=Profile(B,p)
    lab=dict(tag=tag,key=key,spec=setting,mass=B.m,pi0=B.plx,seed=seed,n=len(u),nB=B.n,flag=B.flags,
             sigma=B.linear.S,rank=len(B.linear.A.T),rep=rep)
    out=[];cells=[]
    for law in ('high','broad'):
        ll=[];x=[]
        for j in range(0,len(u),2048):
            g,z=orbit(B,u[j:j+2048],law)
            ll.append(s.likelihood(g,j==0));x.append(z)
        l=np.vstack(ll);m,t,a=np.vstack(x).T
        for i,pi in enumerate(p):
            c,w=relative(l[:,i])
            part=dict(**lab,law=law,plx=pi,delta=round(pi-B.plx,8),null=s.ln[i])
            row=dict(**part,**c,check=s.check,projection=s.proj,quadrature=s.quad)
            if pi==B.plx:
                for name,col in [('m',m),('P',t),('alpha',a*pi)]:
                    qstats(row,name,col,w);qstats(row,'ref_'+name,col,np.full(len(m),1./len(m)))
            if abs(pi-B.plx)in ((0.,.5,1.,2.) if dense else (0.,)) and law=='high':
                for lo,hi in [(.5,3.),(3.,10.),(10.,30.),(30.,100.),(100.,300.),(.5,300.)]:
                    for low,high in [(1.,5.),(5.,9.),(9.,13.),(5.,13.)]:
                        k=(t>=lo)&(t<hi)&(m>=low)&(m<high)
                        if k.sum()<64:continue
                        v,_=relative(l[k,i])
                        cells.append(dict(**part,lo=lo,hi=hi,low=low,high=min(high,B.m*.5),used=k.sum(),**v))
            out.append(row)
        print(key,setting,B.m,rep,law,np.exp((logsumexp(l,axis=0)-np.log(len(u))).min()),min(x['ln'] for x in out),max(x['ln'] for x in out),s.check,s.proj,s.quad,flush=True)
    d=WIN/tag;d.mkdir(exist_ok=True)
    stem=f'{key}_{setting}_{mb}_{rep}.csv'
    save(d/('stats_'+stem),out,list(dict.fromkeys(k for r in out for k in r)))
    if cells:save(d/('cells_'+stem),list({tuple(z.values()):z for z in cells}.values()))

if __name__=='__main__':
    tag,keys,forms,masses,power,dense=sys.argv[1:7]
    systems=keys.split(',')if keys!='wide'else ['w%02d'%i for i in range(1,35)if i not in (2,22,23,30,33)]
    tasks=list(product(systems,forms.split(','),map(float,masses.split(','))))
    rep,k=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(tasks))
    if len(sys.argv)>7:
        assert rep==0
        for i in range(int(sys.argv[7])):
            run(tag,*tasks[k],i,int(power),int(dense))
    else:run(tag,*tasks[k],rep,int(power),int(dense))
