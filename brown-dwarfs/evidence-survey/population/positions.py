"""Independent single-source likelihood for Gaia DR4. Units mas, days and M_J.
The projected noise is evaluated using the same orthonormal contrasts for
the satellite and no-satellite model. Integrate extra white noise in both.
"""
from files import *
import sys,os,argparse,functools,zlib
import numpy as np
from scipy.special import logsumexp,roots_legendre
from scipy.stats import qmc
from scipy.optimize import brentq
J=1047.35
T=math.tau
Z=read(I/'positions.csv')
META={r['key']:r for r in read(I/'sample.csv')if r['reference']=='1'}
TESTS=read(I/'tests.csv')
class Track:
    def __init__(self,k,angles=False):
        r=META[k];self.k=k
        a=[z for z in Z if z['key']==k]
        assert len(a)==int(r['nB']) and len(a)==len({z['transit_id']for z in a})
        t,u,v,pf,col,y,s=np.array([number(z,'t','u','v','pf','colour','y','scaled') for z in a]).T
        assert max(abs(u*u+v*v-1.))<1.e-5 and min(s)>0
        self.t,self.u,self.v,self.y,self.s=t,u,v,y,s
        self.mb,self.pi=number(r,'MB','pi')
        z=t/365.25
        self.x=X=np.c_[u,v,z*u,z*v,col,z*z*u,z*z*v,pf]
        if angles:
            h=np.arctan2(u,v)
            self.x=X=np.c_[X,np.cos(3*h),np.sin(3*h),np.cos(5*h),np.sin(5*h)]
        assert np.linalg.matrix_rank(X)==X.shape[1]
        U=np.linalg.qr(X,mode='complete')[0][:,X.shape[1]:]
        self.lam,V=np.linalg.eigh((U.T*(s*s))@U)
        self.R=U@V
        self.r=self.y@self.R
        assert np.max(abs(self.R.T@X))<1.e-9 and min(self.lam)>0
    def replay(self):
        ref=one(TESTS,key=self.k,mode='solo')
        j=float(ref['jB'])
        # Check the archived full grid using only the position data of B.
        weights=1/np.sqrt(self.lam+.2**2+j*j)
        data=self.r*weights
        f=np.linspace(1/300.,1/10.,int(ref['nfreq']))
        h=T*np.outer(f,self.t);c=np.cos(h);s=np.sin(h)
        design=np.stack((self.u*c,self.u*s,self.v*c,self.v*s),axis=-1)
        basis=np.linalg.qr((self.R*weights).T@design,mode='reduced')[0]
        gains=np.sum((basis.transpose(0,2,1)@data)**2,axis=1)
        imax=int(np.argmax(gains));gain=float(gains[imax]);p=1./f[imax]
        assert abs(gain-float(ref['dB']))<5.e-6 and abs(p-float(ref['PB']))<1.e-6,(self.k,gain,ref)
        return dict(key=self.k,n=len(self.t),rank=len(self.r),period=p,score=gain,
                    delta=abs(gain-float(ref['dB'])),threshold=ref['cut'],pass_B=int(gain>float(ref['cut'])))
    def motion(self,x,low=100.,hi=300.):
        # Integrate both antipodal sky orientations analytically below.
        p=low*(hi/low)**x[:,0]
        M=T*((self.t[None,:]/p[:,None]+x[:,1:2]+.5)%1.-.5)
        e=.8*x[:,2:3]
        E=M+.85*e*np.sign(np.sin(M))
        for _ in range(16):
            change=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
            E-=change
            if np.max(abs(change))<2.e-12:break
        assert np.max(abs(E-e*np.sin(E)-M))<2.e-10
        a=np.cos(E)-e;b=np.sqrt(1.-e*e)*np.sin(E)
        i=2*x[:,3:4]-1.;node=np.pi*x[:,4:5];w=T*x[:,5:6]
        h=a*np.cos(w)-b*np.sin(w);l=i*(a*np.sin(w)+b*np.cos(w))
        c=np.cos(node);s=np.sin(node)
        size=self.pi*((self.mb/J)*(p/365.25)**2)**(1./3)
        return size[:,None]*((h*c-l*s)*self.u+(h*s+l*c)*self.v)
    @property
    def nodes(self):
        # Densely sampled tracks need a finer integration over white noise.
        return 96 if len(self.t)>150 else 48
    def grid(self,floor=.2,n=None,scale=1.):
        # Half-Cauchy(0,scale) in mas, truncated at 20. The common
        # normalizing constant cancels in the evidence ratio.
        h,w=roots_legendre(n or self.nodes)
        a=.5*(h+1)*math.asinh(20./.05)
        j=.05*np.sinh(a)
        log_prior=np.log(w*np.cosh(a)/(1.+(j/scale)**2))
        inv=1./(self.lam[:,None]+floor**2+j**2)
        logw=log_prior+.5*np.log(inv).sum(0)-.5*(self.r*self.r)@inv
        return inv,logw-logsumexp(logw),j
    def ratios(self,motion,fractions,floor=.2,n=None,scale=1.):
        v=motion@self.R
        inv,w,_=self.grid(floor,n,scale)
        linear=(v*self.r)@inv
        quad=-.5*(v*v)@inv
        for tag,q in fractions.items():
            q=np.asarray(q).reshape(-1,1)
            # Opposite nodes have the same quadratic form.
            linearq=linear*q
            L=w+quad*(q*q)+np.logaddexp(linearq,-linearq)-math.log(2.)
            yield tag,logsumexp(L,axis=1)
def moments(key,model,rep,period,tag,y):
    t=logsumexp(y)
    return dict(key=key,model=model,rep=rep,low=period,high=300,law=tag,n=len(y),
        lnBF=t-math.log(len(y)),BF=math.exp(t-math.log(len(y))),
        ess=math.exp(2*t-logsumexp(2*y)),max_weight=math.exp(max(y)-t))
def work(k,model,rep,pow2):
    a=Track(k,model=='harmonics')
    seed=zlib.crc32(('orbital'+k).encode())%100000000+rep
    x=qmc.Sobol(7,scramble=True,seed=seed).random_base2(pow2)
    floor=.45 if model=='floor45'else .20
    scale=.3 if model=='jitter03' else 1.
    nodes=144 if model=='quadrature'else a.nodes
    q={'oneMJ':1./a.mb,'q03':.03,'q10':.10,'q03to10':.03*(.1/.03)**x[:,6],
        'q05to10':.05*2.**x[:,6],'q08to10':.08*1.25**x[:,6],
        'broad':.001*100.**x[:,6]}
    if model=='nominal':
        q['lowMass10']=.1*(30./a.mb)**(1./3)
        q['highMass10']=.1*(75./a.mb)**(1./3)
    for low in ([100,10] if model=='nominal' else [100]):
        y=a.motion(x,float(low))
        b=q if low==100 else {tag:q[tag]for tag in ('q10','q03to10','broad')}
        for tag,z in a.ratios(y,b,floor,nodes,scale):yield moments(k,model,rep,low,tag,z)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--models',default='nominal')
    p.add_argument('--keys',default='all')
    p.add_argument('--rep',type=int,default=4)
    p.add_argument('--power',type=int,default=11)
    p.add_argument('--output',default='likelihood.csv')
    g=p.parse_args();rows=[];replay=[]
    keys=sorted(META)if g.keys=='all'else g.keys.split(',')
    for k in keys:
        v=Track(k).replay()
        replay.append(v)
        for model in g.models.split(','):
            assert model in ('nominal','harmonics','quadrature','floor45','jitter03')
            for j in range(g.rep):rows.extend(work(k,model,j,g.power))
        print(k,len(rows),v['delta'],flush=True)
    save(O/g.output,rows)
    if g.keys=='all'and g.output=='likelihood.csv':save(O/'replay.csv',replay)
if __name__=='__main__':main()
