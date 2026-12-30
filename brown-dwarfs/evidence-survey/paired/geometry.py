"""Gaia-only host discrimination with both absolute tracks.

The search for a short signal on B must survive both the look-elsewhere
effect and injected signals on A. As an independent check allow *separate*
position, motion and curvature on the two tracks. Neither a shared parallax
nor cross-scan calibration is imposed in the isolated alternative. Only the
shared solution borrows parallax information and uses within-visit errors.

All quantities here are conditional on the sampling and fitted noise.
They diagnose power and aliases, not posterior probabilities or limits.
"""
from likelihood import *
from check import orbit
from scipy.linalg import block_diag,null_space,solve_triangular
from scipy.optimize import brentq
from scipy.stats import qmc
from scipy.special import ndtr
from pathlib import Path
import sys,zlib,time
R=P/'geometry'
NSS={r['key']:r for r in read(D/'nss.csv')}
KEYS=list(SYSTEMS)
P0=10.;P1=300.
BANDS=[(10.,30.),(30.,100.),(100.,300.)]
FRACTIONS=[.003,.01,.03,.10,.20,.35]
def bits(t,span=.125):
    idx=np.argsort(t);y=np.zeros(len(t),int);y[idx]=np.cumsum(np.diff(t[idx],prepend=t[idx[0]])>span)
    return y
def project(A,s):
    z=A/s[:,None];return z@np.linalg.lstsq(z,np.eye(len(z)),rcond=1.e-10)[0]
def jitter(x,y,s):
    def g(j):
        V=np.hypot(s,j)
        d=y/V
        h=d-project(x,V)@d
        return h@h-(len(d)-np.linalg.matrix_rank(x))
    return brentq(g,0.,500.) if g(0.)>0 else 0.
def axes(key):
    if key in CLOSE:
        # Take only the scale from the null physical orbit, not the
        # residuals. The B component may cross the H-burning boundary.
        a=[read(P/'results'/('fit_%s_0_%d.csv'%(key,r)))[0] for r in [0,1]]
        return np.median([qrow(y,'pi50','MA50','MB50') for y in a],axis=0)
    A,B=SCALES[key]
    return float(GA[SYSTEMS[key]['a_id']]['parallax']),A*J,B
def columns(key,j,t,u,v,pf,col,degree,nss,angle):
    z=t/Y
    a=np.c_[u,v,z*u,z*v,col]
    for i in range(2,degree+1):a=np.c_[a,z**i*u,z**i*v]
    if angle:
        th=np.arctan2(u,v);a=np.c_[a,np.cos(3*th),np.sin(3*th),np.cos(5*th),np.sin(5*th)]
    if nss and key in NSS and NSS[key]['body']=='AB'[j]:
        p,e,per=qrow(NSS[key],'period','eccentricity','t_periastron')
        O,_=orbit(t,p,e,-per/p)
        a=np.c_[a,u*O[:,0],u*O[:,1],v*O[:,0],v*O[:,1]]
    return a
def spectral(t,u,v,f):
    phase=T*f[:,None]*t;C=np.cos(phase);S=np.sin(phase)
    return np.stack([u*C,u*S,v*C,v*S],axis=2)
def Wmatrix(C):return solve_triangular(np.linalg.cholesky(C),np.eye(len(C)),lower=True)
def adjust(x,y):
    w=np.linalg.lstsq(x,y,rcond=1.e-11)[0];a=y-x@w;return a@a
def compile_mat(x,H):
    b=H@x
    q,r=np.linalg.qr(b)
    assert np.min(abs(np.diagonal(r,axis1=1,axis2=2)))>1.e-9
    return q.transpose(0,2,1)
class Dual:
    def __init__(self,key,setting,over=5):
        self.key=key
        labels=setting.split('-');angle='angle' in labels;separate='solo' in labels
        nss=key in NSS and 'raw' not in labels
        degree=3 if (key in CLOSE or key in ['delorme','2m0219']) else 2
        if 'quad' in labels:degree=2
        rows,attrs,rho=scans(key,set())
        g=np.array(rows)
        t,u,v,y,s,pf,col,b,d,paired,_=g.T
        self.t=t;self.yraw=y;self.u=u;self.v=v
        S=[];sigma=[];eta=[];self.masks=[]
        for j in [0,1]:
            m=b==j;self.masks.append(m)
            A=columns(key,j,*(z[m] for z in (t,u,v,pf,col)),degree,nss,angle)
            X=np.c_[A,pf[m]]
            h=jitter(X,y[m],s[m])
            sigma.append(h)
            if separate:A=X
            block=np.zeros((len(g),A.shape[1]));block[m]=A;S.append(block)
        X=np.column_stack(S if separate else S+[pf])
        C=np.diag(s*s+np.array(sigma)[b.astype(int)]**2)
        j=np.where(paired>0.)[0]
        if not separate:C[j,j-1]=C[j-1,j]=rho
        self.C=C;self.X=X
        W=Wmatrix(C);H=null_space((W@X).T,rcond=1.e-11).T@W
        assert np.max(abs(H@X))<1.e-6 and np.max(abs(H@C@H.T-np.eye(len(H))))<1.e-7
        self.H=H;self.y=H@y;self.L=C@H.T;self.res=self.L@self.y
        self.pi,self.MA,self.MB=axes(key)
        f=np.linspace(1./P1,1./P0,1+int(np.ceil((1./P0-1./P1)*np.ptp(t)*over)))
        self.p=1./f;a=spectral(t,u,v,f)
        self.M=[];err=0.;bleed=0.
        beta=adjust(W@X,W@y)
        assert abs(beta-self.y@self.y)<1.e-5
        for i,m in enumerate(self.masks):
            x=a*m[None,:,None];q=compile_mat(x,H)
            self.M.append(q.reshape(-1,len(H)))
            for idx in (1,len(f)//2,-1):
                d=beta-adjust(W@np.c_[X,x[idx]],W@y)
                err=max(err,abs(d-np.sum((q[idx]@self.y)**2)))
            bleed=max(bleed,np.max(abs(self.M[-1]@H[:,~m])))
        assert err<2.e-5,(key,err)
        if separate:assert bleed<1.e-6
        self.meta=dict(key=key,setting=setting,degree=degree,nss=int(nss),angle=int(angle),
            nA=int((b==0).sum()),nB=int((b>0).sum()),n_pair=len(j),jA=sigma[0],jB=sigma[1],pi=self.pi,MA=self.MA,MB=self.MB,
            nfreq=len(f),dof=len(H),chi=beta,err=err,bleed=bleed)
    def waves(self,Z,h):
        return (Z@self.M[h].T).reshape(len(Z),-1,4)
    def peak(self,q):
        a=np.einsum('ijk,ijk->ij',q,q)
        return a.max(axis=1),self.p[a.argmax(axis=1)]
    def scan(self,Y):
        a,p=self.peak(self.waves(Y,0));b,q=self.peak(self.waves(Y,1))
        return np.c_[a,b],np.c_[p,q]
    def resample(self,rng,n,law):
        if law=='normal':return rng.normal(size=(n,len(self.y)))
        g=bits(self.t,3. if law=='block3' else .125)
        signs=2.*rng.integers(0,2,(n,g.max()+1))-1.
        return (signs[:,g]*self.res)@self.H.T
    def shape(self,unit,period):
        t=self.t[None,:]
        x,e,cosi,om,w=(unit*np.array([1.,.8,2.,T,T])).T;cosi-=1.
        M=T*((t/period[:,None]+x[:,None]+.5)%1.-.5)
        E=M.copy();e=e[:,None]
        for _ in range(13):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
        assert np.max(abs(E-e*np.sin(E)-M))<1.e-9
        a=np.cos(E)-e;b=np.sqrt(1.-e**2)*np.sin(E)
        v=lambda q:(np.cos(q[:,None]),np.sin(q[:,None]))
        c,s=v(w);r=a*c-b*s;y=cosi[:,None]*(a*s+b*c)
        c,s=v(om)
        return self.u*(r*c-y*s)+self.v*(r*s+y*c)
    def signal(self,unit,lo,hi,h):
        P=lo*(hi/lo)**unit[:,0]
        x=self.shape(unit[:,1:6],P)
        alpha=self.pi*((self.MB if h else self.MA)/J*(P/Y)**2)**(1./3)
        return P,alpha,(x*self.masks[h]*alpha[:,None])@self.H.T
    def host_signal(self,rng,n):
        U=rng.random((n,7));_,_,Z=self.signal(U,P0,P1,0)
        return Z*(.001*30.**U[:,6,None])
def rate(z,x):return (np.sum(z>=x)+1.)/(len(z)+1.)
def control(a,n,seed):
    rng=np.random.default_rng(seed)
    y,p=a.scan(a.y[None]);y=y[0];p=p[0];rows=[];cuts={}
    for label in ['normal','sign','block3','planet']:
        peaks=[]
        for j in range(0,n*2,128):
            m=min(n*2-j,128)
            obs=a.resample(rng,m,'normal' if label=='planet' else label)
            if label=='planet':obs+=a.host_signal(rng,m)
            peaks.append(a.scan(obs)[0])
        G=np.vstack(peaks);z=G.max(axis=1)
        cuts[label]=[np.quantile(z[:n],.99),np.quantile(G[:n,1],.99)]
        rows.append(dict(**a.meta,seed=seed,law=label,n=n,PA=p[0],PB=p[1],dA=y[0],dB=y[1],any99=cuts[label][0],B99=cuts[label][1],
           p_A=rate(z[n:],y[0]),p_B=rate(z[n:],y[1]),p_Bonly=rate(G[n:,1],y[1]),p_Aonly=rate(G[n:,0],y[0]),
           validation_b=np.mean(G[n:,1]>cuts[label][1]),validation_any=np.mean(z[n:]>cuts[label][0]),
           false_B_normal=np.mean(G[n:,1]>cuts['normal'][1])))
    # The trial with a planet present calibrates only the B statistic.
    return rows,max(cuts[k][0] for k in ['normal','sign','block3']),max(v[1] for v in cuts.values())
def trial(a,n,seed,lo,hi,cut,cb):
    U=qmc.Sobol(6,scramble=True,seed=seed).random_base2(int(np.log2(n)))
    rng=np.random.default_rng(seed+39002)
    p,alpha,y=a.signal(U,lo,hi,1)
    _,aa,s=a.signal(U,lo,hi,0)
    # The A clone gives identical B-A at every instant.
    s*=-alpha[:,None]/aa[:,None]
    clone=np.linalg.norm(y-s,axis=1)
    amp=np.linalg.norm(y,axis=1)
    count=np.zeros((len(FRACTIONS),8))
    for k in range(0,n,96):
        sl=slice(k,min(n,k+96));l=len(p[sl])
        error=a.resample(rng,l,'normal')
        A=a.waves(error,0);B=a.waves(error,1)
        bpl=a.waves(error+a.host_signal(rng,l),1)
        si=a.waves(a.resample(rng,l,'sign'),1)
        ay=a.waves(y[sl],0);by=a.waves(y[sl],1)
        ac=a.waves(s[sl],0);bc=a.waves(s[sl],1)
        for j,q in enumerate(FRACTIONS):
            xa,_=a.peak(A+q*ay);xb,per=a.peak(B+q*by)
            xbp,perp=a.peak(bpl+q*by);xbs,per_s=a.peak(si+q*by)
            a0,_=a.peak(A+q*ac);b0,_=a.peak(B+q*bc)
            # Distinct global host classification and a B-only test when
            # A may also carry its own signal.
            win=(xb>cut)&(xb>xa)
            count[j]+=np.array([win,win&(abs(per/p[sl]-1.)<.10),(xa>cut)&(xa>=xb),
               (b0>cut)&(b0>a0),xbp>cb,(xbp>cb)&(abs(perp/p[sl]-1.)<.1),xbs>cb,
               (xbs>cb)&(abs(per_s/p[sl]-1.)<.1)]).sum(axis=1)
    out=[]
    for frac,f in zip(FRACTIONS,count/n):
        out.append(dict(key=a.key,setting=a.meta['setting'],lo=lo,hi=hi,q=frac,m=frac*a.MB,alpha=np.median(alpha)*frac,
              threshold=cut,b_threshold=cb,n=n,seed=seed,forced_B=ndtr(.5*amp*frac).mean(),forced_host=ndtr(.5*clone*frac).mean(),
              site=f[0],period=f[1],wrong_A=f[2],wrong_B=f[3],planet=f[4],planet_period=f[5],sign=f[6],sign_period=f[7]))
    return out
def run(key,setting,n0=4096,n=1024):
    sd=zlib.crc32(('sg'+key+setting).encode('ascii'))%2**31
    start=time.time();R.mkdir(exist_ok=True)
    a=Dual(key,setting)
    stats,cut,cb=control(a,n0,sd)
    info=[]
    for i,(lo,hi) in enumerate(BANDS):
        info+=trial(a,n,sd+200+i,lo,hi,cut,cb)
    tag=key+'_'+setting
    write(R/('null_'+tag+'.csv'),stats);write(R/('bands_'+tag+'.csv'),info)
    print(tag,a.meta['err'],n0,n,cut,cb,time.time()-start,flush=True)
if __name__=='__main__':
    i=int(sys.argv[1]);keys=KEYS if sys.argv[2]=='all' else sys.argv[2].split(',')
    run(keys[i%len(keys)],sys.argv[3].split(',')[i//len(keys)],*map(int,sys.argv[4:]))

