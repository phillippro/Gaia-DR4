"""Physical masses conditional on RV ephemerides. Marginalize K analytically, then sample its conditional Gaussian."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from model import pi,AU,mj,resid
import model as md
import numpy as np,pandas as pd
from scipy.stats import qmc
from multiprocessing import get_context
import sys
def project(x):
    r=resid(x.qr,np.column_stack([p.u for p in x.planets])/x.er[:,None])
    a=resid(x.qa,np.column_stack([p.A for p in x.planets])/x.err[:,None])
    return r.T@r,r.T@x.yrv,a.T@a,a.T@x.ya
def trial(x,proj,q):
    rr,ry,aa,ay=proj
    G=[];H=[];Z=[]
    for i,p in enumerate(x.planets):
        c=q[:,2*i];o=q[:,2*i+1]
        # Units of angular semimajor axis (mas) per m/s of radial velocity K.
        alpha=x.pl*p.orb[0]/(2*pi*AU)*np.sqrt((1-p.orb[1]**2)/np.maximum(1e-10,1-c*c))
        B=np.c_[np.cos(o),np.sin(o),-np.sin(o)*c,np.cos(o)*c]*alpha[:,None]
        sl=slice(4*i,4*i+4)
        G.append(B)
        H.append(rr[i,i]+np.sum((B@aa[sl,sl])*B,axis=1))
        Z.append(ry[i]+B@ay[sl])
    if len(G)==1:
        mu=Z[0]/H[0];sd=1/np.sqrt(H[0])
        return .5*(Z[0]*mu-np.log(H[0])),[mu],[sd],None
    cross=rr[0,1]+np.sum((G[0]@aa[:4,4:])*G[1],axis=1)
    det=H[0]*H[1]-cross**2
    mu0=(H[1]*Z[0]-cross*Z[1])/det;mu1=(H[0]*Z[1]-cross*Z[0])/det
    return .5*(Z[0]*mu0+Z[1]*mu1-np.log(det)),[mu0,mu1],[np.sqrt(H[1]/det),np.sqrt(H[0]/det)],-cross/np.sqrt(H[0]*H[1])
def draw(x,seed,scale=1):
    from scipy.special import logsumexp
    rng=np.random.default_rng(seed)
    rr,ry,aa,ay=project(x)
    p1=(rr,ry,aa/scale**2,ay/scale**2)
    n=len(x.planets);dim=n*2
    # Uniform poles mixed with logarithmic resolution near face-on orientations.
    u=qmc.Sobol(dim+1,scramble=True,seed=seed).random_base2(16 if n==1 else 19)
    q=u[:,:dim].copy()
    q[:,1::2]*=2*pi
    logw=0
    for j in range(n):
        v=q[:,2*j]-.5
        pole=(abs(v)>.4)
        dist=np.where(pole,np.exp(-16*(abs(v)-.4)/.1),1-abs(v)/.4)
        q[:,2*j]=np.sign(v)*(1-dist)
        logw=logw-np.log(.8+.2*(dist>np.exp(-16))/(16*np.maximum(1e-12,dist)))
    ll,mu,sd,rho=trial(x,p1,q)
    # Truncation is negligible for strong K evidence. Reject negative draws below.
    logw+=ll
    prob=np.exp(logw-logsumexp(logw));ess=1/np.sum(prob**2)
    key=rng.choice(len(q),size=8192,p=prob/prob.sum());samples=q[key]
    zz=rng.standard_normal((n,len(key)))
    if n==2:zz[1]=rho[key]*zz[0]+np.sqrt(1-rho[key]**2)*zz[1]
    K=np.column_stack([mu[i][key]+sd[i][key]*zz[i] for i in range(n)])
    keep=(K>0).all(axis=1)
    samples=samples[keep];K=K[keep];m=[]
    for j,p in enumerate(x.planets):
        ax=K[:,j]*p.orb[0]*np.sqrt(1-p.orb[1]**2)/(2*pi*AU*np.sqrt(1-samples[:,j*2]**2))
        mass=ax*(x.M/p.orb[0])**(2/3)
        for _ in range(12):mass=ax*((x.M+mass)/p.orb[0])**(2/3)
        m.append(mass*mj)
    return np.column_stack(m),ess,K
def work(name):
    x=md.observations(name);dets=[];post=[]
    for kind,scale in [('nom',1),('wide',2),('check',1)]:
        masses,ess,K=draw(x,int(x.row.hip)+{'nom':110,'check':8709,'wide':7712}[kind],scale)
        ss=np.zeros((len(masses),4),dtype='i1')
        for j,p in enumerate(x.planets):
            m=masses[:,j]; a=p.a
            A=(a<4)&(m>=.1)&(m<13);B=(a>=4)&(m>=.3)&(m<3)
            hit=int(screen.loc[name,'det'+p.j])
            rvhit=int(screen.loc[name,'rv'+p.j])
            accepted=screen.loc[name]
            tight=int(accepted['tight'+p.j])
            for i,ok in enumerate([hit,rvhit,tight,hit*(p.status=='K')]):
                ss[:,i]|=ok*(A.astype('i1')+2*B.astype('i1'))
            lo,med,hi=np.quantile(m,[.16,.5,.84])
            dets.append(dict(name=name,hip=int(x.row.hip),source_id=x.sid,idx=p.j,flag=p.status,fit=kind,a=a,axis_lo=p.lo,axis_hi=p.hi,cls_msini=p.ms,P_yr=p.period,e=p.orb[1],K=np.median(K[:,j]),K_cls=p.k,m16=lo,m50=med,m84=hi,pA=A.mean(),pB=B.mean(),period_hit=hit,rv_hit=rvhit,tight_hit=tight,sobol_ess=ess))
        for i,tag in enumerate(['joint','rv','tight','known']):
            f=np.bincount(ss[:,i],minlength=4)/len(masses)
            post.append([name,kind,tag,*f])
    return dets,post
if __name__=='__main__':
    names=md.load()
    screen=pd.read_csv('results/windows.csv',dtype={'name':str}).set_index('name')
    jobs=list(screen.index[screen.cat>0]); d=[];p=[]
    with get_context('fork').Pool(5) as pool:
        for a,b in pool.imap(work,jobs):d+=a;p+=b
    df=pd.DataFrame(d);prob=pd.DataFrame(p,columns='name fit search p0 pA pB pAB'.split())
    df.to_csv('results/masses.csv',index=False)
    prob.to_csv('results/host_probabilities.csv',index=False)
    print(df.loc[df.fit=='nom',['name','idx','flag','a','cls_msini','m16','m50','m84','pA','pB','period_hit','sobol_ess']].round(3).to_string(index=False))
    print(prob.groupby(['fit','search'])[['pA','pB','pAB']].sum())
