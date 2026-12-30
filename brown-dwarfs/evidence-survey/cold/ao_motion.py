"""Relative dynamics of G 124-62 BC with a withheld Gaia diagnostic.

Conditioning uses measured HST and Keck pixel differences, one pair per
night and a common systematic per camera. 'catalog' versions add only
the relative position of the Gaia environment entries. The environment
proper motions and the discrepant parallaxes are tests and never priors.
"""
from select_list import *
from scipy.stats import qmc
from scipy.special import logsumexp,ndtri
import os,sys,zlib
import numpy as np
AO=P/'ao';OUT=AO/'motion';BASE=P.parent/'outputs'/'aomove'
J=1047.35;Y=365.25;T=2.*np.pi;REF=57936.375
rows=rd(AO/'bc_epoch.csv');cat=rows[-1]
pi=float(next(r['plx_A']for r in rd(P/'targets.csv')if r['key']=='w02'))
def qstats(a,k,x,w):
    j=x.argsort()
    p=np.interp([.05,.16,.5,.84,.95],np.cumsum(w[j])-.5*w[j],x[j])
    for tag,z in zip(['05','16','50','84','95'],p):a[k+tag]=z
def prepare(mode):
    tags=set(mode.split('_'))
    d=rows[:-1] if 'hold'in tags else rows
    if 'late'in tags:d=d[:6]+d[8:]
    if 'skipK'in tags:d=[v for v in d if v['series']!='K']
    if 'onlyH'in tags:d=d[:6]
    C=np.zeros((len(d),len(d)))
    t=np.array([(float(r['mjd'])-REF)/Y for r in d])
    z=np.zeros((len(d),2))
    for i,r in enumerate(d):
        a=r['series'];q=r['date']
        z[i]=[float(r['E']),float(r['N'])]
        for test in ('free','area','soft','core'):
            if test in tags and r[test+'_e']and (a=='K' or test=='free'):
                z[i]=[float(r[test+'_e']),float(r[test+'_n'])]
        if a=='H':s=2.6
        elif a=='K':s=3. if q=='2014-03-14'else 7.
        else:s=2.5
        if 'double'in tags:s*=2.
        if 'tight'in tags:s*=.65
        if 'point'in tags and a=='G':s=.65
        C[i,i]=s*s
    for a,s in [('K',2.5),('H',1.2)]:
        v=np.array([r['series']==a for r in d],float)
        C+=np.outer(v,v)*s**2
    return t,z,C
def ellipse(t,p,e,x,speed=False):
    # p, e and x are per-sample vectors. x=mean anomaly in cycles at Gaia.
    e=e[:,None];p=p[:,None]
    M=T*((t[None,:]/p+x[:,None]+.5)%1.-.5)
    u=M+.85*np.copysign(e,M)
    for _ in range(16):
        a=(u-e*np.sin(u)-M)/(1.-e*np.cos(u));u-=a
        if np.max(abs(a))<1.e-12:break
    assert np.max(abs(u-e*np.sin(u)-M))<1.e-10
    h=np.sqrt(1.-e*e);sn=np.sin(u);co=np.cos(u)
    if speed:return np.stack((-sn,h*co),axis=2)*(T/(p*(1.-e*co)))[:,:,None]
    return np.stack((co-e,h*sn),axis=2)
def predict(R,t,speed=False):
    x=ellipse(t,R[:,0],R[:,1],R[:,2],speed)
    return x@R[:,3:].reshape(-1,2,2)
def projection(t,z,C,u,logp):
    n=len(u)
    p=12.*np.exp(u[:,0]*logp)
    e=.975*u[:,1];L=u[:,2]-.5
    M=ellipse(t,p,e,L)
    # Independent, identical measurement covariance on each tangent axis.
    S=M.transpose(0,2,1)@np.linalg.inv(C)
    H=S@M;V=np.linalg.inv(H);b=V@S@z
    residual=z[None]-M@b
    chi=np.sum(residual*(np.linalg.inv(C)@residual),axis=(1,2))
    logref=-(len(t)-2)*np.log(T)-np.linalg.slogdet(C)[1]-np.linalg.slogdet(H)[1]-.5*chi
    normals=ndtri(u[:,3:]).reshape(-1,2,2)
    R=b+np.linalg.cholesky(V)@normals
    # The proper density of a physical TI matrix under random cos(i),
    # node in [0,pi) and pericentre in [0,2pi). alpha scales as M^(1/3).
    A,B,C0,D=R.reshape(n,4).T
    d=np.hypot(A+D,B-C0);m=np.hypot(A-D,B+C0)
    a=.5*(d+m);c=(d-m)/(d+m)
    assert max(abs(a*a*c-(A*D-B*C0)))<1.e-5
    mass=(a/pi)**3*J/p**2
    logm=np.log(3./(T*T))-4.*np.log(a)-np.log1p(-c*c)
    q=logref+logm
    pars=np.c_[p,e,L,R.reshape(n,4)]
    return pars,mass,q,c,a,chi
def validate(t,z,C,pars,q):
    # Bracket the eccentric anomaly, use whitening and a joint 4-column
    # QR, then divide by the Gaussian proposal density at this very draw.
    from scipy.optimize import brentq
    from scipy.linalg import block_diag,solve_triangular
    a=[]
    for row,ref in zip(pars[:16],q[:16]):
        p,e,x=row[:3];R=row[3:].reshape(2,2)
        M=T*((t/p+x+.5)%1.-.5)
        E=np.array([brentq(lambda y:y-e*np.sin(y)-m,-3.15,3.15,xtol=1.e-14)for m in M])
        sky=np.c_[np.cos(E)-e,np.sqrt(1.-e*e)*np.sin(E)]
        D=block_diag(sky,sky);W=block_diag(C,C);L=np.linalg.cholesky(W)
        g=solve_triangular(L,np.c_[D,z.T.ravel()],lower=True)
        b,h=np.linalg.qr(g[:,:-1]);mu=solve_triangular(h,b.T@g[:,-1])
        y=R.T.ravel()
        d=g[:,:-1]@y-g[:,-1]
        v=h@(y-mu)
        logp=-.5*(d@d+len(d)*np.log(T))-np.log(np.diag(L)).sum()
        normal=-.5*(v@v+4.*np.log(T))+np.log(abs(np.diag(h))).sum()
        A,B=np.linalg.svd(R,compute_uv=False)
        prior=np.log(3.)-np.log(4.*np.pi**2)-np.log(1.-B**2/A**2)-4.*np.log(A)
        a.append(abs(ref-(logp-normal+prior)))
    assert max(a)<1.e-6,max(a)
    return max(a)
def rivals(t,z,C):
    # Broad normalized priors at the mid-date, with and without curvature.
    t=t-np.mean(t)
    info={}
    for k,cols in [('line',[1000.+0*t,60.*t]),('quad',[1000.+0*t,60.*t,t**2]),('cubic',[1000.+0*t,60.*t,t**2,.25*t**3/6.])]:
        V=C+np.array(cols).T@np.array(cols)
        b=np.linalg.solve(np.linalg.cholesky(V),z)
        info['ln_'+k]=-len(t)*np.log(T)-np.linalg.slogdet(V)[1]-.5*np.sum(b*b)
    return info
def angular(r):
    return np.degrees(np.arctan2(r[...,0],r[...,1]))%360.
def summary(seed,mode,rep,tag,prior,n,pars,mass,q,c,a,chi,info):
    if prior=='log':
        post=np.where((mass>=50.)&(mass<=300.),q-np.log(np.log(6.)),-np.inf)
    else:
        from scipy.special import ndtr
        # External scale, merely a sensitivity tied to published values.
        denom=ndtr(5.)-ndtr(-100./30.)
        post=np.where((mass>=50.)&(mass<=300.),q+np.log(mass/(30.*np.sqrt(T)*denom))-.5*((mass-150.)/30.)**2,-np.inf)
    w=np.exp(post-logsumexp(post))
    assert np.isfinite(w).all()
    summary=dict(tag=tag,key='w02',mode=mode,prior=prior,seed=seed,rep=rep,draws=n,valid=np.isfinite(post).sum(),
        logz=logsumexp(post)-np.log(n),ess=1./(w@w),peak=max(w),half=abs(logsumexp(post[:n//2])-logsumexp(post[n//2:])),**info)
    # Tests at the reference epoch are external for holdout runs.
    z=predict(pars,np.zeros(1))[:,0];v=predict(pars,np.zeros(1),True)[:,0]
    x=np.array([float(cat[k])for k in ('E','N','pmE','pmN')])
    err=np.c_[z,v]-x
    test=dict(period=pars[:,0],e=pars[:,1],mass=mass,alpha=a,semimajor=a/pi,incl=np.degrees(np.arccos(-c)),
         chi=chi,pericentre=a/pi*(1.-pars[:,1]),east=z[:,0],north=z[:,1],sep=np.linalg.norm(z,axis=1),theta=angular(z),
         pmE=v[:,0],pmN=v[:,1],pmSep=np.linalg.norm(v,axis=1),posError=np.linalg.norm(err[:,:2],axis=1),
         motError=np.linalg.norm(err[:,2:],axis=1))
    ok=w>1.e-14
    for k,e in test.items():qstats(summary,k,e[ok],w[ok]/w[ok].sum())
    summary.update(p_gt160=w@(mass>160.),p_gt200=w@(mass>200.),p_pos5=w@(test['posError']<5.),
        p_pm2=w@(test['motError']<2.),p_dir=w@(test['pmE']<x[2]))
    out=f'{tag}_{mode}_{prior}_{rep}'
    if prior=='log':
        np.savez_compressed(BASE/(out+'.npz'),pars=pars[ok],w=w[ok],q=post[ok],mass=mass[ok],chi=chi[ok])
    print(out,*[round(summary[k],4)for k in ['logz','ln_line','mass50','period50','posError50','motError50','ess','peak']],flush=True)
    return summary
def run(tag,mode,rep,power):
    t,z,C=prepare(mode)
    seed=zlib.crc32(f'BCmotion_{tag}_{mode}_{rep}'.encode())
    U=qmc.Sobol(7,seed=seed).random_base2(power)
    groups=[]
    for i in range(0,len(U),8192):
        h=projection(t,z,C,U[i:i+8192],np.log(250.))
        if not i:err=validate(t,z,C,h[0],h[2])
        groups.append(h)
    pars,mass,q,c,a,chi=[np.concatenate(b)for b in zip(*groups)]
    info=dict(qr=err,nrow=len(t),**rivals(t,z,C))
    BASE.mkdir(exist_ok=True,parents=True);OUT.mkdir(exist_ok=True,parents=True)
    ds=[summary(seed,mode,rep,tag,law,len(U),pars,mass,q,c,a,chi,info)for law in ('log','scale')]
    save(OUT/f'{tag}_{mode}_{rep}.csv',ds)
if __name__=='__main__':
    tag,modes,power=sys.argv[1:4]
    keys=modes.split(',')
    r,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(keys))
    run(tag,keys[j],r,int(power))
