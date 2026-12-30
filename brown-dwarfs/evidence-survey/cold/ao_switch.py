"""Blending model for the Gaia G 124-62 B epoch stream.

Use only HST and Keck orbit draws for the primary prediction. Resolve
an independent pair or lose one position along the scan according to the
projected separation at that time. No catalogue solution of B is used
to set the astrometric priors of the primary model.
"""
from ao_motion import *
from collections import defaultdict
from scipy.special import expit
from scipy.linalg import solve_triangular
OBS=rd(AO/'along.csv')
NSS=next(x for x in rd(P/'input/nss.csv')if x['key']=='w02')
VEC=next(x for x in rd(P/'input/perspective.csv')if x['source_id']=='6326750233058362880')
SW=AO/'response'
def samples(body='B'):
    rows=[q for q in OBS if q['key']=='w02'and q['body']==body]
    keys='t u v pf col n multi blend used formal sd y ymed chi standard transit'.split()
    d={k:np.array([float(q[k])for q in rows])for k in keys}
    d['transit']=np.array([q['transit']for q in rows])
    t=d['t'];d['U']=np.stack([d['u'],d['v']]).T
    d['X']=np.column_stack((d['U'],d['U']*t[:,None]))
    d['pmref']=np.array([float(VEC['pmra']),float(VEC['pmdec'])])
    return d
def jitter(low=.05,high=40.,n=80):
    # Uniform log velocity/position jitter, explicit quadrature.
    u,w=np.polynomial.legendre.leggauss(n)
    return low*np.exp((u+1.)*.5*np.log(high/low)),np.log(w*.5)
def prior_a():
    # Integral on A alone, nuisance TI at the SB1 epoch, plus A's
    # acceleration, jerk, colour. No catalogue parallax datum is added.
    d=samples('A');a=d['used'].astype(bool);y=d['y'][a]
    t=d['t'][a];u=d['U'][a];x=d['X'][a]
    L=ellipse(t,np.array([float(NSS['period'])/Y]),np.array([float(NSS['eccentricity'])]),
       np.array([-float(NSS['t_periastron'])/float(NSS['period'])]))[0]
    D0=np.c_[x,d['pf'][a]];x0=len(D0)
    columns=np.c_[u*(.5*.5*t**2)[:,None],u*(.25/6.*t**3)[:,None],d['col'][a]*.15,
           (u[:,:,None]*L[:,None,:]).reshape(-1,4)*1.]
    C=columns@columns.T+np.diag(d['sd'][a]**2+.20**2)
    v,w=jitter()
    g=[]
    for s in v:
        M=np.linalg.cholesky(C+s*s*np.eye(x0))
        z=solve_triangular(M,np.c_[D0,y],lower=True)
        Q,R=np.linalg.qr(z[:,:-1]);b=solve_triangular(R,Q.T@z[:,-1])
        h=np.linalg.inv(R)
        r=z[:,-1]-z[:,:-1]@b
        val=-np.log(np.diag(M)).sum()-np.log(abs(np.diag(R))).sum()-.5*(r@r+(x0-len(b))*np.log(T))
        g.append([val,b[4],(h@h.T)[4,4],s,b[2],b[3]])
    z,p,g2,j,x,y=np.array(g).T;w=np.exp(z+w-logsumexp(z+w))
    return dict(parallax=w@p,error=np.sqrt(w@(g2+(p-w@p)**2)),jA=w@j,nA=x0,pme=w@x,pmn=w@y)
def extra(code,d):
    t=d['t'];u=d['U']
    if code not in ('angles','anglesWide'):return []
    a=np.arctan2(u[:,0],u[:,1]);cols=[]
    for k in ([3,5]if code=='angles'else [3,5,7,9,11,13,15]):
        cols.extend([np.sin(k*a)*18.,np.cos(k*a)*18.])
    return cols
class Metric:
    def __init__(self,d,mask,pa,code,setup='main'):
        self.d=d;self.m=mask;x=d['X'][mask]
        self.X=x
        # Keep free position/motion, with parallax constrained by A
        # and a differential allowance for the relative orbit.
        scales=[d['pf']*np.hypot(pa['error'],.2 if setup!='noPi'else 10.),d['col']*.15]
        scales.extend(extra(code,d))
        Z=np.stack(scales,axis=1)[mask]
        w=.20**2+d['sd'][mask]**2
        if setup=='weak':w+=1.5**2
        if setup=='multi':w+=(d['multi'][mask]*2.)**2
        self.C=Z@Z.T+np.diag(w)
        Q,R=np.linalg.qr(x,mode='complete')
        U=Q[:,4:];self.m0=-np.log(abs(np.diag(R[:4]))).sum()
        lam,V=np.linalg.eigh(U.T@self.C@U)
        self.V=U@V
        self.y0=(d['y']if setup!='median'else d['ymed'])-pa['parallax']*d['pf']
        self.y0-=d['X'][:,2:]@d['pmref']
        self.j,p=jitter()
        self.inv=1./(lam[:,None]+self.j[None,:]**2)
        self.norm=p+self.m0+.5*(np.log(self.inv).sum(axis=0)-len(lam)*np.log(T))
    def values(self,motion):
        r=self.y0[self.m]-motion[:,self.m]
        score=self.norm-.5*(r@self.V)**2@self.inv
        return score
    def check(self,motion):
        r=self.y0[self.m]-motion[:,self.m]
        ref=self.values(motion);v,w=jitter()
        checks=[]
        for i in (0,20,53,79):
            L=np.linalg.cholesky(self.C+v[i]**2*np.eye(len(self.C)))
            Z=solve_triangular(L,np.c_[self.X,r.T],lower=True)
            Q,R=np.linalg.qr(Z[:,:4])
            a=Z[:,4:]-Q@(Q.T@Z[:,4:])
            l=-np.log(np.diag(L)).sum()-np.log(abs(np.diag(R))).sum()-.5*((a*a).sum(axis=0)+(len(L)-4)*np.log(T))
            checks.append(max(abs(l+w[i]-ref[:,i])))
        assert max(checks)<1.e-6,max(checks)
        return max(checks)
def curve(code,proj,multi,beta,x,y):
    f=abs(proj)
    r=beta[:,None]
    if code in ('primary','angles','anglesWide'):return np.zeros_like(f)
    if code=='constant':return r+f*0.
    if code=='flag':return (1.-multi[None,:])*r
    width=(75.+110.*x)[:,None]
    if code=='step':return r*(f<width)
    if code=='slope':
        q=(1.8*(10.**y))[:,None]
        return r/(1.+(f/width)**q)
    if code=='kernel':return r*np.exp(-.5*(f/width)**2)
    if code=='taper':return r*expit((width-f)/(3.+32.*y[:,None]))
    assert code in ('gauss','peak')
    # Maximum near the brighter component of two Gaussians. For a
    # matched-filter centroid of equal-width Gaussians the correlation
    # width is sqrt(2) times the profile width. Flux ratio is below 1.
    sig=(27.+53.*x)[:,None]
    v=np.log(r/(1.-r));h=.25*(proj/sig)**2
    lo=np.zeros_like(f);hi=lo+r
    for _ in range(28):
        z=.5*(hi+lo);inside=(expit(v+h*(2.*z-1.))>z)
        lo=np.where(inside,z,lo);hi=np.where(inside,hi,z)
    return (.5*(hi+lo))*(1.-multi[None,:]if code=='peak'else 1.)
def parameters(source,d,U):
    # Independent HST estimate of the optical contrast. Treat 0.30
    # +/- 0.09 mag as an uncertain proxy for G. Preserve label order.
    with np.load(BASE/f'pool_{source}_log.npz')as f:
        p=f['pars'];j=np.minimum((U[:,0]*len(p)).astype(int),len(p)-1)
        h=p[j]
    beta=1./(1.+10.**(.4*np.maximum(.01,.30+.09*ndtri(U[:,1]))))
    # C mass fraction conditional on nearly equal components.
    F=.5+.045*ndtri(U[:,2])
    return h,F,beta,j
def result(tag,source,setup,rep,power,codes):
    base=samples();pa=prior_a()
    use=base['used'].astype(bool);t=base['t']
    if setup=='clean':use=base['standard'].astype(bool)
    if setup=='all':use=use|~use
    # Consecutive one-year held-out groups, with a half-year phase such
    # that paired transits never straddle a boundary.
    fold=np.clip(np.floor(t+2.56).astype(int),0,4)
    masks={'in':use,'extra':np.ones(len(t),bool)}
    masks.update({'omit'+str(i):use&(fold!=i)for i in range(5)if np.any(use&(fold==i))})
    if setup in ('all','clean')or setup.startswith('fast'):masks={'in':use}
    seed=zlib.crc32(f'BC_AL_{tag}_{source}_{setup}_{rep}'.encode())
    U=qmc.Sobol(5,seed=seed).random_base2(power)
    h,F,beta,ix=parameters(source,base,U)
    u,v=base['U'].T
    projections=[]
    for start in range(0,len(U),4096):
        a=predict(h[start:start+4096],t)
        projections.append(a[:,:,0]*u[None]+a[:,:,1]*v[None])
    proj=np.concatenate(projections);n=len(U)
    SW.mkdir(exist_ok=True)
    rows=[];out={};path=f'{tag}_{source}_{setup}_{rep}'
    for code in codes:
        info=dict(tag=tag,source=source,setup=setup,rep=rep,n=n,seed=seed,key='w02',code=code,nobs=sum(use),**pa)
        metrics={k:Metric(base,m,pa,code,setup)for k,m in masks.items()}
        parts=defaultdict(list)
        summary=[]
        for start in range(0,n,4096):
            s=slice(start,start+4096)
            g=curve(code,proj[s],base['multi'],beta[s],U[s,3],U[s,4])
            motion=(g-F[s,None])*proj[s]
            if not start:info['qr']=metrics['in'].check(motion[:9])
            for mode,m in metrics.items():
                z=m.values(motion)
                parts[mode].append(logsumexp(z,axis=1))
                if mode=='in':summary.append(logsumexp(z,axis=0))
        p={k:np.concatenate(v)for k,v in parts.items()}
        full=p['in']
        w=np.exp(full-logsumexp(full))
        info.update(ess=1./(w@w),peak=max(w),half=abs(logsumexp(full[:n//2])-logsumexp(full[n//2:])))
        for k,x in p.items():info['ln'+k]=logsumexp(x)-np.log(n)
        posterior=logsumexp(summary,axis=0);wj=np.exp(posterior-logsumexp(posterior))
        qstats(info,'extra',metrics['in'].j,wj);qstats(info,'beta',beta,w);qstats(info,'frac',F,w)
        if code in ('slope','step','taper','kernel'):qstats(info,'width',75.+U[:,3]*110.,w)
        if code in ('gauss','peak'):qstats(info,'width',27.+U[:,3]*53.,w)
        if code=='slope':qstats(info,'sharpness',1.8*10.**U[:,4],w)
        if code=='taper':qstats(info,'taper',3.+32.*U[:,4],w)
        if code in ('step','slope','taper','gauss','peak','primary','anglesWide'):
            out[code]=full
        rows.append(info)
        print(path,code,round(info['lnin'],2),round(info['ess']),round(info['extra50'],2),round(info.get('beta50',0.),3),flush=True)
    np.savez_compressed(BASE/f'AL_{path}.npz',U=U,**out)
    save(SW/f'{path}.csv',rows,list(dict.fromkeys(k for r in rows for k in r)))
def main():
    tag,sources,settings,power,codes=sys.argv[1:6]
    from itertools import product
    q=list(product(sources.split(','),settings.split(',')))
    r,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(q))
    result(tag,*q[j],r,int(power),codes.split(','))
if __name__=='__main__':
    main()
