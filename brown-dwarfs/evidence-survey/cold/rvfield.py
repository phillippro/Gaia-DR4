"""Velocity likelihood for the field stars.

The group zero points are independent with flat measure. All reported
normalizer ratios use the same data and the same nuisance columns.
Whiten constant covariance and diagonalize the jitter covariance in
the contrast subspace once. This handles colored noise without treating
the per-epoch motion as different orbital elements for each instrument.
"""
from select_list import *
import numpy as np,sys,os,itertools,time,zlib
from scipy.linalg import helmert,eigh,solve_triangular,block_diag
from scipy.special import logsumexp,ndtri,ndtr,log_ndtr,gammaincinv,gammaln
from scipy.stats import qmc
from scipy.optimize import minimize,brentq
from functools import lru_cache
T=2.*np.pi;Y=365.25;J=1047.35;V=149597870.7/86400.
LB=1.550519768e-8
def tdb(t):return t-(t-2443144.5003725)*LB-6.55e-5/86400.
F=P/'esovel'
OUT=P/'rvfield';STORE=S/'outputs/rvfield'
def qstats(d,k,x,w):
    keep=np.isfinite(x+w)
    assert w[keep].sum()>.99999
    i=np.argsort(x)
    val=np.interp([.05,.16,.5,.84,.95],np.cumsum(w[i])-.5*w[i],x[i])
    for a,v in zip(('05','16','50','84','95'),val):d[k+a]=v
def veldata(key,method='1'):
    src=next(r['a_id']for r in rd(P/'targets.csv')if r['key']==key)
    g=next(r for r in rd(P/'input/perspective.csv')if r['source_id']==src)
    acc=2.298e-5*(float(g['pmra'])**2+float(g['pmdec'])**2)/float(g['parallax'])
    rvs=[]
    for r in rd(P/'input/stellar_rv.csv'):
        if r['key']!=key or r['source_id']!=src:continue
        if r['rv_validity_flag']!='true'or r['rv_outlier']!='no'or r['rv_assumed_sb2']!='false'or r['single_method']!=method:continue
        assert r['source_id']==src
        t=tdb(float(r['bjd_tcb']))
        rvs.append(dict(bjd=t,rv=float(r['rv_kms'])*1000.,err=float(r['sigma_kms'])*1000.,site='Gaia',
            src='Gaia'+r['transit_id'],exposure=0.))
    return acc,rvs
def data14(tags):
    other={r['src']:r for r in rd(F/'primary.csv')if r['use']=='0'}
    field=next((t[3:]for t in tags if t.startswith('ord')),'all')
    wave={}
    soften=next((float(t[4:])for t in tags if t.startswith('soft')),0.)
    if soften or tags.intersection({'check','strict','clean','ancient'}):
        wave={r['src']:r for r in rd(P/'spectra14/lamps.csv')if r['ins']=='HARPS'}
        assert sum(r['key']=='w14' for r in wave.values())==93
    activity={}
    if tags.intersection({'hk','indicators','halpha','jointlines','hacore','hbeta'}):
        activity={r['src']:r for r in rd(P/'spectra14/indices.csv')if r['key']=='w14'}
    profiles={r['src']:r for s in ['ESP','NIR','Hlate']for r in rd(F/f'profiles_{s}.csv')if r['label']==field}
    out=[]
    for x in rd(F/'velocities.csv'):
        if x['key']!='w14':continue
        t=float(x['bjd']);y=float(x['rv']);sig=float(x['err']);site=x['cfg']
        sid=x['src']
        usealt=('ser'in tags and x['ser']!='')
        if sid in wave:
            met=wave[sid]
            suspect=float(met['wave_days'])>(365. if 'ancient'in tags else 3.) or met['qc']=='FAILED'
            if suspect and not soften:continue
            if 'strict'in tags and (float(met['wave_days'])>1. or met['qc']not in ('NONE','PASSED')):continue
        if 'clean'in tags and site=='NIR' and abs(float(x['bis'])-.08)>.08:continue
        if sid in activity:
            x={**x,**{k:activity[sid][k]for k in ('hk','ha','hb','na','ehk','blue','eha','ena','hac')}}
            if 'valid'in tags or 'crop'in tags:
                x['good_core']=float(x['ehk'])<.04 and float(x['blue'])>0.
                if 'crop'in tags and not x['good_core']:continue
        if x['issue']=='ccf'and not usealt:continue
        if x['issue']in ('stale','failed')and 'nocut' not in tags and not soften:
            if 'fail'not in tags or x['issue']=='stale':continue
        if ('no'+site)in tags:continue
        if 'onlyH'in tags and not site.startswith('H'):continue
        if 'onlyOld'in tags and site not in ('H1','H2','H3'):continue
        if 'onlySER'in tags and not usealt:continue
        if 'safebis'in tags and site=='NIR'and abs(float(x['bis'])-.08)>.08:continue
        if 'split'in tags and site=='ESP':
            site='E'+x['version'].split('.')[1]
        if 'twoper'in tags and site in ('H3','H4'):site='H2'
        if 'warm'in tags and site=='H4':site='H3'
        if usealt:
            y=float(x['ser']);sig=float(x['ser_err']);site='S'+site[1]
        if soften and sid in wave and suspect:
            sig=np.hypot(sig,soften)
        if 'tell'in tags and sid in other:
            y=float(other[sid]['vm_s']);sig=float(other[sid]['sm_s'])
        if ('profile'in tags or field!='all'or 'narrow'in tags or 'affine'in tags)and sid in profiles:
            m='affine' if 'affine'in tags else 'narrow' if 'narrow'in tags else 'diff'
            y+=float(profiles[sid][m+'_res'])
        r=dict(x);r.update(bjd=t,site=site,rv=y,err=sig,exposure=float(x['exposure']))
        out.append(r)
    acc,g=veldata('w14')
    assert len(g)==20,len(g)
    return acc,out+([]if 'noGaia'in tags or 'onlySER'in tags else g)
@lru_cache(None)
def nodes(n):
    t,w=np.polynomial.legendre.leggauss(n)
    return .5*(1.+t),np.log(w*.5)
def kernels(x,tag):
    X=np.abs(x[:,None]-x[None,:])
    eye=np.eye(len(x))
    if 'gp'in tag:return .25*eye+.75*np.exp(-X/7.)
    if 'cycle'in tag:return .25*eye+.75*np.exp(-.5*(X/45.)**2-2.*np.sin(np.pi*X/35.)**2)
    if 'night'in tag:return .1*eye+.90*np.exp(-.5*(X/.3)**2)
    if 'slow'in tag:return .1*eye+.9*np.exp(-X/50.)
    if tag.intersection({'slowrot','fastrot'}):
        p=46.40 if 'slowrot'in tag else 8.
        return .20*eye+.80*np.exp(-.5*(X/(2.*p))**2-2.*np.sin(np.pi*X/p)**2)
    return eye
class Block:
    def __init__(self,name,rows,tags):
        self.name=name;self.rows=rows;n=len(rows)
        self.t=np.array([r['bjd']for r in rows]);self.n=n
        assert n>=2
        err=np.array([r['err']for r in rows]);self.err=err
        c=np.diag(err**2)
        if name!='Gaia':
            if 'activity'in tags or 'width'in tags:
                aux=[]
                for field in (['bis','fwhm','contrast']if 'activity'in tags else ['fwhm']):
                    if all(field in r for r in rows):
                        h=np.array([float(r[field])for r in rows])
                        if np.isfinite(h).all() and h.std()>0.:
                            aux.append((h-h.mean())/h.std())
                if len(aux):
                    H=np.array(aux).T
                    c+=(12. if name=='NIR'else 3.)**2*(H@H.T)
            if tags.intersection({'hk','halpha','indicators','hacore','hbeta','jointlines'}) and name!='NIR':
                if 'jointlines'in tags:fields=['hk','hac','hb']
                elif 'indicators'in tags:fields=['hk','ha','na']
                elif 'halpha'in tags:fields=['ha']
                elif 'hacore'in tags:fields=['hac']
                elif 'hbeta'in tags:fields=['hb']
                else:fields=['hk']
                for field in fields:
                    vec=np.array([float(r[field])for r in rows])
                    assert np.isfinite(vec).all()and vec.std()>0.
                    ok=np.array([r.get('good_core',True)for r in rows]) if field=='hk' else np.ones(n,dtype=bool)
                    assert ok.sum()>=2
                    aux=np.where(ok,(vec-vec[ok].mean())/vec[ok].std(),0.)
                    c+=np.outer(aux,aux)*(20. if 'wt20'in tags else 5.)**2
            if tags.intersection({'cores','serlines','colour','hindex'}):
                use=[]
                if 'cores'in tags:use+=['ha','hb','hac']
                if 'serlines'in tags:use+=['act','na','crx']
                if 'colour'in tags:use+=['berv','snr']
                if 'hindex'in tags:use+=['sindex']
                for a in use:
                    if not all(r.get(a,'')!=''for r in rows):continue
                    vec=np.array([float(r[a])for r in rows])
                    keep=np.isfinite(vec)
                    if a=='sindex':keep&=vec>0.
                    if sum(keep)>3 and vec[keep].std()>0.:
                        h=np.where(keep,(vec-vec[keep].mean())/vec[keep].std(),0.)
                        c+=(15. if 'widevar'in tags else 4.)**2*np.outer(h,h)
            if 'mag'in tags or 'magbroad'in tags:
                th=T*(self.t-2458500.)/2756.
                H=np.c_[np.cos(th),np.sin(th)]
                c+=(H@H.T)*(30. if 'magbroad'in tags else 6.)**2
            if 'ramp'in tags:
                v=(self.t-self.t.mean())/Y;c+=np.outer(v,v)*1.0**2
        if 'loose'in tags:c+=np.eye(n)*1.5**2
        R=kernels(self.t,tags)if name!='Gaia'else np.eye(n)
        self.configure(c,R,tags)
    def configure(self,c,R,tags):
        self.C=c;self.R=R
        name=self.name;n=self.n
        V=helmert(n,full=False)
        assert np.allclose(V.sum(1),0.)
        L=np.linalg.cholesky(V@c@V.T)
        h=solve_triangular(L,V,lower=True)
        W,Z=eigh(h@R@h.T)
        assert min(W)>0.
        self.proj=np.ascontiguousarray((Z.T@h).T);self.lin=W
        self.base=-np.log(L.diagonal()).sum()-.5*((n-1)*np.log(T)+np.log(n))
        self.jrange=(10.,2000.)if name=='Gaia'else ((.3,150.)if name=='NIR'else (.10,100.))
        if 'faint'in tags and name=='Gaia':self.jrange=(20.,22000.)
        if 'scatter'in tags and name=='Gaia':self.jrange=(10.,6000.)
        if 'tight'in tags and name not in ['Gaia','NIR']:self.jrange=(.05,5.)
        self.nq=96
        self.j,self.l0,self.a=self.rule(self.nq)
    def rule(self,m):
        x,w=nodes(m)
        lo,hi=self.jrange
        j=lo*(hi/lo)**x
        a=1./(1.+self.lin[:,None]*j[None,:]**2)
        return j,self.base+.5*np.log(a).sum(0)+w,np.ascontiguousarray(a)
    def reference(self,r,m):
        # Brute-force GLS with explicit inverse and integrated zero point.
        j,_,_=self.rule(m)
        X=self.C[None,:,:]+j[:,None,None]**2*self.R[None,:,:]
        L=np.linalg.cholesky(X)
        v=np.linalg.solve(L,np.column_stack([np.ones(self.n),r.T])[None,:,:])
        a=v[:,:,0];b=v[:,:,1:]
        den=np.sum(a*a,axis=1)
        d=np.sum(a[:,:,None]*b,axis=1)/den[:,None]
        quad=np.sum((b-a[:,:,None]*d[:,None,:])**2,axis=1)
        return logsumexp(-.5*(quad+(np.log(den)+2.*np.log(L.diagonal(axis1=1,axis2=2)).sum(1)
            +(self.n-1)*np.log(T))[:,None])+nodes(m)[1][:,None],axis=0)
    def likelihood(self,res,u=None,check=False):
        v=res@self.proj
        z=self.l0[None,:]-.5*((v*v)@self.a)
        L=logsumexp(z,axis=1)
        if check:
            chk=self.reference(res[:5],self.nq)
            d=np.max(abs(chk-L[:len(chk)]))
            assert d<1.e-6,(self.name,d)
            _,c,a=self.rule(2*self.nq)
            err=max(abs(logsumexp(c[None,:]-.5*(v*v)@a,axis=1)-L))
            return L,d,err
        if u is None:return L
        j=np.minimum(np.sum(np.cumsum(np.exp(z-L[:,None]),axis=1)<u[:,None],axis=1),len(self.j)-1)
        return L,self.j[j]
class Data:
    def __init__(self,name,rows,acc,tags):
        self.name=name;self.tags=tags
        self.sites=sorted(set(r['site']for r in rows));self.groups=[]
        self.sites=[s for s in self.sites if sum(r['site']==s for r in rows)>=2]
        final=[];self.n=0
        for name in self.sites:
            g=sorted([a for a in rows if a['site']==name],key=lambda r:r['bjd'])
            B=Block(name,g,tags);B.sl=slice(self.n,self.n+len(g));self.groups.append(B)
            final.extend(g);self.n+=len(g)
        assert len(set(r['src']for r in final))==self.n
        self.rows=final;self.acc=acc
        self.t=np.array([r['bjd']for r in final])
        self.exposure=np.array([r['exposure']for r in final])/86400.
        self.v=np.array([r['rv']for r in final])-(self.t-2458500.)/Y*acc
        self.orig=self.v.copy()
        for b in self.groups:self.v[b.sl]-=np.median(self.v[b.sl])
        self.nj=len(self.groups)
    def loglike(self,res,u=None,check=False):
        L=np.zeros(len(res));aux=np.empty((len(res),self.nj))
        err=0.;grid=0.
        for i,b in enumerate(self.groups):
            if check:
                y,n,g=b.likelihood(res[:,b.sl],check=True)
                err=max(err,n);grid=max(grid,g)
            elif u is None:y=b.likelihood(res[:,b.sl])
            else:y,aux[:,i]=b.likelihood(res[:,b.sl],u[:,i])
            L+=y
        if check:return L,err,grid
        return L if u is None else (L,aux)
    def inner(self,x,y,j):
        # Per-sample GLS, already projected out the zero point.
        xy=np.zeros(len(x));xx=np.zeros(len(x));yy=np.zeros(len(x))
        for k,b in enumerate(self.groups):
            a=1./(1.+b.lin*j[:,k,None]**2)
            u=x[:,b.sl]@b.proj;v=y[:,b.sl]@b.proj
            xy+=np.sum(a*u*v,1);xx+=np.sum(a*u*u,1);yy+=np.sum(a*v*v,1)
        return xy,xx,yy
def dataset(key,case):
    tags=set(case.split('_'))
    if key=='w14':acc,rows=data14(tags)
    else:
        from rvhosts import assemble
        acc,rows=assemble(key,tags)
    return Data(key,rows,acc,tags)
def rv(t,x):
    # x = [P(d), e, T_peri(BJD TDB), omega_star(rad), K(m/s)].
    p,e,tp,w,k=x[:,:5].T[:,:,None]
    m=T*((t-tp)/p+.5);m-=T*np.floor(m/T);m-=np.pi
    z=m+np.copysign(.85*e,m)
    for i in range(12):
        dz=(z-m-e*np.sin(z))/(1.-e*np.cos(z));z-=dz
        if np.max(abs(dz))<2.e-13:break
    if np.max(abs(z-e*np.sin(z)-m))>2.e-10:raise ValueError('Kepler')
    return k*((1.-e**2)*np.cos(z)*np.cos(w)-np.sqrt(1.-e**2)*np.sin(z)*np.sin(w))/(1.-e*np.cos(z))
def standard(t,x):
    p,e,tp,w,k=x[:5];M=T*((t-tp)/p+.5-(np.floor((t-tp)/p+.5))-.5)
    E=np.array([brentq(lambda E:E-e*np.sin(E)-m,-3.15,3.15,xtol=1.e-14)for m in M])
    nu=np.arctan2(np.sin(E)*np.sqrt(1.-e*e),np.cos(E)-e)
    return k*(np.cos(nu+w)+e*np.cos(w))
def mphys(p,e,k,ms,si=1.):
    a=k*p*np.sqrt(1.-e*e)/(T*V*1000.*si)
    q=(Y/p)**2*a**3
    m=np.cbrt(q*ms*ms)+q
    for _ in range(12):m-=(m-q*(1.+ms/m)**2)/(1.+2.*q*ms/m**2*(1.+ms/m))
    assert np.max(abs(m**3/(ms+m)**2-q)/(q+1e-30))<2.e-8
    return m*J,a
def logmean(x):return logsumexp(x)-np.log(len(x))
def norm(x):return np.exp(x-logsumexp(x))
def nums(key):return zlib.crc32(key.encode('ascii'))
def chunks(a,n=2048):
    for i in range(0,len(a),n):yield slice(i,min(i+n,len(a)))

def verify(key,case):
    d=dataset(key,case)
    print(key,case,d.n,[(a.name,a.n)for a in d.groups],flush=True)
    mat=np.array([[3250,.04,2454994.,4.276,35.1],[3000.,.2,2455000.,4.,40.],[3400.,.1,2454500.,3.5,31.]])
    mu=rv(d.t,mat)
    err=max(abs(mu[i]-standard(d.t,x)).max()for i,x in enumerate(mat))
    assert err<1.e-7
    w=d.loglike(d.v-mu,check=True)
    print('full',w,err)
    print('null',d.loglike(d.v[None,:],check=True))
    r=np.random.default_rng(429044)
    J0=d.loglike(d.v-mu,r.random((len(mat),d.nj)))[1]
    print(J0[0])
    return d
if __name__=='__main__':
    k=sys.argv[1];idx=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    for c in sys.argv[2].split(','):verify(k,c)

