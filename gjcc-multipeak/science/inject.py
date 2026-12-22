"""Field test on real Gaia cadences and a physically specified companion mass.
The orbit/no-orbit pair is always evaluated on the same underlying noise vector.
"""
import os
for v in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[v]='1'
import sys,csv,hashlib,importlib.util,numpy as np
from pathlib import Path
from select_field import D,R
sys.path.insert(0,str(R/'host'))
from hosts import flux_ratio,a_photocentre
def module(name,p):
    cwd=Path.cwd()
    try:
        spec=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
    finally:os.chdir(cwd)
ML=module('features',R/'epoch/run.py')
SEED=619122026
MJ=0.00095459423   # M_J / M_Sun, ratio of nominal GM values
PE=np.array([10.,100.,365.25,1000.,2000.,4000.])
ME=np.array([1.,13.,80.,200.,500.,1000.])
def array(d):
    ep=d['epochs']
    a=np.column_stack([ep[k] for k in ['t_ast_yr','psi','plx_factor','ast_err','ast_obs']]).astype(float)
    a[:,3]*=float(d['summary']['k'])
    assert len(a)>=30 and np.ptp(a[:,0])>=1 and np.isfinite(a).all() and np.min(a[:,3])>0
    return a
def backgrounds(g,a,n):
    t,psi,pf,sig,y=a.T;s,c=np.sin(psi),np.cos(psi)
    grp=np.r_[0,np.cumsum(np.diff(t)*365.25>4)]
    N=len(t);nv=grp[-1]+1;med=np.median(sig)
    # Synthetic background without injected sky-angle term.
    gauss=g.normal(size=(n,N))*sig
    gauss+=.30*med*g.normal(size=(n,nv))[:,grp]
    gauss+=3.5*sig*g.normal(size=gauss.shape)*(g.random(gauss.shape)<.01)
    # A visit-block wild bootstrap with HC2 leverage correction. Retain the 3/5-psi
    # fitted spatial structure after orthogonalizing wrt the five astrometric columns.
    A=np.column_stack((s,c,t*s,t*c,pf,np.cos(3*psi),np.sin(3*psi),np.cos(5*psi),np.sin(5*psi)))/sig[:,None]
    assert np.linalg.matrix_rank(A)==9
    Q=np.linalg.qr(A,mode='reduced')[0];b=Q.T@(y/sig)
    angle=sig*(Q[:,5:]@b[5:])
    resid=(y-sig*(Q@b))/np.sqrt(np.maximum(.01,1-(Q**2).sum(1)))
    signs=2*g.integers(0,2,(n,nv))-1
    empirical=resid[None,:]*signs[:,grp]+angle[None,:]
    return np.concatenate([gauss,empirical]),float(np.linalg.norm(b[5:])),int(nv)
def make(r,d):
    sid=int(r['source_id']);assert sid==int(d['summary']['source_id'])
    a=array(d);t,psi,pf,sig,_=a.T
    g=np.random.default_rng(np.random.SeedSequence([SEED,sid]))
    pm=np.asarray(r['cells'].split(),int);n=len(pm);assert n==int(r['n_geom'])
    pi=pm//5;mi=pm%5
    def logdraw(edges,i):
        return np.exp(g.uniform(np.log(edges[i]),np.log(edges[i+1])))
    P=logdraw(PE,pi);M=logdraw(ME,mi);ecc=g.uniform(0,.9,n)
    phi,om,node=g.uniform(0.,2*np.pi,(3,n));ci=g.uniform(-1,1,n)
    m1=float(r['m1_msun']);m2=M*MJ;plx=float(r['parallax_mas'])
    gm=float(r['M_G']);q=m2/m1;B=m2/(m2+m1);eta=flux_ratio(m2,gm)
    frac=B-eta/(1+eta)
    a_rel=np.cbrt((m1+m2)*(P/365.25)**2)*plx
    alpha=B*a_rel
    assert np.allclose(alpha,a_photocentre(m1,m2,P,plx))
    U=ML.orbit(t,np.sin(psi),np.cos(psi),P,ecc,phi,ci,om,node).T
    noise,sa,ng=backgrounds(g,a,n)
    bias=d['metadata'].get('tentative_parallax_bias') or 0.
    noise+=pf*(plx+bias)
    # Fixed observed system G, empirical sampling and errors for both hypotheses.
    luminous=np.flatnonzero((m2>=.078)&(q<=1.)&np.isfinite(eta)&(eta<=1.))
    row=np.r_[np.arange(2*n),np.arange(2*n),luminous,n+luminous]
    kind=np.repeat([0,1,2],[2*n,2*n,2*len(luminous)]).astype('int8')
    j=row%n;positive=kind>0;idx=np.arange(len(row),dtype='int32')
    signed=np.where(kind==2,frac[j]*a_rel[j],np.where(positive,alpha[j],0.))
    Y=np.ascontiguousarray(noise[row]+signed[:,None]*U[j])
    assert np.isfinite(Y).all() and np.allclose(Y[:2*n],noise)
    assert np.allclose(abs(signed[kind==2]),a_photocentre(m1,m2[j[kind==2]],P[j[kind==2]],plx,eta[j[kind==2]]))
    def v(z):return np.where(positive,z[j],np.nan)
    meta=dict(source_id=np.full(len(row),sid,dtype='int64'),region=r['region'],G=float(r['G']),g_bin=int(r['g_bin']),
        trial=idx,pair=row,kind=kind,positive=positive,noise=np.where(row<n,'synthetic','empirical'),
        cell=pm[j],p_bin=pi[j],m_bin=mi[j],P=v(P),m2_mj=v(M),m1_msun=m1,distance_pc=float(r['distance_pc']),
        e=v(ecc),cos_i=v(ci),phase=v(phi),omega=v(om),node=v(node),q=v(q),flux=np.where(kind==2,eta[j],0.),
        a0=np.abs(signed),snr=abs(signed)/np.median(sig),n_obs=len(t),visits=ng,scan_z=sa,median_sigma=np.median(sig))
    return Y,meta
def score(model,d,Y):
    a=array(d);out=[]
    for i in range(0,len(Y),400):
        X=ML.feats(a,Y[i:i+400].T);pr=model.predict_proba(X)
        out.append(np.column_stack((pr[:,2]+pr[:,3],np.where(pr[:,3]>pr[:,2],X[:,17],X[:,16]))))
    y=np.concatenate(out);assert np.isfinite(y).all();return y
def digest(y):return hashlib.sha256(np.ascontiguousarray(y,dtype='<f8').tobytes()).hexdigest()
