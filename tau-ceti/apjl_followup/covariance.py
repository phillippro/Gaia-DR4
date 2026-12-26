"""Formal-element sensitivity, not a posterior or a calibrated probability.
Keep only the native fit variables, discarding the redundant Campbell block
for OrbitalAlternative. No attempted repair of archive singularities.
"""
from paths import *
from physical import angles
from kepler import Esolve,sky,constants,unit_rv
from joint import labels,rvground,rvspace
from orientation import alternatives
import astrometry as ast
from scipy.optimize._numdiff import approx_derivative
import sys
TI='a_thiele_innes b_thiele_innes f_thiele_innes g_thiele_innes'.split()
CA='semi_major_axis arg_periastron pos_ascending_node inclination'.split()
LAST='eccentricity period t_periastron'.split()

def index(row):
    # GDR4 archive, 25.10.12 and 25.10.6. Actual triangular sizes from the data.
    if row.solution_type=='Orbital':
        return False,12,5
    assert row.solution_type in ['OrbitalAlternative','OrbitalAlternativeJerk']
    return (True,17,5) if row.solution_type=='OrbitalAlternative' else (True,21,9)

def parameters(row):
    use,n,j=index(row)
    a=np.fromstring(row.correlations.strip('()'),sep=',')
    assert len(a)==n*(n-1)//2
    C=np.eye(n)
    i,k=np.triu_indices(n,1)
    # Upper triangle in column-major order, equivalent to row-major lower.
    l,u=np.tril_indices(n,-1)
    C[l,u]=a;C[u,l]=a
    order=[2]+list(range(j,j+7))
    corr=C[np.ix_(order,order)]
    names=['parallax']+(TI if use else CA)+LAST
    x0=np.array([getattr(row,k) for k in names])
    err=np.array([getattr(row,k+'_error') for k in names])
    flag=bool(int(row.flags)&(1<<40)) if use else False
    finite=np.isfinite(corr).all() and np.isfinite(x0+err).all()
    low=np.linalg.eigvalsh(corr).min() if finite else np.nan
    good=bool(finite and not flag and low>1.e-10 and min(err)>0. and max(err)<1.e7)
    cov=corr*np.outer(err,err)
    meta=dict(n_native=n,representation='TI' if use else 'Campbell',index=row.bit_index,flag=row.flags,
           placeholder=flag,min_eigenvalue=low,t_sigma=row.t_periastron_error,used=good)
    if good and use:
        # Independently reproduce the archive's redundant errors by the derivative of the sky model.
        def fun(x):
            a,w,o,i=x
            return a*sky(*np.deg2rad([i,o,w]))[[1,0,3,2]]
        camp=np.array([getattr(row,k) for k in CA])
        np.testing.assert_allclose(fun(camp),x0[1:5],rtol=1.e-5,atol=.0005)
        L=np.linalg.inv(approx_derivative(fun,camp))
        s=np.sqrt(np.diag(L@cov[1:5,1:5]@L.T))
        err2=np.array([getattr(row,k+'_error') for k in CA])
        meta.update(campbell_check=max(abs(s/err2-1.)),dinc_calc=s[-1],daxis_calc=s[0])
    return use,x0,cov,meta
def convert(x,ti):
    plx,a,b,f,g,e,P,t0=x.T
    if ti:
        d=a*a+b*b+f*f+g*g
        delta=np.sqrt(((a*a+b*b)-(f*f+g*g))**2+4.*(a*f+b*g)**2)
        alpha=np.sqrt((d+delta)/2.)
        ci=(a*g-b*f)/alpha**2
        z1sq=(f*f+g*g-a*a-b*b+delta)/2.
        z2sq=(a*a+b*b-f*f-g*g+delta)/2.
        z1=np.copysign(np.sqrt(np.maximum(0.,z1sq)),-(a*f+b*g))
        z2=np.sqrt(np.maximum(z2sq,0.))
        position=np.c_[b,a,g,f]
    else:
        alpha=a
        inc,Om,w=np.deg2rad(g),np.deg2rad(f),np.deg2rad(b)
        z1=alpha*np.sin(inc)*np.sin(w)
        z2=alpha*np.sin(inc)*np.cos(w)
        ci=np.cos(inc)
        position=sky(inc,Om,w)*alpha[:,None]
    K=np.hypot(z1,z2)*KFAC/(plx*P*np.sqrt(1.-e*e))
    return position,np.c_[z2,z1],np.degrees(np.arccos(np.clip(ci,-1.,1.))),K,alpha
def observation(t,x,z):
    plx,_,_,_,_,e,P,t0=x.T[:,:,None]
    E=Esolve(2*np.pi*(t-t0)/P,e)
    c=np.cos(E)
    return (KFAC/(plx*P)/(1.-e*c))*(np.sqrt(1.-e*e)*c*z[:,0,None]-np.sin(E)*z[:,1,None])
def forward(s,x,B):
    dt=s.time*Y
    Q=np.linalg.qr(s.h)[0]
    a=s.h[:,0];b=s.h[:,1]
    m=-np.ones(len(dt));m-=Q@(Q.T@m)
    e,P,t0=x[:,5:].T[:,:,None]
    E=Esolve(2*np.pi*(dt-t0)/P,e)
    v=(np.cos(E)-e)*(a*B[:,0,None]+b*B[:,1,None])+np.sqrt(1.-e*e)*np.sin(E)*(a*B[:,2,None]+b*B[:,3,None])
    y=v-(v@Q)@Q.T
    dot=y@m
    return dot/np.sqrt((m@m)*(y*y).sum(1)),(dot/(m@m))*1.e3
def quantiles(name,val,stats):
    stats.update({name+'_q%02d'%k:v for k,v in zip([5,50,95],np.quantile(val,[.05,.5,.95]))})

def stress(r,row,s,block,draws=8192):
    ti,x0,cov,meta=parameters(row)
    seed=(20261226+int(r.source_id))%(2**32)
    info=dict(label=r.label,source_id=r.source_id,kind=r.origin,nom_K=r.K,nom_P=r.P,seed=seed,**meta)
    q0,z0,inc0,K0,a0=convert(x0[None,:],ti)
    np.testing.assert_allclose(q0[0],constants(r)*1.e-3,atol=5.e-4)
    np.testing.assert_allclose(K0[0],r.K,rtol=5.e-4)
    np.testing.assert_allclose(inc0[0],r.inc,atol=.05)
    if not meta['used']:return info
    if block is not None:
        rv=observation(block.t,x0[None,:],z0)[0]
        pred=r.K*unit_rv(block.t+EPOCH,r)
        assert min(np.std(rv-pred),np.std(rv+pred))<max(.05,.00025*r.K)
    rng=np.random.default_rng(seed)
    trial=x0+rng.normal(size=(draws,len(x0)))@np.linalg.cholesky(cov).T
    ok=(trial[:,0]>0)&(trial[:,5]>=0)&(trial[:,5]<1)&(trial[:,6]>0)
    if not ti:ok&=(trial[:,1]>0)&(trial[:,4]>=0)&(trial[:,4]<=180)
    x=trial[ok]
    assert len(x)>30
    pos,z,inc,K,axis=convert(x,ti)
    info.update(total=draws,accepted=len(x))
    for name,v in [('K',K),('inc',inc),('axis',axis)]:quantiles(name,v,info)
    match=[];offset=[];rms=[];score=[]
    for j in range(0,len(x),512):
        ix=slice(j,j+512)
        u,w=forward(s,x[ix],pos[ix])
        match.extend(u);offset.extend(w)
        if block is None:continue
        RV=observation(block.t,x[ix],z[ix])
        v=block.project(RV.T)
        rms.extend(np.mean(v**2,axis=0)**.5)
        vw=block.whiten(v)
        score.extend(2.*abs(block.u@vw)-np.sum(vw**2,axis=0))
    quantiles('cos',match,info);quantiles('offset',offset,info)
    info.update(positive=np.mean(np.array(match)>0.))
    if block is not None:
        obs=np.sqrt(np.mean(block.r0**2))
        gain=np.array(score)
        info.update(rv=block.key,observed_rms=obs,below_scatter=np.mean(np.array(rms)<obs),
                    improve_null=np.mean(gain>0.),within9=np.mean(gain>=-9.))
        quantiles('rms',rms,info);quantiles('gain',gain,info)
    return info

def run(quick=False):
    elements=alternatives()
    orbit={r.source_id:r for r in elements.itertuples()}
    selected=labels()
    astro={}
    named=[];groups=[]
    for k in ['oa_supp_full','oa_main_full','bright_orbits','multi_bright']:
        for row in inp(k).itertuples():
            sid=row.source_id
            if k.startswith('oa'):
                r=orbit[sid]
                b=next((v for v in selected.values() if v.source_id==sid and v.origin==r.origin),None)
                if quick and b is None:continue
            else:
                b=next((v for v in selected.values() if v.source_id==sid and v.origin==('Orbital supp' if k=='bright_orbits' else 'OA Jerk main')),None)
                if b is None:continue
            if sid not in astro:astro[sid]=ast.epoch(sid)
            block=None
            if b is not None:
                block=rvground(b)
                if block is None:block=rvspace(b)
            z=stress(b if b is not None else r,row,astro[sid],block,draws=(2048 if quick else 65536 if b is not None else 8192))
            if k.startswith('oa'):groups.append(z)
            if b is not None:
                named.append(z)
                print(z['label'],np.round([z.get(name,np.nan) for name in ['campbell_check','K_q05','K_q50','K_q95','positive','improve_null','below_scatter']],4))
    if not quick:
        assert len(named)==13 and len(groups)==147
        c=save('oa_covariance',groups)
        save('case_covariance',named)
        print('usable',c.used.sum(),'largest error check',c.campbell_check.max())
if __name__=='__main__':run('--quick' in sys.argv)

