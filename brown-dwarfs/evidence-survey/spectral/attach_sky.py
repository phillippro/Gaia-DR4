"""Reproduce the previously frozen velocity draws, then attach relative sky positions.

This adds only catalogue dates for the September and November 2026
GRAVITY data. It checks both published replacement-epoch positions and
the stored six-dimensional velocity predictions before forecasting.
"""
from prospective import *
import hashlib
def epochs(v):
    with np.load(D/'astro'/'cd_astrometry.npz') as f:
        t=f['g_jd'].copy();xy=f['g_xy'].copy()
    if v.startswith('raw'):
        rows=sorted([r for r in read('visit_updates') if r['version']=='raw'],key=lambda x:x['night'])
        t=column(rows,'jd');xy=np.c_[column(rows,'east'),column(rows,'north')]
    future=read('future_release');assert len(future)==2
    return np.r_[t,column(future,'bjd')],xy
def predict(j,n,x,t0,time,xy):
    a=np.column_stack([n[k] for k in ['east','north','ve','vn','plx','z','vz','mtot']])
    y,logp,el=kepler(time,a)
    assert np.all(logp>-1.e80)
    pre=y[:,:,:2]
    ra=np.zeros_like(pre);rb=ra.copy();pl=n['plx'][:,None,None]
    z=np.zeros(len(a))
    if j&1:
        k=18 if j&2 else 11;u=x[:,k:k+7]
        np.testing.assert_allclose(2*u[:,3]-1.,n['ciA'])
        np.testing.assert_allclose(.80*u[:,2],n['ea'])
        np.testing.assert_allclose(10.*100.**u[:,0],n['Pa'])
        ob,w,phase=u[:,4]*TAU,u[:,5]*TAU,u[:,6]
        g=n['Ka'][:,None]*np.c_[np.cos(w),-np.sin(w)]
        ra=motion(time-P0,np.c_[n['Pa'],z,n['ea'],phase,z],g,n['ciA'],ob,'E')*pl
    if j&2:
        g=np.c_[n['g0'],n['g1']]
        rb=motion(time-t0,np.c_[n['Pb'],z,n['eb'],n['phiB']/TAU,z],g,n['ciB'],n['nodeB'],'E')*pl
    p=pre+rb-ra
    expect=np.column_stack([n[k] for k in ('dx3','dy3','dx4','dy4')]).reshape(-1,2,2)
    error=np.max(abs((p[:,:2]-xy[None])-expect))
    assert error<2.e-6,(j,error,np.ptp(p[:,2]),p[0,:2]-xy,expect[0])
    return p[:,2:].copy(),ra[:,2:],rb[:,2:],error
def attach(v,rep):
    time,xy=epochs(v);d=field(v)
    rng=np.random.default_rng(289183+rep*100+sum(map(ord,v)))
    p=D/('continuation_future_%s_%d.npz'%(v,rep))
    with np.load(p) as f:ref=dict(f)
    out={};checks=[];stamp=hashlib.sha256(p.read_bytes()).hexdigest()
    for B in [0,1]:
        suffice=str(B)
        size=len(ref['P'+suffice]);assert size>=1024
        rows=[]
        for l,k in enumerate(names):
            for j in [2*B,2*B+1]:
                tag='skyfit_%s_%s_grouped_%d_%d_0'%(v,k,j,rep)
                info,=read(tag)
                rows.append((k,l,j,tag,float(info['logz'])))
        z=np.array([a[-1] for a in rows]);Z=logsumexp(z)
        weights=np.exp(z-Z)
        counts=np.diff(np.r_[0,np.floor(weights.cumsum()*size+rng.random()).astype(int)])
        assert counts.sum()==size and abs(Z-np.log(len(rows))-ref['z'+suffice])<1.e-8
        i=0;res=[]
        for (k,l,j,tag,L),num in zip(rows,counts):
            if not num:continue
            ix=slice(i,i+num)
            assert np.all(ref['law'+suffice][ix]==l) and np.all(ref['model'+suffice][ix]==j)
            with np.load(F/(tag+'.npz')) as f:
                w=f['w'];sel=rng.choice(len(w),size=num,p=w)
                r={key:x for key,x in zip(f['fields'],f['y'][sel].T)};X=f['x'][sel]
            a,err,di=compute(v,k,B,d,r)
            for col in ['P','K','mean','orbit','jitter']:
                np.testing.assert_array_equal(a[col].astype('f4'),ref[col+suffice][ix])
            s,t=np.tril_indices(6)
            np.testing.assert_array_equal(np.linalg.cholesky(a['cov'])[:,s,t].astype('f4'),ref['lower'+suffice][ix])
            sky,A,C,ep=predict(j,r,X,d[0][0],time,xy)
            res.append((sky,A,C));i+=num
            checks.append(dict(data=v,rep=rep,B=B,law=k,j=j,n=num,epoch_error=ep,rv_check=di,source=stamp))
        assert i==size
        for fieldname,array in zip(['sky','star','moon'],zip(*res)):
            out[fieldname+suffice]=np.concatenate(array)
    q='sky_future_%s_%d'%(v,rep)
    np.savez_compressed(D/(q+'.npz'),t=time[2:],source=stamp,**out)
    save(q+'.csv',checks)
    print(q,size,max(r['epoch_error'] for r in checks),flush=True)
if __name__=='__main__':attach(sys.argv[1],int(sys.argv[2]))
