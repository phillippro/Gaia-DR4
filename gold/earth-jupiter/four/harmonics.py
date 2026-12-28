"""Re-score the second candidate after fitting a flexible single-period null.
Uses the same precomputed candidate frequencies and reproducible noise draws.
"""
from injections import *
from injections import simulations
refined=Path('four/refined')
def harmonic_design(t,w,Q,proj,f):
    # Local frequency drift plus Fourier terms through 3f as nuisance modes.
    phase=(2*np.pi*f[:,None])*t[None,:]
    c,s=np.cos(phase),np.sin(phase)
    z=np.stack([c,s,np.cos(2*phase),np.sin(2*phase),
                np.cos(3*phase),np.sin(3*phase),t*c,t*s],axis=-1)
    Z=(z[:,:,:,None]*(proj/w[:,None])[None,:,None,:]).reshape(len(f),len(t),-1)
    M=resid(Q,Z.transpose(1,0,2).reshape(len(t),-1))
    M=M.reshape(len(t),len(f),-1).transpose(1,0,2)
    U,s,_=np.linalg.svd(M,full_matrices=False)
    good=s>1e-8
    H=np.ascontiguousarray((U*good[:,None,:]).transpose(0,2,1))
    return H,np.maximum(1,len(t)-Q.shape[1]-good.sum(axis=1))
def refined_power(D,H,nu,V,i,j):
    # Score the peak found in the first pass. Attenuation near aliases and
    # harmonic commensurabilities enters the injection response explicitly.
    score=np.zeros(len(i))
    for k in range(0,len(i),200):
        sl=slice(k,k+200)
        U=H[i[sl]]
        v=V[:,sl].T[:,:,None]
        r=v-U.transpose(0,2,1)@(U@v)
        delta=((D[j[sl]]@r)[:,:,0]**2).sum(axis=1)
        score[sl]=delta/np.maximum(1,((r[:,:,0]**2).sum(axis=1)-delta)/nu[i[sl]])
    return score
def calc(x,weights,Y,peaks):
    f0=np.sqrt(x.M/10**3);f1=np.sqrt(x.M/.85**3)
    f=np.linspace(f0,f1,1+int(np.ceil((f1-f0)*8*30.)))
    gerr,gq=weights
    sn=np.c_[x.S,x.C]
    obs=[(x.t[:x.ng],gerr,gq,sn[:x.ng]),(x.t,x.err,x.qa,sn),
         (x.tr,x.er,x.qr,np.ones((len(x.tr),1)))]
    ans=np.zeros(peaks.shape[:2])
    for k,(t,w,Q,proj) in enumerate(obs):
        D=design(t,w,Q,proj,f)
        H,nu=harmonic_design(t,w,Q,proj,f)
        V=resid(Q,Y[k])
        for arm in [(0,2),(1,3),(2,3)][k]:
            i,j=np.rint((1./peaks[arm,:,:2]-f0)/(f[1]-f[0])).astype(int).T
            np.testing.assert_allclose(1/f[i],peaks[arm,:,0],rtol=1e-6)
            ans[arm]+=refined_power(D,H,nu,V,i,j)
    return ans
def work(name):
    dest=refined/(name+'.npy')
    if dest.exists():return
    x=md.observations(name)
    rng=np.random.default_rng(928073+int(x.row.hip))
    params,w,Y=simulations(x,rng)
    with np.load(cache/(name+'.npz')) as data:
        np.testing.assert_allclose(params,data['truth'],rtol=1e-6,equal_nan=True)
        r=calc(x,w,Y,data['peaks'])
    assert np.isfinite(r).all()
    np.save(dest,r.astype('f4'))
if __name__=='__main__':
    names=md.load();refined.mkdir(exist_ok=True)
    start=time.time()
    with get_context('spawn').Pool(int(os.getenv('WORKERS','6')),initializer=init) as pool:
        for i,z in enumerate(pool.imap_unordered(work,names,chunksize=2),1):
            if i==1 or i%20==0 or i==490:print(i,round(time.time()-start,1),flush=True)
