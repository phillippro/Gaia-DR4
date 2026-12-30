"""Reproduce archived AL scan powers, then marginalize the field-calibrated harmonics."""
from validate import np, m, OUT, ROOT, extra, json
from scipy.linalg import solve_triangular, orth, cholesky
import pandas as pd
alias=ROOT/'work/alias'
freq=np.unique(np.r_[np.arange(1/1500,.5,1/(6*np.ptp(m.times))),
                     1/np.array([3.8960474,2.3414,41.29,12.06,69.8551]),1/np.arange(40.82,41.6801,.01)])
win=abs(freq-1/41.29)<1/np.ptp(m.times)
J=4000

def run(j,mode,k=3):
    n=m.n if k==3 else len(m.times)
    ncol=4 if k==3 else 6
    d=np.load(alias/f's{k}_{j}.npz')
    e=d['e'][:n]
    W=d['W'][:n]
    r=d['r'][:n]
    R=np.pad(extra,((0,n-m.n),(0,0)))/e[:,None]
    C=np.eye(n)
    if mode=='free':
        W=np.c_[W,R]
    elif mode!='base':
        p=json.loads((OUT/'prior.json').read_text())[mode]
        r=r-R@p['center_mas']
        Z=R*np.array(p['sd_mas'])
        C+=Z@Z.T
    transform=solve_triangular(cholesky(C,lower=True),np.eye(n),lower=True)
    Q=orth(transform@W,rcond=1e-9)
    proj=np.eye(n)-Q@Q.T
    data=transform@r
    # Four independent sky coefficients (plus two RV coefficients for 2+2), using the handoff's exact sampling and grid.
    blocks=[]
    for f in np.array_split(freq,32):
        phi=2*np.pi*f[:,None]*m.t
        A=np.zeros((len(f),n,ncol))
        A[:,:m.n,:4]=np.stack([g(phi)*a/e[:m.n] for a in (m.sa,m.ca) for g in (np.cos,np.sin)],axis=2)
        if k==22:
            theta=2*np.pi*f[:,None]*m.times[m.n:]
            A[:,m.n:,4:]=np.stack([g(theta)/e[m.n:] for g in (np.cos,np.sin)],axis=2)
        blocks.append(np.linalg.qr((proj@transform)@A)[0].transpose(0,2,1))
    mat=np.vstack(blocks).reshape(-1,n)
    power=np.sum((mat@data).reshape(-1,ncol)**2,1)
    best=1/freq[power.argmax()]
    local=power[win].max()
    if mode in ('base','free'):
        orig=pd.read_csv(alias/'calibrated.csv')
        orig=orig[(orig.model==k)&(orig.chain==j)&(orig.harm==('[]' if mode=='base' else '[4, 6]'))].iloc[0]
        assert abs(best-orig.peak)<1e-8 and abs(local-orig.c)<1e-6
    rng=np.random.default_rng(30261230+j)
    # Paired null draws: noise-only, then instrument coefficients sampled across tight controls.
    # Empirical draws are used only with the field covariance model.
    sim=[('gauss',rng.normal(size=(n,J)))]
    if mode=='field':
        z=pd.read_csv(OUT/'controls.csv')
        h=z.loc[z.use,['s4','c4','s6','c6']].values
        offset=h[rng.integers(len(h),size=J)]-p['center_mas']
        sim.append(('empirical',transform@(rng.normal(size=(n,J))+R@offset.T)))
        # Conditional noise check: remove all four free harmonics first, so the
        # resampled control vector is the only coherent 4/6 term in each trial.
        B=orth(np.c_[W,R],rcond=1e-9)
        residual=(r-B@(B.T@r))/np.sqrt(np.maximum(1e-6,1-(B**2).sum(1)))
        _,day=np.unique(np.floor(m.times[:n]),return_inverse=True)
        signs=rng.choice([-1,1],(day.max()+1,J))
        sim.append(('day',transform@(residual[:,None]*signs[day]+R@offset.T)))
    ans=dict(model=k,chain=j,mode=mode,rank=Q.shape[1],peak_d=best,peak_power=power.max(),
             window_d=1/freq[win][np.argmax(power[win])],window_power=local,n_mc=J)
    windows={'a':3.8960474,'b':2.3414,'c':41.29,'d':7.36712}
    for label,P in windows.items():
        use=abs(freq-1/P)<1/np.ptp(m.times)
        ans['power_'+label]=power[use].max()
        if mode in ('base','free') and label!='d':
            assert abs(ans['power_'+label]-orig[label])<1e-6
    mx={}
    for name,noise in sim:
        vals=[]
        for y in np.array_split(noise,20,axis=1):
            val=(mat@y).reshape(len(freq),ncol,-1)
            vals.extend(np.einsum('ijk,ijk->ik',val,val).max(0))
        mx[name]=np.array(vals)
        ans['exceed_'+name]=int((mx[name]>=local).sum())
        ans['fap_'+name]=(1+ans['exceed_'+name])/(1+J)
        for label in windows:
            ans['fap_'+name+'_'+label]=(1+int((mx[name]>=ans['power_'+label]).sum()))/(1+J)
    np.savez_compressed(OUT/f'scan_{k}_{mode}_{j}.npz',freq=freq,power=power,**mx)
    print(ans,flush=True)
    return ans
if __name__=='__main__':
    import sys
    from multiprocessing import get_context
    modes=sys.argv[1:] or ['base','free','field','wide','gate']
    for mode in modes:
        rows=[]
        if mode not in ('base','free') and mode not in json.loads((OUT/'prior.json').read_text()):continue
        jobs=[(j,mode,k) for k in ([3,22] if mode in ('base','free','field') else [3]) for j in range(3)]
        with get_context('spawn').Pool(2) as pool:
            rows=pool.starmap(run,jobs,chunksize=1)
        pd.DataFrame(rows).to_csv(OUT/f'scans_{mode}.csv',index=False)
