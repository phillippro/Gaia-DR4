"""Change only the residuals used in paired AL day-block simulations."""
from scan_check import np,m,pd,alias,OUT,extra,json,orth,solve_triangular,cholesky,freq,win,J

def check(j):
    p=json.loads((OUT/'prior.json').read_text())['field']
    controls=pd.read_csv(OUT/'controls.csv')
    h=controls.loc[controls.use,['s4','c4','s6','c6']].values
    d=np.load(alias/f's3_{j}.npz')
    n=m.n
    e=d['e'][:n]
    W=d['W'][:n]
    R=extra/e[:,None]
    r=d['r'][:n]-R@p['center_mas']
    Z=R*np.array(p['sd_mas'])
    C=np.eye(n)+Z@Z.T
    trans=solve_triangular(cholesky(C,lower=True),np.eye(n),lower=True)
    Q=orth(trans@W,rcond=1e-9)
    T=(np.eye(n)-Q@Q.T)@trans
    mats=[]
    for f in np.array_split(freq,32):
        phi=2*np.pi*f[:,None]*m.t
        A=np.stack([g(phi)*a/e for a in (m.sa,m.ca) for g in (np.cos,np.sin)],axis=2)
        mats.append(np.linalg.qr(T@A)[0].transpose(0,2,1))
    U=np.vstack(mats).reshape(-1,n)@trans
    observed=np.sum((U@r).reshape(-1,4)**2,1)[win].max()
    stored=np.load(OUT/f'scan_3_field_{j}.npz')
    assert abs(stored['power'][win].max()-observed)<1.e-7
    rng=np.random.default_rng(30261230+j)
    rng.normal(size=(n,J))
    offset=h[rng.integers(len(h),size=J)]-p['center_mas']
    rng.normal(size=(n,J))
    _,day=np.unique(np.floor(m.t),return_inverse=True)
    signs=rng.choice([-1,1],(day.max()+1,J))[day]
    def noise(X):
        B=orth(X,rcond=1e-9)
        return (r-B@(B.T@r))/np.sqrt(np.maximum(1e-6,1-(B**2).sum(1)))
    def maxima(v):
        vals=[]
        for y in np.array_split(v,1+v.shape[1]//200,axis=1):
            val=(U@y).reshape(len(freq),4,-1)
            vals.extend(np.einsum('ijk,ijk->ik',val,val).max(0))
        return np.array(vals)
    a=noise(np.c_[W,R])
    b=noise(W)
    sys=R@offset.T
    assert np.allclose(maxima(a[:,None]*signs[:,:8]+sys[:,:8]),stored['day'][:8],atol=1e-7)
    mx=maxima(b[:,None]*signs+sys)
    np.savez_compressed(OUT/f'paired_{j}.npz',baseline=mx,extended=stored['day'])
    def rate(v):return (1+np.sum(v>=observed))/(J+1)
    return dict(chain=j,power=observed,rms_free=np.sqrt(np.mean(a*a)),rms_base=np.sqrt(np.mean(b*b)),
                fap_free=rate(stored['day']),fap_base=rate(mx),exceed_base=sum(mx>=observed),exceed_free=sum(stored['day']>=observed))
if __name__=='__main__':
    rows=[]
    for j in range(3):
        rows.append(check(j));print(rows[-1],flush=True)
    pd.DataFrame(rows).to_csv(OUT/'paired.csv',index=False)
