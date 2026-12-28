"""Independent optimization of the mask experiment in all stable Tau Ceti windows.

Evaluate the normalized profile using a separate polynomial implementation,
fit its coefficients by augmented QR/SVD, and at every trial location solve
the two-column flux and background problem. Optimize the remaining two
coordinates with numerical derivatives, without the production Jacobian.
"""
from scans import *
from scipy.optimize import least_squares
from numpy.polynomial.legendre import legvander2d

def terms(x,z,c):
    L=legvander2d(2*x,2*z,[4,4])
    i,j=np.indices((5,5))
    flat=L[:,(i+j).ravel()<=4]
    order=L[:,(i+j).ravel()<=1]
    return np.concatenate([flat]+[order*v[:,None] for v in c.T],axis=1)

def fit(P,row,A,keep):
    val=A[keep]
    scale=np.sqrt(np.maximum(val+100.,100.))
    x0=row.xLPC-row.refx;z0=row.zLPC-row.refz
    k=np.asarray([np.clip(5*(row.nu-1.5),-2,2),row.rate,(row.mu-995)/980,row.year/2.75])
    def residual(delta):
        x=2*(x0+delta[0]);z=2*(z0+delta[1])
        def leg(s):
            return [1,s,(3*s*s-1)/2,(5*s**3-3*s)/2,(35*s**4-30*s*s+3)/8]
        a=leg(x);b=leg(z)
        w=np.array([a[i]*b[j] for i in range(5) for j in range(5-i)]+[u*h for u in k for h in (1,z,x)])
        p=(w@P)[keep]
        design=np.stack([p,np.ones_like(p)],axis=1)/scale[:,None]
        c=np.linalg.lstsq(design,val/scale,rcond=None)[0]
        return design@c-val/scale
    sol=least_squares(residual,np.zeros(2),jac='3-point',method='trf',xtol=1.e-12,ftol=1.e-13,gtol=1.e-10,max_nfev=200)
    assert sol.success
    return sol.x[0]*58920.,sol.nfev

def run():
    m=unpack('refit_index')
    b=unpack('boundary')
    tau=b[(b.sid==0)&b.stable].set_index('ccd_index')
    assert len(tau)==378
    with np.load(TMP/'refit_win.npz') as r:Y=r['Y']
    limits=load('threshold_levels').query('part=="all" and unit!="all"').set_index('unit').limit
    results=[]
    for cell,group in m.groupby('cell'):
        u=group[group.ccd_index.isin(tau.index)]
        if not len(u):continue
        q=group[group.role=='control']
        Z=Y[q.index,1:-1,:].astype(float).reshape(len(q),-1)-q.bg.values[:,None]*.0157248
        Z/=Z.sum(1,keepdims=True)
        X=terms(q.rx.to_numpy(),q.rz.to_numpy(),np.c_[np.clip((q.nu-1.5)*5,-2,2),q.rate,(q.mu-995.)/980.,q.year/2.75])
        V=np.concatenate([X,np.eye(X.shape[1])[1:]],axis=0)
        A=np.r_[Z,np.zeros((X.shape[1]-1,77))]
        coef=np.linalg.lstsq(V,A,rcond=None)[0]
        for row in u.itertuples():
            W=Y[row.Index].astype(float)
            good=W<limits[str(int(cell%100))]
            test=good[1:-1]
            core=test.copy()
            across=test.copy()
            for j in range(7):
                across[:,j]=test[:,max(0,j-1):min(7,j+2)].all(1)
            along=np.stack([good[j:j+3].all(0) for j in range(11)])
            centers=[fit(coef,row,W[1:-1].ravel(),mask.ravel()) for mask in (core,along,across)]
            a,d,e=[k[0] for k in centers]
            ref=tau.loc[row.ccd_index]
            results.append(dict(transit_id=str(row.tid),cell=cell,field=row.fov,af=row.af,
                al=a-d,ac=a-e,al_reference=ref.al_shift,ac_reference=ref.ac_shift,
                delta_al=(a-d)-ref.al_shift,delta_ac=(a-e)-ref.ac_shift,steps=max(k[1] for k in centers)))
        if len(results)%40<len(u):print('Verified',len(results),'images',flush=True)
    full=save('independent_masks',results)
    assert len(full)==len(tau) and not full.duplicated(['transit_id','cell']).any()
    print('Quantiles of absolute difference in uas')
    print(abs(full[['delta_al','delta_ac']]).quantile([.5,.9,.95,.99,1]).round(5))
    print(full.groupby('field')[['al','al_reference','ac','ac_reference']].median().round(4))
    print(full.groupby('field')[['al','al_reference','ac','ac_reference']].median().mean().round(4))
if __name__=='__main__':run()
