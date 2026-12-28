"""Compare windows near the threshold by their recorded clipping counts.

This is conditional on a rank assignment. It cannot identify which sample was
masked by Gaia, nor measure the absolute offset.
"""
from scans import *

def center(X,id):
    sumx=np.zeros((max(id)+1,X.shape[1]))
    np.add.at(sumx,id,X)
    Z=X-(sumx/np.bincount(id)[:,None])[id]
    np.testing.assert_allclose(Z.sum(0),0,atol=1.e-6)
    return Z

def fit(q,label,bw,method,B=1200):
    C=q.groupby(['sid','cell']).reaches
    u=q[C.transform('max')!=C.transform('min')].copy()
    iset,ids=np.unique(u.sid,return_inverse=True)
    grp=pd.factorize(u.sid*1000+u.cell)[0]
    meta=dict(sample=label,bw=bw,method=method,eligible=len(q),groups=q.groupby(['sid','cell']).ngroups,
        varying=len(np.unique(grp)),n=len(u),stars=len(iset),reached=u.reaches.sum())
    if len(u)-len(np.unique(grp))<35 or len(iset)<10:
        return [dict(**meta,quantity='limited')]
    side=u.side.to_numpy()
    r=u.reaches.to_numpy()
    x=u.distance.to_numpy()/.02
    dist=u.dist.to_numpy()
    zeta=u.where_ac.to_numpy()
    V=np.c_[r,r*side,side]
    if method!='simple':
        terms=np.c_[x,x*x,dist,dist**2,u.k.values,zeta,np.abs(zeta)]
        V=np.c_[V,terms,terms*side[:,None],u.rate.values,u.year.values,(u.mu.values-988)/980.]
        if method=='phase':
            # Only the periodic part of the AC position is needed.
            pa=u.phase.to_numpy()*2*np.pi;pz=zeta*2*np.pi
            V=np.c_[V,np.sin(pa),np.cos(pa),np.sin(pz),np.cos(pz),
                     np.sin(2*pa),np.cos(2*pa)]
    Y=np.c_[u.res,u.logerr,u.al_other,u.bg,u.year]
    features=[('al',0,0),('oriented',1,0),('logerr',0,1),('logerr_side',1,1),
              ('others',0,2),('others_side',1,2),('background',0,3),('year',0,4)]
    X=center(V,grp);YY=center(Y,grp)
    p=X.shape[1]
    S=np.zeros((len(iset),p,p+Y.shape[1]))
    np.add.at(S,ids,X[:,:,None]*np.c_[X,YY][:,None,:])
    rng=np.random.default_rng(1258)
    cnt=np.vstack([np.ones(len(iset)),rng.multinomial(len(iset),np.ones(len(iset))/len(iset),size=B)])
    R=(cnt@S.reshape(len(iset),-1)).reshape(B+1,p,-1)
    # SVD pseudoinverse handles empty or collinear nuisance columns.
    a=R[:,:,:p];b=R[:,:,p:]
    inv=np.linalg.pinv(a,rcond=1.e-10,hermitian=True)
    valid=np.abs((inv@a)[:,:2,:2]-np.eye(2)).max(axis=(1,2))<1.e-6
    if not valid[0] or valid.sum()<=.8*B:return [dict(**meta,quantity='limited')]
    co=inv[valid]@b[valid]
    np.testing.assert_allclose(co[0,:2],np.linalg.lstsq(X,YY,rcond=1.e-5)[0][:2],atol=.001)
    out=[]
    for key,i,j in features:
        if key=='year' and method!='simple':continue
        val=co[:,i,j]
        if key.startswith('log'):val=np.expm1(val)
        lo,hi=np.quantile(val[1:],[.025,.975])
        out.append(dict(**meta,quantity=key,coefficient=val[0],lo=lo,hi=hi,completed=len(val)-1))
    return out

def run():
    d=unpack('edge')
    a=d[(d['at']==1)&d.lim_ok&d.isolated&d.placed&(d.k<=6)].copy()
    a=a[((a['clip']==a.k)|(a['clip']==a.k-1))&np.isfinite(a.where_ac)]
    out=[]
    for width in [.02,.01,.03]:
        u=a[abs(a.distance)<width]
        groups=[('all',u)]
        if width==.02:
            groups.extend([('field'+str(k),g) for k,g in u.groupby('fov')])
            groups.extend([('set'+str(k),g) for k,g in u.groupby('set')])
        for k,g in groups:
            for method in ['phase','no_phase','simple']:
                out.extend(fit(g,k,width,method))
            print(width,k,len(g),flush=True)
    s=save('rank_association',out)
    if 'coefficient' in s:
        print(s.query('quantity in ["oriented","logerr","limited"] and (method=="phase" or sample=="all")')[['sample','bw','method','n','stars','varying','quantity','coefficient','lo','hi']].round(4).to_string(index=False))
    else:print(s)
if __name__=='__main__':run()
