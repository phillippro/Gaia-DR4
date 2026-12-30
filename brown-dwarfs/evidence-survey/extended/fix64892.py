"""Follow Appendix A of Brandt et al. 2021 for HIP 64892. 80 records,
79 observations including one rejected. Test a second nearly tied
scan alignment and a data set excluding all Hipparcos transits."""
from hip_audit import *
YDIR=HERE.parent/'young'/'data'
base='hip64892'
def objective(row):
    a=row[row[:,6]>0]
    X=np.c_[a[:,3],a[:,4],a[:,2],a[:,3]*a[:,1],a[:,4]*a[:,1]]
    h=2*X.T@(a[:,5]/a[:,6]**2)
    return np.linalg.norm(h),normal(a)
def candidate():
    x=np.loadtxt(X/'hip'/'H064892.d')
    assert len(x)==80 and (x[:,-1]<=0).sum()==1
    tries=[]
    for j in range(80):
        # Only one residual/error pair beyond the catalogue count.
        v=np.c_[np.delete(x[:,:5],j,axis=0),x[:-1,5:]]
        q,p=objective(v)
        tries.append((q,p,j,int(x[j,0]),v))
    tries.sort(key=lambda r:r[0])
    write(X/'hip64892_alignment.csv',[dict(rank=k+1,row=j,orbit=o,norm_chi=q,norm_fit=p) for k,(q,p,j,o,_) in enumerate(tries)])
    assert tries[0][2]==10 and tries[0][1]<.005 and tries[1][1]<.005
    return [a[-1] for a in tries[:2]]
def tangent(xy,scan):
    a,b,p,u,v=xy
    ra,dec=np.deg2rad(ll.qrow(read(S/'young'/'hip64892_xml.csv')[0],'ra0','dec0'))
    T=matrix(ra,dec);r=T@matrix(a,b).T;offset=r[:2,2]/r[2,2]*206264806.247
    # Each abscissa is the catalogue prediction plus the signed residual.
    t,pf,e,n,obs,sig=scan.T;assert sig.min()>0
    E,N=r[:2,:2]@np.array([e,n])
    y=obs+E*offset[0]+N*offset[1]
    fr=json.loads(frame.read_text())['mid']
    B=np.array([T[1],-T[0]])
    q=B@fr['orientation_mas'];w=B@fr['spin_masyr']
    y-=E*(q[0]+w[0]*t)+N*(q[1]+w[1]*t)+pf*fr['plx_offset']
    U=np.c_[E,N,.22*E*t,.22*N*t]
    cov=np.diag(sig**2+.6**2)+U@U.T
    H=np.c_[E,N,(t-26.25)*E,(t-26.25)*N,np.zeros((len(t),2))]
    return dict(y=y,t=57936.375+(t-26.25)*365.25,ux=E,uy=N,pf=pf,H=H,C=cov)
def data(v):
    h=(X/'hip'/'H064892.d').read_text().splitlines()[10]
    X0=np.array(h[1:].split()[:5],float);X0[:2]=np.deg2rad(X0[:2])
    orb,t,pf,e,n,z,s=v[v[:,6]>0].T
    y=z+pf*X0[2]+t*(e*X0[3]+n*X0[4])
    return tangent(X0,np.c_[t,pf,e,n,y,s])
def old():
    r=next(w for w in read(S/'young'/'hip_ref.csv') if w['hd']==base)
    x=np.r_[np.deg2rad(ll.qrow(r,'ra','dec')),np.zeros(3)]
    f=read(S/'source'/(base+'_hip.csv'))
    return tangent(x,np.array([ll.qrow(k,'t','pf','s','c','y','sig') for k in f]))
def export(label,dct,suffix=''):
    with np.load(YDIR/(base+suffix+'.npz')) as f:d=dict(f)
    ix=np.where(d['category']==3)[0]
    assert len(ix)==80 and len(set(ix-np.arange(len(ix))))==1
    for k,t in old().items():
        y=d[k][np.ix_(ix,ix)] if k=='C' else d[k][ix]
        np.testing.assert_allclose(y,t,atol=3.e-6,rtol=0.)
    use=len(dct['y']) if dct else 0
    keep=np.ones(len(d['y']),bool);keep[ix[use:]]=False
    assert not d['C'][np.ix_(ix,np.where(d['category']!=3)[0])].any()
    for key in ('t','H','y','ux','uy','pf','category','lag','rv_days'):
        d[key]=d[key][keep]
        if key in dct:d[key][ix[:use]]=dct[key]
    d['C']=d['C'][keep][:,keep]
    if use:d['C'][np.ix_(ix[:use],ix[:use])]=dct['C']
    name=base+label+suffix
    assert np.linalg.eigvalsh(d['C']).min()>0 and np.linalg.matrix_rank(d['H'])==6
    d['key']=base+label
    for k in ('chiold','yold'):d.pop(k,None)
    path=YDIR/(name+'.npz');np.savez_compressed(path,**d)
    return dict(name=name,n=len(d['y']),nhip=use,sha=sha(path))
if __name__=='__main__':
    best,alternate=candidate()
    report=[export(k,z,s) for k,z in [('J',data(best)),('K',data(alternate)),('N',{})] for s in ('','_strict')]
    write(X/'hip64892_inputs.csv',report);print(report[0])
