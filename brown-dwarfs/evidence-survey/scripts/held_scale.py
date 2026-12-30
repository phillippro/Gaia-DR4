"""Check overdispersion, unusually small scatter, leverage and blind
periodic structure in the actual Gaia visits withheld from the fit.
"""
from held_transfer import setup
from held_gaia import *
from scipy.special import logsumexp
from scipy.linalg import block_diag
def bygroup(P,G):
    # Conditional mean residual and variance for a deletion follow from
    # the block of the GLS precision with the frame eliminated.
    L=np.zeros_like(P)
    for j in np.unique(G):
        sel=np.flatnonzero(G==j)
        u=np.ix_(sel,sel)
        L[u]=solve_triangular(np.linalg.cholesky(P[u]),np.eye(len(sel)),lower=True)
    return L@P
def ratio(s,mat,A,B,Y):
    u=(Y-A)@mat.T
    N=mat.shape[0]
    grid=np.geomspace(.25,2.5,161)
    def integral(x):
        q=np.sum(x*x,axis=1)
        y=-.5*q[:,None]/grid**2-N*np.log(grid)
        v=logsumexp(y,axis=0)
        y=np.exp(y-v)
        ess=1./np.sum(y*y,axis=0)
        v[[0,-1]]-=np.log(2.)
        w=np.exp(v-logsumexp(v))
        z=np.interp([.025,.16,.5,.84,.975],np.cumsum(w)-.5*w,grid)
        return z,np.dot(w,ess),w[:2].sum()+w[-2:].sum()
    x,a,b=integral(u)
    k,c,f=integral((Y-B)@mat.T)
    for j,p in zip(['025','16','50','84','975'],x):s['scale'+j]=p
    s.update(ess_mean=a,ess_check=c,edge=max(b,f),shift=max(abs(k-x)),scheck=k[2])
def probe2(d,train,hold,floor,J,sd,base,mini=False):
    H=rc.design(d['t'],d['s'],d['c'],d['pf'],d['col'])
    g=d['group']
    C=np.diag(d['sig']**2+floor**2)+J*J*(g[:,None]==g)
    L=np.linalg.cholesky(C)
    W=solve_triangular(L,np.eye(len(L)),lower=True)
    R=np.linalg.qr(W@H,mode='complete')[0]
    mat=R[:,H.shape[1]:].T@W
    if floor==.035:
        np.testing.assert_allclose(mat,weights(d,J)[0],atol=1.e-9)
    F=train.mean(0);x=train-F
    T=x@mat.T
    M=np.eye(len(mat))+T.T@T/(len(T)-1)
    Z=solve_triangular(np.linalg.cholesky(M),mat,lower=True)
    N=C+x.T@x/(len(x)-1);P=Z.T@Z
    np.testing.assert_allclose(Z@N@Z.T,np.eye(len(mat)),atol=1.e-7)
    assert max(abs(Z@H).max(),abs(P@H).max())<2.e-5
    noise=np.random.default_rng(sd).normal(size=hold.shape)@L.T
    X=np.vstack((d['y']-F,hold-F+noise))
    U=X@Z.T
    y=np.sum(U*U,axis=1)
    O=1./np.sqrt(np.diag(P))
    loo=X@P*O
    lf=int(np.argmax(abs(loo[0])))
    # Verify by an explicit GLS regression on the remaining visits,
    # allowing for posterior orbital covariance and block noise.
    other=np.arange(len(P))!=lf
    c=N[other][:,other]
    h=H[other]
    V=np.linalg.solve(c,h)
    d0=(H[lf]-N[lf,other]@V)
    A=np.linalg.inv(h.T@V)
    b=np.linalg.solve(c,N[other,lf])
    residual=X[0,lf]-X[0,other]@(b+V@(A@d0))
    var=N[lf,lf]-N[lf,other]@b+d0@A@d0
    err=abs(residual/np.sqrt(var)-loo[0,lf])
    assert err<.0001 and abs(np.sqrt(var)-O[lf])<.0001
    b=bygroup(P,g)
    zz=(X@b.T)**2
    sets=np.unique(g)
    u=np.stack([zz[:,g==q].sum(1)for q in sets],axis=1)
    top=int(np.argmax(u[0]))
    # Condition on the extremal block selected by the same rule within
    # each data set. The remaining chi2 is a Schur complement.
    trim=y-u.max(1)
    trim1=y-(loo**2).max(1)
    assert min(trim)>-1.e-6
    per,HQ,V=scan_grid(d,Z,mini)
    B=scan(U,HQ)
    precise=np.sum((U[0]@HQ)**2,axis=1)
    i=np.argmax(precise);peak=np.r_[precise[i],B[1:].max(1)]
    frac=peak/y
    assert max(frac)<1.
    s=dict(**base,floor=floor,J=J,n=len(F),rank=len(mat),grid=len(per),N=len(hold),seed=sd,
            hit=d['visit'][lf],date=d['mjd'][lf],z=loo[0,lf],residual=residual,sd=O[lf],check=err,
            group=sets[top],date_group=min(d['mjd'][g==sets[top]]),size=(g==sets[top]).sum(),
            nblock=len(sets),mean=y[1:].mean(),best=per[i],rank_ratio=y[0]/len(mat))
    ratio(s,mat,train,hold,d['y'])
    for k,r in [('chi',y),('peak',peak),('frac',frac),('single',abs(loo).max(1)),('block',u.max(1)),
                ('trim',trim),('trim1',trim1)]:
        tail(s,k,r[0],r[1:])
        s[k+'_small']=(1+(r[1:]<=r[0]).sum())/len(r)
    return s
def run(k,r,mini):
    sd=int.from_bytes(hashlib.sha256(f'curv31_{k}_{r}'.encode()).digest()[:4],'big')
    d=load_catalogue(k);tic=time.time()
    A,B=setup(k,d,r,160 if mini else 4096,sd)
    data=[]
    for floor,J in [(.035,.03),(.035,.08),(.035,0.),(.015,.02),(0.,0.)]:
        z=probe2(d,A,B,floor,J,sd,dict(hd=k,rep=r),mini)
        data.append(z)
        print(k,r,floor,J,z['chi_tail'],z['frac_tail'],z['scale50'],z['shift'],time.time()-tic,flush=True)
    write(('hs_test'if mini else 'hs_fit')+f'_{k}_{r}',data)
if __name__=='__main__':
    ix=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    ids=sys.argv[2].split(',')
    r,j=divmod(ix,len(ids))
    run(ids[j],r,sys.argv[1]=='test')
