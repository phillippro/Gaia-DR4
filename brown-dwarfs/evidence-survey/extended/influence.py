"""Exact Gaussian leave-out density at fixed nonlinear parameters.

The conditional density uses the full covariance, including cross-source
pairs, Gaussian calibration terms and the linear orbital fit. Integrate
its reciprocal under the full posterior only as an influence diagnostic.
As the subset grows, reweighting can fail. Independent refits are needed.
"""
from analysis import *
from scipy.linalg import solve_triangular
from types import SimpleNamespace
from collections import defaultdict
import direct_regions as dr
import anchors as an
E=HERE.parent/'outputs'
def select(case,kind,j,r):
    anchored='hip' in case.split('-')
    base=an.Anchored if anchored else Fit
    ll.lib=(lambda:fn('anchors.so')) if anchored else (lambda:fn('pairs14.so'))
    region=kind=='focus' and j>1
    name=case+('_fourfive' if region else '')
    folder=('adirect' if anchored else 'extdirect') if region else ('anchored' if anchored else 'extended')
    if region:
        import anchor_regions as ar
        ll.lib=(lambda:fn('anchors.so')) if anchored else (lambda:fn('pairs14.so'))
        h=(ar.Special if anchored else dr.Target)(name,j)
    else:h=base(name,j)
    assert not h.ni and not h.law and not h.close
    return h,E/folder/(sr.stamp(name,j,r)+'.npz')
def partition(h):
    n=h.nGaia
    t,u,v=h.data[:n,:3].T
    g=np.arange(n)
    B=h.data[:n,7]==1.
    assert len(h.attrs)==n
    phi=np.rad2deg(np.arctan2(u,v))%180.
    groups=[];info=[]
    def add(mode,i,idx):
        z=idx[B[idx]]
        if not len(z):return
        short=mode+str(i)
        m=np.median
        a=dict(mask=short,type=mode,n=len(idx),B=len(z),A=len(idx)-len(z),
            t0=t[idx].min(),t1=t[idx].max(),day0=t[idx].min()+7.5*Y,
            tmid=m(t[idx]),angle=m(phi[z]),transits=' '.join(h.attrs[k]['transit_id'] for k in idx),
            err=m(h.data[z,4]),u=m(u[z]),v=m(v[z]))
        for field in ['chi','g_mag','rp_mag','n','formal','scaled','multi','blended']:
            x=[float(h.attrs[k][field]) for k in z if h.attrs[k][field]]
            if len(x):a[field+'_B']=m(x)
        groups.append(idx);info.append(a)
    for i in g[B]:add('b',i,g[i:i+1])
    z=np.cumsum(np.r_[0,np.diff(t)>3.])
    for j in np.unique(z):
        add('g',j,g[(z==j)&B])
        add('p',j,g[z==j])
    for mode,z in [('a',np.floor(phi/15.)),('s',np.floor((t+3*Y)/(Y/2.)))]:
        for k in np.unique(z[B]):add(mode,int(k),g[B&(z==k)])
    by=defaultdict(list)
    for i,indices in enumerate(groups):by[len(indices)].append(i)
    pack=[(rows,np.stack([groups[i] for i in rows])) for b,rows in by.items()]
    return np.arange(len(groups)),pack,groups,info
def conditional(h,p,sets):
    A,y,S=check.design(h,p);K=h.K;m=h.extra;N=len(y)
    j=np.arange(h.nGaia,h.ng);S[j,j]-=p[4]**2
    # Extra columns have proper unit Gaussian priors. Include the
    # independent prior precision here instead of forming a dense noise.
    H=np.c_[A,np.vstack((h.cols,np.zeros((N-len(h.cols),m))))]
    y0=1./np.diag(S);diag=y0.copy();i=np.flatnonzero(h.data[:,9]);d=h.meta[4]
    det=1.-d*d*y0[i]*y0[i-1]
    diag[i]/=det;diag[i-1]/=det;link=-d*y0[i]*y0[i-1]/det
    Z=np.c_[H,y]
    W=diag[:,None]*Z
    W[i]+=link[:,None]*Z[i-1];W[i-1]+=link[:,None]*Z[i]
    J=W[:,:-1];Y0=W[:,-1]
    U=H.T@J;U[K:,K:]+=np.eye(m)
    C=np.linalg.cholesky(U)
    M=solve_triangular(C,J.T,lower=True,check_finite=False)
    fit=solve_triangular(C,H.T@Y0,lower=True,check_finite=False)
    R=Y0-M.T@fit
    row,pack,subsets,info=sets
    vec=np.empty(len(row));r=np.empty(len(row))
    M=M[:,:h.nGaia]
    P=np.diag(diag[:h.nGaia])-M.T@M
    P[i,i-1]+=link;P[i-1,i]+=link
    for sel,k in pack:
        L=k.shape[1]
        if L==1:
            den=P[k[:,0],k[:,0]]
            chi=R[k[:,0]]**2/den;det=np.log(den)
        else:
            A=P[k[:,:,None],k[:,None,:]]
            z=R[k];chol=np.linalg.cholesky(A)
            # The explicit trailing dimension also works with NumPy 2.
            e=np.linalg.solve(chol,z[:,:,None])[:,:,0]
            chi=(e*e).sum(1)
            det=2.*np.log(np.diagonal(chol,axis1=1,axis2=2)).sum(1)
        r[sel]=chi
        vec[sel]=.5*(L*math.log(T)-det+chi)
    return vec,r
def sub(h,idx):
    v=SimpleNamespace(**h.__dict__)
    keep=np.ones(len(h.data),bool);keep[idx]=False
    data=h.data.copy();ii=np.flatnonzero(h.data[:,9])
    data[ii[~keep[ii]|~keep[ii-1]],9]=0.
    v.data=data[keep]
    v.cols=h.cols[keep];v.nGaia-=len(idx);v.ng-=len(idx)
    return v
def validate(case,k,n):
    h,file=select(case,k,3,0);rng=np.random.default_rng(sr.seed(case,3,0,48583))
    sets=partition(h);err=[]
    ids=[]
    for mode in ['b','g','p','a','s']:
        z=[j for j,f in enumerate(sets[3]) if f['type']==mode]
        ids.append(max(z,key=lambda j:len(sets[2][j])))
    for i in range(n):
        p=h.vector(rng.uniform(.07,.93,h.dim)).copy();v,_=conditional(h,p,sets)
        ref=ce.reference(h,p)[1]
        for ix in ids:
            u=sub(h,sets[2][ix])
            dt=ce.reference(u,p)[1]-ref
            err.append(abs(dt-v[ix]))
    assert max(err)<4.e-6,(case,k,max(err))
    return dict(case=case,kind=k,n=len(err),worst=max(err),groups=len(sets[0]))
def run(case,kind,j,r,n):
    h,path=select(case,kind,j,r)
    with np.load(path) as f:
        w=f['w'];p=f['p'];ll0=f['ll'];U=f['U'];assert sum(w)>.99999
    sets=partition(h)
    if n>=len(w):ix=np.arange(len(w))
    else:
        rng=np.random.default_rng(sr.seed(case+kind,j,r,44237))
        ix=rng.permutation(len(w));cdf=np.cumsum(w[ix]);cdf[-1]=1.
        z=ix[np.searchsorted(cdf,(np.arange(n)+rng.random())/n)]
        ix,count=np.unique(z,return_counts=True);w=count/n
    assert max(abs(sr.logvalues(h,U[ix[:32]])-ll0[ix[:32]]))<2.e-6
    scores=np.empty((len(ix),len(sets[0])));chis=scores.copy()
    for k,i in enumerate(ix):scores[k],chis[k]=conditional(h,p[i],sets)
    L=scores+np.log(w[:,None]);dl=logsumexp(L,axis=0)
    a=np.exp(L-dl);ess=1./(a*a).sum(0);peak=np.max(a,axis=0)
    assert np.max(abs(a.sum(0)-1.))<1.e-8
    t=np.empty_like(ess);z=np.empty_like(ess)
    if j&2:
        t=a.T@p[ix,21];z=a.T@(p[ix,21]>180.)
    chi=w@chis
    out=[]
    for l,item in enumerate(sets[3]):
        q=dict(case=case,kind=kind,j=j,rep=r,draws=len(ix),**item,
            delta=dl[l],ess=ess[l],peak=peak[l],chi=chi[l])
        if j&2:q.update(meanP=t[l],Pgt180=z[l])
        out.append(q)
    folder=HERE/'influence';folder.mkdir(exist_ok=True)
    write(folder/('drop_'+kind+'_'+sr.stamp(case,j,r)+'.csv'),out)
    print(case,kind,j,r,len(ix),min(ess),max(peak),flush=True)
if __name__=='__main__':
    pairs=[t.split(':') for t in sys.argv[2].split(',')]
    if sys.argv[1]=='check':
        g=[validate(c,k,int(sys.argv[3])) for c,k in pairs]
        write(HERE/sys.argv[4],g);print(g)
    else:
        idx=int(os.getenv('SLURM_ARRAY_TASK_ID','0'));r,i=divmod(idx//4,len(pairs))
        run(*pairs[i],idx%4,r,int(sys.argv[3]))
