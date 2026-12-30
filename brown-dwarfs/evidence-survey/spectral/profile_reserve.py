"""Preprocess CD spectra for leave-a-season-out prediction.

Each fold fits spectra and sensitivities on training fluxes only. It first
stores the likelihood of training contrasts. Apply the frozen model to the
reserved season, without updating the template or gates. Preserve the full
training-test template covariance, then compress in a second run. The
difference of evidence ratios has no arbitrary pixel normalizations.
"""
from profile_merge import *
from profile_cross import feature
from held_template import valid,predict,surface
from scipy.linalg import block_diag
def train(h,fold):
    status=next(r for r in bg.read(F/('status_prod_%02d.csv'%h)) if r['label']=='leave'+str(fold))
    if status['accepted']!='True':return
    base=pixels(h,.90,fold)
    meta,t=solve(base,training='profiles')
    assert meta['max_dv']<.00015 and meta['max_sd']<2. and meta['min_amp']>.35 and meta['max_amp']<1.8
    ref=[r for r in bg.read(F/('rv_prod_%02d.csv'%h)) if r['label']=='leave'+str(fold)]
    np.testing.assert_allclose(t['v'],bg.col(ref,'shift'),atol=1.e-6)
    np.testing.assert_array_equal(t['ix'],bg.col(ref,'ix'))
    n=len(t['ix']);u=n-1
    Q=helmert(n);l=6
    k=directions(t,t['Xstar'],t['idx'])[:,[0,5,6]]
    J=mat(t['idx'][:,None]+np.arange(3)[None,:]*n,k,n*3)
    X=sparse.hstack([J,t['full_design'][:,n:]],format='csr')
    eye=np.eye(n*l)
    N=np.vstack([eye[[i for i in range(n*l) if i%l]],np.kron(Q,np.eye(l)[:1])])
    B=block_diag(np.kron(np.eye(3),Q),N)
    d=t['weights'];U=(t['base_map']@X).toarray()@B.T
    V=banded(t['normal'],U)
    Z=X.T.multiply(d).tocsr()
    P=symmetric(B@((Z@X).toarray()+np.diag(np.r_[np.zeros(3*n),t['lin'][n:]]))@B.T-U.T@V)
    g=Z@t['flux_residual'];g[3*n:]=t['small_rhs'][n:]
    f=banded(t['normal'],t['spectrum_rhs'])
    b=B@g-U.T@f
    A=inverse(P);x=A@b
    hold=np.r_[0:u,3*u:len(b)]
    C=inverse(P[np.ix_(hold,hold)])
    np.testing.assert_allclose(Q.T@C[:u,:u]@Q,t['cov'],atol=1.e-7)
    assert np.max(abs(Q.T@(C@b[hold])[:u]))<.0002
    w=3*u
    # With no shape prior yet. Track mean correction and all correlations
    # with the variable template even after projecting nuisance changes.
    mean=np.r_[Q@t['v'],np.zeros(2*u)]+x[:w]
    return dict(t=t,Q=Q,mean=mean,A=A,V=V,f=f-V@x,meta=meta,base=base,P=P)
def apply(t,r):
    p,_,vv,scatter,_,_=predict(t,r)
    _,x,y,w,l,b,q=r.T
    grid=x+t['shiftgrid']-p[0];amp=1.+p[1]
    j,Z,f,d=surface(t,grid)
    B=np.column_stack([np.ones(len(x)),l,l*l-1./3.,b,q])
    ev,od=feature(t,grid,5.)
    X=np.column_stack([d*amp,ev*amp,od*amp,f,B])
    res=y-amp*f-B@p[2:]
    iv=w/(1.+w*res**2/16.)
    D=X.T*iv
    reg=np.r_[np.zeros(3),1./np.array([.30,.09,.055,.043,.35,.70])**2]
    J=symmetric(D@X+np.diag(reg))
    V=inverse(J)
    a=np.r_[p[0],0.,0.,p[1:]]
    score=D@res-reg*a
    val=a+V@score
    L=V[:3]@D
    hit=np.array([np.bincount(j.ravel(),(Z*(amp*z)[:,None]).ravel(),minlength=len(t['spectrum'])) for z in L])
    assert np.max(abs(L@X[:,:3]-np.eye(3)))<1.e-6
    test=np.r_[0,3:9]
    assert abs(inverse(J[np.ix_(test,test)])[0,0]-vv)<.001
    return val[:3],V[:3,:3],hit,scatter
def extend(h,fold,state):
    t=state['t'];n=len(t['ix']);w=3*(n-1)
    days,se,big=pixels(h,.90);idx=days[big[:,0].astype(int)]
    tr=np.isin(idx,t['ix']);info=bg.read(D/'epochs.csv')
    off=15.-big[tr,1].min();big[:,1]+=off
    np.testing.assert_allclose(state['base'][2][:,1:],big[tr,1:],atol=1.e-7)
    keeps=[];cc=[];Vh=[];values=[];hits=[];status=[]
    for k,err in zip(days,se):
        if k in t['ix']:
            assert int(info[k]['season'])!=fold
            continue
        assert int(info[k]['season'])==fold
        r=valid(t,big[idx==k]);a=r[:,1]+t['shiftgrid'];dx=t['step']
        r=r[(a>2.*dx+17.)&(a<(len(t['spectrum'])-3)*dx-17.)]
        z=dict(h=h,fold=fold,ix=k,pixels=len(r));status.append(z)
        if len(r)<180:z.update(status='few');continue
        try:value,C,K,sc=apply(t,r)
        except ValueError as e:z.update(status=str(e));continue
        z.update(status='ok',v=value[0],even=value[1],odd=value[2],v_sd=np.sqrt(C[0,0]),
                 odd_sd=np.sqrt(C[2,2]),rms=sc)
        keeps.append(k);cc.append(err);Vh.append(C);values.append(value);hits.append(K)
    base=dict(T=t['ix'],se=t['se'],B=state['Q'],y=state['mean'],cov=state['A'][:w,:w])
    if not keeps:return base,base,status
    K=np.vstack(hits);R=K@state['V'];A=state['A']
    X=A[:w]@R.T
    Wh=block_diag(*Vh)+K@banded(t['normal'],K.T)
    W=symmetric(Wh+R@A@R.T)
    full=np.block([[base['cov'],X],[X.T,W]])
    # Independent inversion of the augmented profile equations after
    # conditioning the held summary on the training nuisance parameters.
    H0=inverse(Wh)
    joint=np.block([[state['P']+R.T@H0@R,-R.T@H0],[-H0@R,H0]])
    idx=np.r_[0:w,len(A):len(joint)]
    np.testing.assert_allclose(inverse(joint)[np.ix_(idx,idx)],full,rtol=1.e-7,atol=1.e-8)
    yt=np.asarray(values).ravel()-K@state['f']
    y=np.r_[base['y'],yt]
    nh=len(keeps);Q=block_diag(base['B'],np.eye(nh))
    Q[n-1:,:n]=-1./n
    p=np.column_stack([np.arange(w).reshape(3,-1),np.arange(w,len(y)).reshape(-1,3).T]).ravel()
    extra=dict(T=np.r_[t['ix'],keeps],se=np.r_[t['se'],cc],B=Q,y=y[p],cov=full[np.ix_(p,p)])
    assert np.max(abs(Q.sum(axis=1)))<1.e-8
    return base,extra,status
def merge(blocks,fold,stage):
    T=np.unique(np.concatenate([d['T'] for h,d in blocks]))
    Q=helmert(len(T));u=len(Q);g=[];V=[];values=[];b=[]
    ix=np.concatenate([d['T'] for h,d in blocks]);se=np.concatenate([d['se'] for h,d in blocks])
    h=np.concatenate([np.full(len(d['T']),h) for h,d in blocks])
    W=np.diag((.55*se)**2)
    for width,ref in [(.060,3*ix+h%3),(.045,7*ix+h//3)]:
        a=width*bg.groups(ref)
        W+=a@a.T
    for seg,d in blocks:
        a=d['B'];B=a@Q[:,np.searchsorted(T,d['T'])].T
        g.append(np.kron(np.eye(3),B))
        V.append(d['cov']);values.extend(d['y'])
        b.append(np.vstack([a,np.zeros((2*len(a),a.shape[1]))]))
    W0=block_diag(*V);Z=block_diag(*b)
    W0+=Z@W@Z.T
    X=np.vstack(g)
    K=X.T@inverse(W0)
    J=symmetric(K@X);s=K@values
    M=J.copy();M[u:,u:]+=np.eye(u*2)/.75**2
    C=inverse(M);v=C@s
    assert np.max(abs(inverse(J)@K@X-np.eye(3*u)))<1.e-6
    name=stage+str(fold)
    t=bg.col([bg.read(D/'epochs.csv')[i] for i in T],'bjd')
    np.savez_compressed(H/f'fit_{name}.npz',T=T,Q=Q,v=v,C=C,time=t,vel=1000.*(Q.T@v[:u]),cols=[5,6],sd=.75,M=M,b=s,real=J)
    vel,e,o=v.reshape(3,-1)@Q
    return dict(fold=fold,stage=stage,segments=len(blocks),n=len(T),min_seg=np.bincount(ix)[T].min(),
      shifts=len(ix),odd_sd=np.std(o),r=np.corrcoef(vel,o)[0,1],rv_sd=np.std(vel),
      formal_sd=np.median(np.sqrt(np.diag(Q.T@C[:u,:u]@Q))),min_precision=np.linalg.eigvalsh(J)[0])
def run(fold):
    tr=[];te=[];status=[];stats=[]
    for h in sorted(int(p.stem.split('_')[-1]) for p in F.glob('status_prod_*.csv')):
        r=train(h,fold)
        if not r:continue
        a,b,tests=extend(h,fold,r)
        print(fold,h,len(a['T']),len(b['T']),flush=True)
        tr.append((h,a));te.append((h,b));status.extend(tests)
    for s,d in [('learn',tr),('reserved',te)]:stats.append(merge(d,fold,s))
    assert stats[1]['n']==22 and stats[0]['n']=={1:11,2:13,3:20}[fold]
    bg.save(H/('reserved_segments_%d.csv'%fold),status)
    bg.save(H/('reserved_fits_%d.csv'%fold),stats)
    print(stats)
if __name__=='__main__':run(int(sys.argv[1]))
