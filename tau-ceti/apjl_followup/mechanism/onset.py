"""Do variations in clipping within a star imply a signed bias or a precision change?"""
from scans import *
from focal import joined
from mapping import linked
from scipy.linalg import lstsq

def fixed_block(u,indicator):
    # Each block is a single star, row and field. Fit the visit and
    # detector fixed effects jointly, allowing missing CCDs in a visit.
    _,i=np.unique(u.idx,return_inverse=True)
    strips,af=np.unique(u.af,return_inverse=True)
    A=np.eye(len(strips))[af]
    T=np.eye(max(i)+1)[i]
    H=np.c_[T,A]
    p=2.*np.pi*u.phase.values
    ph=np.c_[np.sin(p),np.cos(p),np.sin(2*p),np.cos(2*p)]
    W=(A[:,:,None]*ph[:,None,:]).reshape(len(A),-1)
    assert (u.ipd_err>0).all()
    Y=np.c_[u[indicator].astype(float),u.al,np.log(u.ipd_err)]
    Z=np.c_[Y,W]
    v=Z-H@lstsq(H,Z,cond=1.e-10)[0]
    np.testing.assert_allclose(H.T@v,0,atol=2.e-5)
    # Fit per-star phase on top of visit and static detector terms.
    R=np.c_[H,W]
    b=Y-R@lstsq(R,Y,cond=1.e-10)[0]
    np.testing.assert_allclose(R.T@b,0,atol=2.e-5)
    return v,b,strips

def fit(g,name,x,field,B=1200):
    stars=np.unique(g.sid)
    n=len(stars)
    k=35
    raw=np.zeros((7,n,k,k))
    phase=np.zeros((n,3,3))
    parts=[]
    for (sid,row),u in g.groupby(['sid','row']):
        v,b,af=fixed_block(u,x)
        j=np.searchsorted(stars,sid)
        h=np.r_[np.arange(3),3+(4*(af.astype(int)[:,None]-2)+np.arange(4)[None,:]).ravel()]
        raw[row-1,j][np.ix_(h,h)]=v.T@v
        phase[j]+=b.T@b
    rng=np.random.default_rng(30218)
    prob=np.ones(n)/n
    W=np.r_[np.ones((1,n)),rng.multinomial(n,prob,size=(B if n>1 else 0))]
    blocks=raw.sum(0)
    plain=blocks[:,:3,:3]
    cov=np.zeros((len(W),3,3));diag=np.zeros(n)
    # For a single star, sharing by star or by detector gives exactly the
    # same nuisance space. Reuse its SVD projection for both. A ridge in
    # a nearly saturated one-star design can otherwise dominate the residual.
    penalty=0.
    if n==1:
        cov=phase.copy()
        diag=phase[:,0,0].copy()
    for row in (range(7) if n>1 else []):
        nrm=raw[row]
        use=np.flatnonzero(nrm.sum(0).diagonal()>1.e-10)
        use=np.r_[np.arange(3),use[use>=3]]
        r=nrm[:,use,:][:,:,use]
        # Numerical regularization for empty CCDs in bootstrap resamples.
        Q=(W@r.reshape(n,-1)).reshape(len(W),len(use),len(use))
        if len(use)>3:
            C=np.linalg.solve(Q[:,3:,3:]+np.eye(len(use)-3)*1.e-9,Q[:,3:,:3])
            cov+=Q[:,:3,:3]-Q[:,:3,3:]@C
            c=np.r_[1.,0.,0.,-C[0,:,0]]
            penalty+=1.e-9*(C[0,:,0]@C[0,:,0])
        else:
            cov+=Q[:,:3,:3]
            c=np.r_[1.,0.,0.]
        diag+=np.einsum('i,kij,j->k',c,r,c)
    np.testing.assert_allclose(diag.sum()+penalty,cov[0,0,0],rtol=1.e-6,atol=1.e-5)
    for scheme,mat,scores in [('fixed',W@plain.reshape(n,9),plain[:,0,0]),
                ('shared_phase',cov,diag),('per_star_phase',W@phase.reshape(n,9),phase[:,0,0])]:
        m=mat.reshape(len(W),3,3)
        if m[0,0,0]<1.e-7:continue
        valid=m[:,0,0]>1.e-6
        for j,k in enumerate(['al','log_ipd_error'],start=1):
            coeff=m[valid,0,j]/m[valid,0,0]
            if j==2:coeff=np.exp(coeff)-1.
            lo,hi=(np.quantile(coeff[1:],[.025,.975]) if len(coeff)>1 else [np.nan,np.nan])
            parts.append(dict(group=name,field=field,predictor=x,phase=scheme,quantity=k,nstars=n,informative=sum(scores>1.e-6),
                         visits=g.idx.nunique(),nccd=len(g),neff=scores.sum()**2/(scores@scores),maximum=scores.max()/scores.sum(),
                         coefficient=coeff[0],lo=lo,hi=hi,completed=len(coeff)-1))
    return parts
def run():
    t,v,d=read()
    a=joined(t,v,d)
    s=a[(a.role=='field')&(a.G>=5)&(a.G<6)&(a.gate==4)&(a.af>=2)].copy()
    tests=[('onset','sat',s),('clean_onset','sat',s[(~s.peak)&(~s.blend)&(s.ci>=100)&(s.ci<1900)])]
    b=linked(t,v,d)
    b=b[(b.G<5)&b.sat&(~b.disagree)&(b.af>=2)&(b.gateflags==0)&(~b.peak)&(~b.blend)]
    tests.extend([('plateau','area98',b[b.role=='field']),('plateau_tau','area98',b[b.sid==0])])
    results=[]
    for name,x,q in tests:
        a=q[q.groupby('idx').af.transform('size')>=5].copy()
        for field,g in a.groupby('fov'):
            r=fit(g,name,x,field)
            results.extend(r)
            print(name,field,len(g),'AL',[(u['phase'],round(u['coefficient'],2)) for u in r if u['quantity']=='al'],flush=True)
    save('onset',results)
if __name__=='__main__':run()
