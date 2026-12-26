"""Independent direct fit of the period-invariant offset and a response diagnostic."""
from offset_training import *
def direct(s,m,y,X,frac):
    r=np.zeros(len(y))
    A=eg.wave(s.a,eg.DAYS)[0]
    U=np.c_[s.X,A,np.ones(len(y))]
    for j,g in enumerate(np.unique(s.g)):
        keep=s.g!=g
        z=y+s.fold[j,:,m]-s.y[:,m]
        fit=np.linalg.lstsq(U[keep],z[keep],rcond=None)[0]
        h=z-frac*fit[-1]
        b=np.linalg.lstsq(X[keep],h[keep],rcond=None)[0]
        r[~keep]=h[~keep]-X[~keep]@b
    return r

def main():
    lock()
    p=st.original()
    out=[]
    for m,key in enumerate(st.METHODS):
        mats=[]
        for j in p.train:
            s=p.stars[j]
            b=st.fit(p,m,'visits',p.train[p.train!=j],excluded=[j])
            y=s.y[:,m]-s.corr(b)
            e=direct(s,m,y,s.X,0.)
            f=direct(s,m,y,s.X,1.)
            d=f-e
            mats.append(np.array([e@e,e@d,d@d])/(e@e+f@f))
        for sel in ['all','no_orbit','screened']:
            keep=eligible(p,sel)[p.train].astype(bool)
            m0,m1,m2=np.array(mats)[keep].mean(0)
            raw=-m1/m2
            out.append(dict(method=key,loss_stars=sel,n=keep.sum(),unrestricted=raw,fraction=np.clip(raw,0.,1.)))
    eg.save('preserve_point',out)
    print(pd.DataFrame(out).round(7).to_string(index=False))
    x=eg.read('preserve_point').query("loss_stars=='all'").set_index('method')
    q=st.tau_star()
    F,D=preserve(q)
    L0=eg.cross_operator(q.X,q.g)
    A=eg.wave(q.a,eg.DAYS)[0]
    ordinary=eg.read('offset_point').query("loss_stars=='all'").set_index('method')
    L1=eg.cross_operator(np.c_[q.X,np.ones(len(q.g))],q.g)
    shift=np.diag(L0@np.ones(len(q.g)))@D
    eg.check(shift@A,0.,1e-8)
    grid=np.unique(np.r_[np.arange(310,460.01,.2),eg.GRID,365.25,385.2])
    # Round before deduplication to avoid paired floating point representations.
    grid=np.unique(grid.round(4))
    Z=eg.wave(q.a,grid)
    size=np.linalg.norm(L0@Z,axis=(1,2))
    Rinv=np.linalg.inv(np.linalg.qr(L0@Z)[1])
    rows=[];scores=[]
    for m,key in enumerate(st.METHODS):
        w=x.loc[key].fraction
        y=q.y[:,m]-q.corr(st.coefs(m,'visits')[0])
        r0,r1=(st.errors(G,q,st.coefs(m,'visits')[0],m) for G in F)
        r=r0+w*(r1-r0)
        eg.check(r,direct(q,m,y,q.X,w))
        eg.check(direct(q,m,y,np.c_[q.X,A],w),st.errors(q.held(A),q,st.coefs(m,'visits')[0],m)+
            w*(st.errors(q.held(np.c_[A,np.ones(len(A))]),q,st.coefs(m,'visits')[0],m)-st.errors(q.held(A),q,st.coefs(m,'visits')[0],m)))
        L=L0-w*shift
        v=590*A@eg.projected(48.,60.,311.)
        eg.check(r-L@v,direct(q,m,y-v,q.X,w))
        scores.append(dict(method=key,fraction=w,no_orbit=eg.rms(r),reported=eg.rms(r-L@v),
                  free_orbit=eg.rms(direct(q,m,y,np.c_[q.X,A],w))))
        for rule,frac,diff in [('partial',ordinary.loc[key].fraction,L1-L0),('preserve',w,-shift),
                                 ('preserve_full',1.,-shift),('free',1.,L1-L0)]:
            moved=np.linalg.norm(diff@Z,axis=(1,2))*frac
            dmax=np.linalg.norm((frac*diff@Z)@Rinv,ord=2,axis=(1,2))
            S=np.linalg.svd(((L0+frac*diff)@Z)@Rinv,compute_uv=False)
            assert np.all(1-S[:,-1]<=dmax+1.e-8) and np.all(S[:,0]-1<=dmax+1.e-8)
            rows.append(pd.DataFrame(dict(method=key,rule=rule,fraction=frac,period=grid,
                      max_relative_response_change=dmax,smallest_rms_ratio=S[:,-1],largest_rms_ratio=S[:,0],
                      relative_response_change=moved/size,
                      relative_power=np.linalg.norm((L0+frac*diff)@Z,axis=(1,2))**2/size**2)))
    eg.save('preserve_curve',pd.concat(rows,ignore_index=True))
    eg.save('preserve_scores',scores)
    print(pd.DataFrame(scores).round(5).to_string(index=False))

if __name__=='__main__':main()
