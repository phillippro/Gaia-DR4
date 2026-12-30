"""Exact IAS15 forward model at the actual imaging, scan and RV epochs."""
from dynamics import *
def direct(m,x,h,epoch=None,eps=1.e-9,with_c=False):
    init,checks,total=initialize(m,x,h,epsilon=eps)
    d=m.d;N=m.ni;I=N+m.ng+m.nh
    t=np.r_[d['ti'],d['tg'],d['tr']] if epoch is None else np.atleast_1d(epoch)
    n=len(t);ix=np.argsort(t)
    A=np.empty((n,3));B=np.empty((n,3));c=np.zeros((n,3))
    pl=x[m.nw-1];speed=AU/(86400*YR)
    for f in (False,True):
        ids=ix[t[ix]>=m.t0] if f else ix[t[ix]<m.t0][::-1]
        s=init.copy();s.dt=.003 if f else -.003;s.exit_min_distance=.00072;s.exit_max_distance=500.
        a=s.particles[0];b=s.particles[1];g=s.particles[2] if m.known else None
        for j in ids:
            s.integrate((t[j]-m.t0)/YR)
            A[j]=a.x*pl,a.y*pl,a.vz*speed
            B[j]=b.x*pl,b.y*pl,b.vz*speed
            if g is not None:c[j]=g.x*pl,g.y*pl,g.vz*speed
    if epoch is not None:
        if with_c:
            assert m.known
            return B-A,A,B,c-A
        return B-A,A,B
    image=np.where(d['bb'][:,None],B[:N,:2],c[:N,:2])-A[:N,:2]
    scan=(A[N:I,:2]*d['H'][:,:2]).sum(1)+pl*d['pf']
    return np.r_[image.ravel(),scan,A[I:,2]]
def audit():
    from condition import reference_noise
    for k in ['4747','206893']:
        m=Model(k);x=m.w0
        W,_=m.whiten(reference_noise(m))
        for h in ['', 'B','A']:
            p=np.r_[x,np.log(277.59),np.log(.8 if h=='A' else .03),.17,-.4,1.,2.,3.] if h else x
            t=time.time();a=direct(m,p,h);elapsed=time.time()-t
            b=direct(m,p,h,eps=1.e-11)
            K=m.predict(p,h)[0]
            print(k,h,elapsed,max(abs(a-b)),max(abs((K-a)[m.icol])),max(abs((K-a)[m.acol])),max(abs((K-a)[m.rcol])),np.linalg.norm(W@(K-a)),flush=True)
            assert np.linalg.norm(W@(a-b))<.002
            if k=='4747' and not h:assert np.max(abs(a-K))<1.e-6
if __name__=='__main__':audit()

