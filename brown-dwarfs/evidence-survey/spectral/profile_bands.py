"""Predict a Doppler shift in one set of spectral orders using the asymmetry
of *other* orders. Allow a separate free shift for each predictor segment
at each epoch. As a result, common velocity and calibration terms project
exactly out of the shape measurement. The target and predictor share no
pixels or inferred template coefficients. No folding on an orbital period.
"""
from profile_merge import *
def bands(tag,keep):
    data=[];shape=[]
    for h in eligible():
        with np.load(H/f'block_{h:02d}.npz') as s:a=dict(s)
        (data if keep(h) else shape).append((h,a))
    T,Q,P,b,R=combine_segments(data);n=len(Q)
    # Standard unmodified rigid-velocity estimator, on selected orders.
    V=inverse(P[:n,:n]);v=V@b[:n]
    J=np.zeros((2*n,2*n));g=np.zeros(2*n)
    noise_err=[];finer_err=[]
    for h,a in shape:
        A=a['contrast'];w=len(A)
        X=np.kron(np.eye(2),proj(a['ix'],A,w,T,Q))
        i=np.r_[0:w,5*w:7*w]
        W=a['info'][np.ix_(i,i)]
        L=W[w:,:w]@inverse(W[:w,:w])
        B=np.hstack([-L,np.eye(w*2)])
        U=B@W
        # A column representing an arbitrary common or calibration shift
        # cannot contribute to the shape normal equations.
        C=X.T@U[:,:w]
        noise_err.append(np.max(abs(C)))
        J+=X.T@U[:,w:]@X;g+=X.T@B@a['rhs'][i]
        finer_err.append(X.T@B@a['response'][i,:w]@X[:w,:n])
    assert max(noise_err)<1.e-6
    J=symmetric(J);Js=J+np.eye(2*n)/.75**2
    Z=inverse(Js);imp=Z@sum(finer_err)
    x=Z@g;C=block_diag(V,Z)
    assert not np.any(C[:n,n:])
    a=np.r_[v,x]
    m=(a.reshape(3,-1)@Q)
    t=bg.col([bg.read(D/'epochs.csv')[i] for i in T],'bjd')
    np.savez_compressed(H/f'fit_{tag}.npz',T=T,Q=Q,v=a,C=C,vel=m[0]*1000.,time=t,cols=[5,6],sd=.75,
                       M=block_diag(P[:n,:n],Js),b=np.r_[b[:n],g],real=block_diag(P[:n,:n],J))
    err=np.sqrt(np.diag(C)).reshape(3,-1).mean(axis=1)
    var=np.linalg.solve(J,g)
    raw=np.vstack([m[0],(var.reshape(2,-1)@Q)])
    d=dict(name=tag,velocity_segments=' '.join(str(h) for h,r in data),shape_segments=' '.join(str(h) for h,r in shape),
             n=len(T),Nrv=len(data),Nshape=len(shape),projection=max(noise_err),alt_odd=np.trace(imp[n:])/n,
             alt_odd_gain=np.linalg.norm(imp[n:])/np.sqrt(n),
             alt_even_gain=np.linalg.norm(imp[:n])/np.sqrt(n),r_odd=np.corrcoef(m)[0,2],r_even=np.corrcoef(m)[0,1],
             r_raw=np.corrcoef(raw)[0,2],s_rv=err[0],s_even=err[1],s_odd=err[2],
             ln_shape=.5*(g@x-np.linalg.slogdet(Js)[1])-len(x)*np.log(.75))
    print(d,flush=True)
    return d
def combine():
    entries=[]
    for tag,f in [('long',lambda h:h<9),('short',lambda h:h>=9),('ordereven',lambda h:h//3%2==0),
                  ('orderodd',lambda h:h//3%2==1)]:
        entries.append(bands(tag,f))
    bg.save(H/'cross_bands.csv',entries)
if __name__=='__main__':combine()
