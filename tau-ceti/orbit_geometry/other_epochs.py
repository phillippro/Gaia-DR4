"""Compact sufficient data to refit the Hipparcos and Lick panels offline."""
import envelope as eg
from hipparcos import records,weighted,design
from rv_band import prepare,EPOCH
import numpy as np

def compact(x):
    return np.round(np.array(x,dtype=float),15).tolist()
def other():
    h=records()
    w=1./h.sigma.to_numpy()
    Q=np.linalg.qr(design(h)*w[:,None])[0]
    val=h.obs.to_numpy()*w
    fit=(val-Q@(Q.T@val))/w
    L,y,C=weighted(h,'global')
    eg.check(eg.rms(y)**2*C,(fit*w)@(fit*w))
    G,r,f=weighted(h,'group')
    hip=dict(group_matrix=compact(G*eg.rms(w)),group_error=compact(r*eg.rms(w)),t=compact(h.year_offset),east=compact(h.east),north=compact(h.north),
         sigma=compact(h.sigma),group=h.group.astype(int).tolist(),Q=compact(Q.T),res=compact(fit))
    b=eg.read('velocities')
    t,H,v,z,_,_=prepare(b,'standard',np.random.default_rng(8))
    Q=np.linalg.qr(H*z[:,None])[0]
    pre=v*z
    pre-=Q@(Q.T@pre)
    # The four era zero points and the slope are already removed.
    # Only derived nuisance residuals are needed for the free sine/cosine fit.
    lick=dict(t=compact(t-EPOCH),Q=compact(Q.T),w=compact(z),res=compact(pre/z))
    return dict(hip=hip,lick=lick)

