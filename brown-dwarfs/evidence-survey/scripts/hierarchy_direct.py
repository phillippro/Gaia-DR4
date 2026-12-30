"""Interacting-orbit validation of the HD 206893 noise hierarchy.
Mixture proposal with a unit-Jacobian translation of the wide state from nbody.py.
The conditional calibration weights are recomputed at each interacting trajectory.
"""
from nbody import *
from hierarchy import setup1,allocation,specs,odds,change
import sys
def process(i,n=2048):
    k,j,p,tag,hill=specs()[i]
    assert k=='206893' and hill==0.
    m=Model(k,data=setup1(k,tag));h=HOSTS[j];end=m.nw+7*len(h)
    X,M,w,z,Z,E=load(k,j,['scale%02d'%i],2)
    rng=np.random.default_rng(1733121+i);ix=resamp(w,n,rng)
    x0,delta,base,rem=translation(m)
    new=X[ix].copy();shift=rng.random(n)<.75;new[shift,:m.nw]+=delta
    lw=np.full(n,-np.inf);q=np.zeros((n,3));y0=m.d['ti'][m.isgr]
    t0=time.time();n_bad=0;test=0.
    for b,x in enumerate(new):
        p1=x[:end];s=x[end:]
        L,R=m.score(p1,h,s)
        if L<-1.e90:n_bad+=1;continue
        alt=p1.copy();alt[:m.nw]-=delta
        den=np.logaddexp(L+np.log(.25),m.score(alt,h,s)[0]+np.log(.75))
        y=m.predict(p1,h)[0]
        try:y1=direct(m,p1,h)
        except (rebound.Encounter,rebound.Escape):n_bad+=1;continue
        W,ld=m.whiten(s);rn=W@(y1-m.y)
        dk=change(m,y,s)[0];dn=change(m,y1,s)[0]
        # Prior and proposal depend on the osculating state at the common epoch.
        lw[b]=L-den+.5*(R[14:17].sum()-rn@rn)+dn-dk
        q[b]=allocation(m,y1,s,y0)
        if b<16:
            test=max(test,abs(L-m.chi(p1,s,h)[2]-dk))
            assert test<2.e-5
            assert abs(lw[b]-(R[20]-.5*(ld+rn@rn)+dn-den))<2.e-5
        if b%256==0:print(i,b,round(time.time()-t0,1),flush=True)
    adjustment=logsumexp(lw)-np.log(n)
    chunks=[logsumexp(a)-np.log(len(a)) for a in np.array_split(lw,8)]
    rows=odds(new,m,h,lw,z+adjustment,tag,i,'ias15',q)
    for r in rows:r.update(n=n,seed=1733121+i,n_bad=n_bad,unshifted_z=z,dln_shift=adjustment,
            chunk_se=np.std(chunks,ddof=1)/np.sqrt(8.),runs=len(Z),spread=np.ptp(Z),test=test,seconds=time.time()-t0)
    name='orbit_noise_%02d'%i
    write(name,rows);p0=O/'nbody';p0.mkdir(exist_ok=True)
    np.savez_compressed(p0/(name+'.npz'),ix=ix,shift=shift,lw=lw,allocation=q,delta=delta)
    print(rows[-2],flush=True)
if __name__=='__main__':process(*map(int,sys.argv[1:]))

