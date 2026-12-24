"""Check the scalar innovations and offset restoration against dense matrices."""
import json
import numpy as np
from dataset import assemble, orbit, OUTPUT
from sampling import FITS, values, reconstruct, initialize


def verify():
    with np.load(FITS/'extended'/'param_draws.npz') as f:
        p=f['p'][::2,7]
        v=f['lp'][::2,7]
    base=assemble()
    log0,x0=base(p,True)
    np.testing.assert_allclose(log0,v,atol=1.e-7,rtol=0.)
    m=assemble('extended','joint_gp')
    assert m.nr==8 and m.rv_gp
    z=np.column_stack([p,np.zeros(len(p)),np.ones(len(p))])
    score,x=m(z,True)
    np.testing.assert_allclose(score,log0,atol=1.e-7,rtol=0.)
    np.testing.assert_allclose(x[:,:10],x0[:,:10],atol=1.e-7,rtol=0.)
    z[:,-2]=np.tile([.01,1.,2.,4.,8.,25.],2)
    z[:,-1]=np.log([1.,5.,30.,90.,180.,365.25,365.,175.,45.,20.,10.,1.])
    sigma,tau=z[:,-2],np.exp(z[:,-1])
    score,x=m(z,True)
    assert np.isfinite(score).all()
    t,_,y,err,k=m.rows[m.rows[:,1]==0,:5].T
    k=k.astype(int)
    assert (np.diff(t)>0).all() and (np.diff(k)<0).any()
    A=np.eye(m.nr)[k]
    d=values(z,m)
    residual=y-orbit(d,'b',t)[1]-orbit(d,'C',t)[1]
    e=[]
    for i,(s,l) in enumerate(zip(sigma,tau)):
        v=err**2+z[i,15+k]**2
        y=residual[i]
        def project(cov):
            C=np.linalg.solve(cov,np.column_stack([A,y]))
            P=A.T@C[:,:-1]
            beta=np.linalg.solve(P,A.T@C[:,-1])
            qq=(y-A@beta)@(C[:,-1]-C[:,:-1]@beta)
            det=np.linalg.slogdet(cov)[1]+np.linalg.slogdet(P)[1]
            return qq,det,P,beta
        a=project(np.diag(v))
        b=project(np.diag(v)+s*s*np.exp(-np.abs(t[:,None]-t)/l))
        L=x[i,159+m.nr:].reshape(m.nr,m.nr)
        beta=np.linalg.solve(L.T,x[i,159:159+m.nr])
        ref=log0[i]-.5*(b[0]+b[1]-a[0]-a[1]+(s/5.)**2)
        e.append([abs(score[i]-ref),abs(x[i,6]-b[0]),abs((x[i,8]-x0[i,8])-(b[1]-a[1])),
                  np.max(abs(L@L.T-b[2])),np.max(abs(beta-b[3]))])
    r=np.array(e).max(0)
    assert np.max(r)<2.e-6,r
    rng=np.random.default_rng(338)
    assert initialize(m,rng,48,2).shape==(48,28)
    restored,names=reconstruct(m,z,score,rng)
    assert len(names)==19 and np.isfinite(np.array(list(restored.values()))).all()
    result=dict(n=len(z),max_errors=dict(zip(['log_posterior','quadratic','log_det','normal','offset'],r)),
                amplitude=[sigma.min(),sigma.max()],timescale=[tau.min(),tau.max()])
    (OUTPUT/'rv_gp_validation.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(result,flush=True)


if __name__=='__main__':
    verify()
