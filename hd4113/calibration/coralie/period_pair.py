"""Post hoc dissection of visibility period 23 with independent held-out predictions.
All index keys are zero based. The period was chosen after influence screening.
No detection p-values can be assigned from a single selected period.
"""
import json
import numpy as np
from dataset import assemble, OUTPUT
from sampling import FITS, values
from predictions import read,take
from predictive import compute
from stress import describe,show
from epoch import CCD
from setup_fit import fitted


def check():
    c=CCD()
    ref=assemble()
    g=ref.rows[ref.rows[:,1]==1]
    t=g[:,4].astype(int)
    assert np.array_equal(t,c.group[c.good])
    keep=c.period[c.good]==22
    rows=g[keep]
    gate=c.gate[c.good][keep]
    ids=rows[:,4].astype(int)
    assert np.array_equal(np.unique(ids),[43,44]) and len(rows)==17
    print('Gates',gate,flush=True)
    d=read('extended_periodout_22')
    residual=np.vstack([compute(rows,ref.meta,take(d,slice(i,i+360)))[1]
                        for i in range(0,len(d['P_b']),360)])*1.e3
    assert residual.shape==(14400,17)
    mean=residual.mean(axis=0)
    P=np.cov(residual.T,ddof=0)
    diag=(rows[:,3]*1000.)**2+np.mean(d['J_CCD']**2)
    C=diag*np.eye(len(diag))+np.mean(d['J_Gaia']**2)*(ids[:,None]==ids[None,:])
    cov=C+P
    W=np.array([(ids==k)/diag for k in [43,44]])
    W/=W.sum(axis=1,keepdims=True)
    m=W@mean
    V=W@cov@W.T
    S=np.sqrt(np.diag(V))
    held=dict(ids=ids.tolist(),gates=gate.tolist(),n=len(residual),
              O_minus_P_uas=m.tolist(),sd_pred_uas=S.tolist(),z=(m/S).tolist(),
              covariance_uas2=V.tolist(),corr=V[0,1]/np.prod(S),d2=m@np.linalg.solve(V,m),
              d2_all=mean@np.linalg.solve(cov,mean))
    print('heldout',held,flush=True)
    comp={}
    # Drop one transit. Approximate the new distribution from each side,
    # with the linear variables integrated out, and compare where both pass.
    for name in ['extended_periodout_22','extended']:
        base=fitted(name)
        h=base.rows[base.rows[:,1]==1]
        np.testing.assert_array_equal(h,g[~keep] if name.endswith('_22') else g)
        with np.load(FITS/name/'param_draws.npz') as f:
            lp=f['lp'].ravel()
            p=f['p'].reshape(len(lp),-1)
        np.testing.assert_allclose(base(p[::41]),lp[::41],rtol=0,atol=1e-7)
        phys=values(p,base)
        comp[name]={}
        for k in [43,44]:
            new=assemble(drop_transit=k)
            np.testing.assert_array_equal(new.rows[new.rows[:,1]==1],g[t!=k])
            q=describe(phys,new(p)-lp)
            comp[name][str(k)]=q
            show(name+f' drop {k}',q)
        (OUTPUT/'pair.json').write_text(json.dumps(dict(prediction=held,tests=comp),indent=2,allow_nan=False)+'\n')

if __name__=='__main__':check()
