"""Validate the Student RV offsets, their Jacobian and the absolute density ratio."""
import json
import numpy as np
from scipy.stats import norm, t
from dataset import assemble, orbit, OUTPUT
from sampling import FITS, values, reconstruct, initialize
from refine import transform


def verify():
    with np.load(FITS/'extended'/'param_draws.npz') as f:
        p=f['p'][:,9]
        saved=f['lp'][:,9]
    m=assemble()
    initial,a=m(p,True)
    np.testing.assert_allclose(initial,saved,rtol=0,atol=1.e-7)
    rng=np.random.default_rng(4381)
    raw=rng.normal(size=(len(p),m.nr))
    raw[0]=0.
    raw[1]*=6.
    z=np.c_[p,raw]
    soft=np.r_[np.ones(m.nr+3),np.full(m.nr,np.inf)]
    np.testing.assert_array_equal(transform(z,soft)[:,-m.nr:],raw)
    jd,_,y,err,g=m.rows[m.rows[:,1]==0,:5].T
    g=g.astype(int)
    d=values(p,m)
    r=y-orbit(d,'b',jd)[1]-orbit(d,'C',jd)[1]
    var=err**2+p[:,15+g]**2
    A=np.eye(m.nr)[g]
    W=(1/var)@A
    center=((r/var)@A)/W
    offset=center+raw/np.sqrt(W)
    np.testing.assert_allclose(center,a[:,159:159+m.nr],atol=1.e-7,rtol=0)
    results={}
    for nu in [6,10]:
        model=assemble('extended',f'joint_rvt{nu}')
        score,x=model(z,True)
        assert np.isfinite(score).all()
        np.testing.assert_allclose(offset,x[:,159:159+m.nr],rtol=0,atol=1.e-7)
        # At fixed parameters calculate the exact normalized log ratio
        # between flat-offset Student and integrated Gaussian densities.
        u=(r-offset[:,g])/np.sqrt(var)
        ratio=(t.logpdf(u,df=nu)-norm.logpdf(u)).sum(1)+norm.logpdf(raw).sum(1)
        delta=score-initial-ratio
        np.testing.assert_allclose(delta,0.,atol=2.e-6,rtol=0)
        restored,names=reconstruct(model,z,score,rng)
        np.testing.assert_allclose(offset,np.array([restored[k] for k in names[-m.nr:]]).T,atol=1.e-7,rtol=0)
        pilot=initialize(model,rng,48,2)
        assert pilot.shape==(48,z.shape[1]) and np.isfinite(model(pilot)).all()
        results[nu]=dict(n=len(delta),max_error=float(abs(delta).max()))
    (OUTPUT/'student_test.json').write_text(json.dumps(results,indent=2)+'\n')
    print('independent Student log-density ratios',results)


if __name__=='__main__':
    verify()
