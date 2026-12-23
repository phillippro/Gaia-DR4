"""Verify frozen posterior summaries, statuses, raw indices and reproducible orbits offline."""
from model import *
from compare import epoch_rv
import pandas as pd
from numpy.testing import assert_allclose

def validate():
    df=pd.read_csv('results/joint.csv')
    checks=pd.read_csv('results/seeds.csv')
    assert len(checks)==48 and len(df[df.test=='base'])==16
    for (job,c),dt in checks.groupby(['job','mode']):
        assert dt.seed.nunique()==len(dt)==3
        row=df[(df.job==job)&(df.case==c)&(df.test=='base')].iloc[0]
        assert_allclose(row.logZ,logsumexp(dt.logZ)-np.log(3),atol=3e-6)
        assert (dt.prior_diff<.01).all()
    assert (df.unphysical_flux.dropna()==0).all()
    for v in ['out_m','out_P','in_m','in_P','out_inc','out_a0','in_a0','pi','jit','APOGEE','RAVE']:
        a=df[[v+str(x) for x in [16,50,84]]].dropna().to_numpy()
        assert (np.diff(a,axis=1)>=0).all()
    obs=pd.read_csv('results/observed.csv',dtype={'transit':str})
    assert len(obs)==427
    assert_allclose(obs.observed-obs.fit50,obs.oc50,atol=1.e-8)
    fc=pd.read_csv('results/velocity_forecast.csv')
    assert len(fc)==63 and len(fc[fc.year==2027])==3
    assert_allclose(fc[fc.year==2027][['delta_v_16','delta_v_50','delta_v_84']],0.,atol=1.e-10)
    for star,kind in [(12,'L'),(12,'H'),(17,'L')]:
        M0[star]=MS[star]
        mo=Model(star,kind)
        job=f'{star}{kind}_dark'
        this=obs[obs.job==job]
        S=pd.read_csv('results/'+job+'_state.csv.gz')
        U=S[[f'u{i}' for i in range(mo.ndim)]].to_numpy()
        assert len(U)==1024 and np.isfinite(U).all()
        assert_allclose(mo.calc(U)[0],S.m1,atol=1.e-8)
        assert (mo(U)>-1.e10).all()
        assert_allclose(epoch_rv(mo,U[:8],mo.tr),mo.motion(U[:8])[1],atol=1.e-9)
        assert_allclose(this[this.series=='AL'].observed,mo.y,atol=1.e-8)
        assert_allclose(this[this.series=='RV'].observed,mo.v,atol=1.e-8)
        assert list(this[this.series=='AL'].transit)==list(map(str,mo.tid))
    for nm in ('12L_dark','12S_dark','12L_ms','17L_dark','17L_ms'):
        row=pd.read_csv('results/'+nm+'_replicas.csv').iloc[0]
        assert row.post_ess>500
    print('Verified 48 SMC runs, five nested checks, 427 fit rows and three posterior state files.')
if __name__=='__main__':validate()
