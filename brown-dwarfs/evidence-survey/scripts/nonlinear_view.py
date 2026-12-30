"""Summaries of detector-space fits of a common asymmetric line shape."""
from robust_summary import *
import numpy as np
H=D/'spectral'/'profiles'
def main():
    lines=stack('spectral/profiles/nonlinear/run_nl*.csv')
    ref={r['name']:r for r in lines};assert len(ref)==len(lines)==12
    a=ref['nl0'];b=ref['nl5']
    nights=[];fits=[]
    with np.load(H/'fit_nl5.npz') as z:base=dict(z)
    with np.load(H/'fit_standard.npz') as z:rigid=dict(z)
    for r in lines:
        case=r['name']
        if not r.get('n_segments'):r['n_segments']=15
        with np.load(H/('fit_'+case+'.npz')) as z:
            Q=z['Q'];v=z['v'];C=z['C'];n=len(Q)
            np.testing.assert_array_equal(z['T'],base['T'])
            np.testing.assert_allclose(C@z['M'],np.eye(len(C)),atol=1.e-7)
            assert v.shape==C.shape[:1] and len(v) in (n,n*3)
            assert np.linalg.eigvalsh(C).min()>0. and np.isfinite(v).all()
            assert float(r['max_du'])<.0001
            Hn=np.kron(np.eye(len(v)//n),Q.T)*1000.
            X=Hn@v;V=Hn@C@Hn.T
            np.testing.assert_allclose(X[:n+1],z['vel'],atol=1.e-6)
            assert abs(X.sum())<1.e-6
            if case=='nl5zero':
                np.testing.assert_allclose(v,base['v'],atol=1.e-5)
                np.testing.assert_allclose(C,base['C'],atol=1.e-6)
                r.update(max_start_diff=1000.*np.max(abs(v-base['v'])))
            if case in ('nl0','nl5','nl35','nl20','nl5zero','nlTight','nlWeak'):
                assert int(r['pixels'])==int(a['pixels'])
                r.update(objective_gain=float(a['objective'])-float(r['objective']),
                     log_local_difference=float(r['log_local'])-float(a['log_local']))
            for j,t in enumerate(z['T']):
                y=dict(name=case,i=t,time=z['time'][j],rigid=rigid['vel'][j],velocity=X[j],sd_velocity=sqrt(V[j,j]))
                if len(X)==3*(n+1):
                    k,l=j+n+1,j+2*(n+1)
                    y.update(odd=X[l],even=X[k],sd_odd=sqrt(V[l,l]),sd_even=sqrt(V[k,k]),cov_ve=V[j,k],cov_vo=V[j,l],cov_eo=V[k,l])
                nights.append(y)
            fits.append(r)
    summary('cd_nonlinear',fits);summary('cd_nonlinear_times',nights)
if __name__=='__main__':main()
