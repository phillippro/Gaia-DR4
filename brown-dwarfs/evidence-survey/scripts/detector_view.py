"""Diagnostics on identical CD-35 2722 B pixels.

The orbital factors are conditional on one reduction. Cross-representation
comparisons below require restoration of the integral over free nightly
velocities, with the same flux observations and calibration priors.
All normalizations are conditional on the fitted templates. Keep the linear
and nonlinear calculations in separate tables. Never multiply reductions.
"""
from robust_summary import *
import numpy as np
H=D/'spectral/profiles'
def determinant(a):
    s,l=np.linalg.slogdet(a)
    assert s>0.
    return l
def check(case):
    with np.load(H/('fit_'+case+'.npz')) as f:
        v,C,M,Q=f['v'],f['C'],f['M'],f['Q']
        u=len(Q);m=len(v)//u
        assert u==21 and m in (1,3)
        np.testing.assert_allclose(M@C,np.eye(len(v)),rtol=1.e-8,atol=3.e-7)
        np.testing.assert_allclose(v[:u]@Q*1.e3,f['vel'],atol=1.e-6)
        cov=Q.T@C[:u,:u]@Q*1.e6
        t=f['T']
    # One integration in the space of all latent shape and velocity
    # contrasts. The other works in the orbital observation space only.
    # Units here are km/s throughout. A change to m/s adds the same
    # 21 log(1000) constant for all models with all 22 dates.
    rng=np.random.default_rng(4316);out=[]
    for j in range(8):
        slope=np.r_[1.,rng.normal(size=m-1)]
        if j==0:slope[1:]=0.
        W=np.kron(slope,np.eye(u))
        B=rng.normal(size=(u,4))*.03
        R=B@B.T+np.diag(np.exp(rng.uniform(-8.,-2.5,u)))
        y=rng.normal(0.,.13,u);r=W@v-y
        V=W@C@W.T+R
        s=-.5*(r@np.linalg.solve(V,r)+determinant(V))
        Gi=np.linalg.solve(R,W);S=M+W.T@Gi
        a=Gi.T@r
        b=-.5*(r@np.linalg.solve(R,r)-a@np.linalg.solve(S,a)+determinant(S)-determinant(M)+determinant(R))
        out.append(dict(name=case,rep=j,k=m,projected=s,integrated=b,err=abs(s-b)))
    assert max(z['err'] for z in out)<3.e-7
    return out
def frames():
    f=stack('spectral/profiles/nonlinear/frame_obs*.csv')
    o=stack('spectral/profiles/nonlinear/observer_obs*.csv')
    t=stack('spectral/profiles/nonlinear/run_obs*.csv')
    c=stack('spectral/profiles/nonlinear/logdet_obs*.csv')
    z={r['name']:r for r in c}
    assert len(z)==len(t)>=8
    ref={a['name']:a for a in read('results/cd_nonlinear.csv')}
    data=[];per=[]
    with np.load(H/'fit_nl5.npz') as q:template=dict(q)
    scans=read('spectral/epochs.csv')
    for r in t:
        label=r['name'];q=z[label]
        assert r['converged']=='1' and int(r['pixels'])==562376
        cells=[a for a in f if a['label']==label]
        assert sum(int(a['samples']) for a in cells)==int(r['pixels'])
        s=0.;v=dict(name=label,spec_local=q['corrected_local'])
        for (name,),g in group([a for a in o if a['label']==label],'frame').items():
            assert len(g)==15 and sum(int(a['nobs']) for a in g)==562376
            s-=sum(int(a['nk'])*log(float(a['sd'])) for a in g)
            v[name+'_prior']=g[0]['sd']
            v[name+'_rms']=sqrt(sum(int(a['nobs'])*float(a['rms'])**2 for a in g)/562376)
        assert abs(float(q['corrected_local'])-float(q['log_local'])-s)<1.e-6
        with np.load(H/f'fit_{label}.npz') as a:
            np.testing.assert_array_equal(a['T'],template['T'])
            u=len(a['Q']);k=len(a['v'])//u
            X=np.kron(np.eye(k),a['Q'].T)*1000.
            mean=X@a['v'];var=X@a['C']@X.T
            v['velocity_diff']=np.std(mean[:22]-template['vel'])
            if k==3:
                v['odd_similarity']=np.corrcoef(mean[44:],template['v'][42:]@template['Q'])[0,1]
            for i,h in enumerate(a['T']):
                sub=[g for g in cells if int(g['index'])==h]
                assert np.ptp(floats(sub,'berv'))<1.e-5
                j=dict(label=label,index=h,date=scans[h]['date'],berv=sub[0]['berv'],nsegments=len(sub),
                       stationary_rms=sqrt(sum(int(g['samples'])*float(g['rms'])**2 for g in sub)/sum(int(g['samples']) for g in sub)))
                for l,d in enumerate(['velocity','even','odd'][:k]):
                    p=i+22*l;j[d]=mean[p];j[d+'_sd']=sqrt(var[p,p])
                per.append(j)
        b=ref['nl5' if k==3 else 'nl0']
        v.update(d_local=float(q['corrected_local'])-float(b['log_local']),
                 gain_objective=float(b['objective'])-float(q['objective']),gain_resid=float(b['flux'])-float(q['flux']))
        for q in 'pixels iteration vel_rms sd_rv even_rms odd_rms vel_vs_odd rigid_vs_odd max_du'.split():v[q]=r.get(q,'')
        data.append(v)
    summary('cd_observer_frames',data);summary('cd_observer_epochs',per)
    return {r['name']:float(r['spec_local']) for r in data}|{q:float(ref[q]['log_local']) for q in ('nl0','nl5','nl35','nlTight')}
def combine():
    norm=frames()
    cm=read(H/'pixel_summary.csv')
    constant={r['model']:float(r['ln_extra']) for r in cm if r['template']=='bt18'}
    assert abs(constant['ref']-constant['rigid']-221.093961)<1.e-5
    assert abs(constant['dual']-constant['reverse'])<1.e-5
    assert abs((norm['obsFull']-norm['obsRigid'])-181.768)<.01
    # The fixed and responding reductions have identical profile data,
    # and differ only in two priors on the velocity law.
    t=read('results/cd_doppler.csv')
    for label in ['linear','iterated']:
        pairs=[]
        for a in t:
            c=a['case'];name=a['profile']
            if label=='linear':
                if c in ('fixed','joint'):m='ref'
                elif c=='vel':m='rigid'
                elif c.startswith('cmbt18'):m=c[len('cmbt18'):-1]
                else:continue
                ln=constant[m]-constant['ref']
            else:
                if name not in norm:continue
                m=name;ln=norm[name]-norm['nl5']
            pairs.append(dict(case=c,profile=name,model=m,ln_pixel_delta=ln,conditional_BF=a['mixed'],bf_low=a['lo'],
                 bf_high=a['hi'],p_window=a['near'],ln_response=float(a['ln_sum']),
                 total=ln+float(a['ln_sum']),no_sat=ln+float(a['ln_null']),yes_sat=ln+float(a['ln_sat'])))
        best=max(q['total'] for q in pairs)
        baseline=next(q for q in pairs if q['case']==('joint' if label=='linear' else 'nl5X'))
        for q in pairs:
            q['relative_best']=q['total']-best
            for k in ('total','no_sat','yes_sat'):q['d_'+k]=q[k]-baseline['total']
            assert abs(log(float(q['conditional_BF']))-q['yes_sat']+q['no_sat'])<1.e-7
        summary('cd_detector_'+label,sorted(pairs,key=lambda q:-q['total']))
    q=read(H/'pixel_visibility.csv')
    for a in q:
        b=next(r for r in q if all(r[k]==a[k] for k in ('case','temperature')) and r['source']==a['dest'] and r['dest']==a['source'])
        assert abs(float(a['observed'])-float(b['destination']))<1.e-6
        assert 0<=float(a['shared_fraction'])<=1. and abs(float(a['observed'])+float(a['increment'])-float(b['total']))<1.e-6
    summary('cd_projected_response',[a for a in q if a['source'] in ('odd','shape')])
    rows=stack('spectral/profiles/gain_*_tests.csv')
    for a in rows:assert int(a['segments'])>6 and int(a['n'])>100
    summary('cd_gains',rows)
    trials=[]
    for f in ['nl0','nl5','d50_s075','cmbt18theory','cmmatchedref','cmmatchedtheory','cmmatchedrigid']+sorted(z for z in norm if z.startswith('obs')):
        trials.extend(check(f))
    summary('cd_projection_checks',trials)
if __name__=='__main__':combine()
