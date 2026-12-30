"""Numerical and source checks for the Gaia follow-up."""
from periods import *
from datetime import date,timedelta
import platform,scipy
def check():
    assert len(G)==56==len(np.unique(G['transit_id']))
    assert np.all(G['source_id']==SID) and np.all(V['source_id']==SID)
    assert np.all(np.diff(G['t'])>0) and np.all(G['sig']>0) and len(V)==51
    assert np.ptp(G['ra0'])==np.ptp(G['dec0'])==0
    assert np.allclose(G['t']*YR+57936.375,G['mjd_tcb'],rtol=0,atol=1.e-9)
    assert np.isclose(np.ptp(G['t']),float(meta['al_span']))
    print('Python, NumPy, SciPy',platform.python_version(),np.__version__,scipy.__version__)
    m=Joint()
    assert np.unique(m.groups).size==31 and m.nobs==151
    assert m.alop.shape==(51,56)
    # Verify weighted projection without the QR implementation used by the fitter.
    for h,p in params('gaia').items():
        host=h if h!='none' else ''
        x,y,v,al,vv=m.predict(p,host)
        state=np.linalg.lstsq(m.nuisance/G['sig'][:,None],(m.gaia_obs-al)/G['sig'],rcond=None)[0]
        a=m.nuisance@state+al
        obs=m.gaia_obs
        r=(a-obs)/G['sig']
        re=m.resid(p,host)[m.blockslices[2]]
        np.testing.assert_allclose(r@r,re@re,rtol=1.e-9)
        if h=='none':
            result=[dict(source_id=str(SID),transit_id=str(row['transit_id']),mjd=row['mjd_tcb'],date=str(date(1858,11,17)+timedelta(days=int(row['mjd_tcb']))),
                         obs_al_mas=row['y'],sig_mas=row['sig'],angle_rad=row['psi'],parallax_factor=row['pf']) for row in G]
        for i,w in enumerate(result):
            w[h+'_model_mas']=a[i]+G['y'][i]-obs[i]
            w[h+'_residual_mas']=obs[i]-a[i]
        if host:
            # Only the star can produce extra motion of the Gaia photocentre in this model.
            nod=np.array(m.resid(p[:17]))
            delta=sum(design(m,k,P0,p[15])@basis(p[17+4*j:21+4*j]) for j,k in enumerate(host))
            np.testing.assert_allclose(nod+delta,m.resid(p,host),rtol=0,atol=3.e-9)
    write('gaia_models.csv',result)
    for cfg in (dict(),dict(rvs=True),dict(group=.05)):
        z=Joint(**cfg)
        for h,p in params('gaia').items():
            if h=='none':continue
            step=np.maximum(1.,abs(p))*1e-7
            dp=np.diag(step)
            J=np.stack([(z.resid(p+u,h)-z.resid(p-u,h))/(2*d) for u,d in zip(dp,step)]).T
            assert max(np.linalg.norm(z.jac(p,h)-J,axis=0)/np.maximum(np.linalg.norm(J,axis=0),1.))<4.e-5
            alt=sum(design(z,k,P0,p[15])@basis(p[17+4*j:21+4*j]) for j,k in enumerate(h))
            np.testing.assert_allclose(z.resid(p[:17])+alt,z.resid(p,h),rtol=0,atol=3e-9)
        p=params('gaia')['A']
        a=z.predict(p,'A')
        b=z.predict(p,'B')
        n=z.predict(p[:17])
        for j in [0,1]:
            np.testing.assert_allclose(a[j][z.b],b[j][z.b])
            np.testing.assert_allclose(b[j][z.c],n[j][z.c])
        np.testing.assert_allclose(b[3],n[3])
        assert not np.allclose(a[3],n[3])
        np.testing.assert_allclose(b[2],n[2])
        assert not np.allclose(a[2],n[2])
        if z.rvs:
            np.testing.assert_allclose(b[4],n[4])
            q=p.copy()
            q[16]+=70
            np.testing.assert_allclose(z.resid(p,'A')[z.blockslices[3]],z.resid(q,'A')[z.blockslices[3]],atol=1e-10)
    with (DATA/'before.csv').open() as f:
        old={x['host']:float(x['score']) for x in csv.DictReader(f) if x['case']=='main'}
    for r in read('fixed.csv'):
        assert r['converged']=='True'
        h=r['host']
        t=r['case']
        if t=='original':
            assert abs(old[h]-float(r['score']))<.001
            z=Joint(gaia=False)
        else:z=Joint(**CASES[t])
        p=np.array(json.loads(r['parameters']))
        res=z.resid(p,h if h!='none' else '')
        np.testing.assert_allclose(res@res,float(r['score']),atol=1.e-6)
        # Independent evaluation of the imaging and velocity terms with the original model.
        orig=z.base.resid(p,h if h!='none' else '')
        np.testing.assert_allclose(res[:len(orig)-2],orig[:-2],atol=2.e-9)
    for filename in ['previous_alternatives.csv','period_refits.csv','best_periods.csv']:
        for r in read(filename):
            p=np.array(json.loads(r['parameters']))
            t=float(r['period_d'])
            if len(p)==18+4*len(r['host']):p=p[:-1]
            if r['host']=='AB':t=(t,P0)
            z=Joint(**CASES[r['case']])
            res=z.resid(p,r['host'],t)
            np.testing.assert_allclose(res@res,float(r['score']),atol=1.e-6)
            assert r['converged']=='True'
    assert all(r['A_converged']==r['B_converged']=='True' for r in read('influence.csv'))
    assert len(read('influence.csv'))==47 and len(read('period_refits.csv'))==33
    assert max(abs(float(x['difference_in_catalogue_errors'])) for x in read('catalogue_check.csv'))<.41
    for r in read('calibration.csv'):
        sims=np.loadtxt(OUT/('noise_'+r['noise']+'.csv'),delimiter=',',skiprows=1)
        vals=sims[:,int(r['statistic']=='B_P0_fixed')]
        assert int(r['exceed'])==np.sum(vals>=float(r['score'])) and len(vals)==int(r['trials'])
    print('Passed ID, cadence, projection, perspective, derivatives, host signs, independent velocities, previous fit, catalogue, refitted scores, convergence and noise checks.')
if __name__=='__main__':check()
