"""Offline audit of observations, frame calibration and projected matrices.

Use with the public-input review distribution. Source catalogs, archive
results and the ESA abscissae are in observations/. The calibrated IRDIS
measurements are derived data. This program does not reduce detector files.
"""
import os
for k in ('OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[k]='1'
import csv, json, hashlib
from pathlib import Path
import numpy as np
from astropy.table import Table
from astropy.time import Time
from astropy.utils import iers
from frame_fit import sky, MAS, fit, select
iers.conf.auto_download=False

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'observations'
info=json.loads((ROOT/'inputs.json').read_text())
CATALOG=DATA/'controls_allsky.csv'
with np.load(ROOT/'matrix.npz') as f:
    observed=f['rows']
    reference=f['reference']
    covariance=f['cov']


def data(name):
    return list(csv.DictReader((DATA/name).open()))


def check(alpha,design,tol=2.e-8):
    stored=observed[observed[:,1]==alpha]
    assert stored.shape==design.shape and design.shape[1]==16
    np.testing.assert_allclose(stored,design,rtol=0,atol=tol)
    print(['RV','Gaia','Hipparcos','Relative'][alpha],len(design),
          'rows, maximum absolute matrix error',np.max(abs(stored-design)),flush=True)


def hip(tab):
    z=fit(CATALOG)
    remembered=info['tie']
    raw,stars,_,_=select(CATALOG)
    ra=np.deg2rad(stars['hra']-10.8028)
    dec=np.deg2rad(stars['hdec'])
    origin=np.deg2rad(-37.9832)
    h2=np.sin((dec-origin)/2)**2+np.cos(origin)*np.cos(dec)*np.sin(ra/2)**2
    within=h2<=np.sin(np.deg2rad(11.))**2
    assert raw==z['input_rows']==51427 and len(stars)==51352
    assert within.sum()==z['held_out_n']==1874
    assert (~within).sum()==z['n']==49478
    assert 3391 not in stars['hip'] and 5000774703569900800 not in stars['source_id']
    assert z['sha256']==remembered['sha256']
    for k in z:
        if k!='sha256':np.testing.assert_allclose(z[k],remembered[k],rtol=1.e-7,atol=5.e-8)
    correction=np.asarray(z['hip_minus_dr4'])
    np.testing.assert_allclose(correction,info['applied'],atol=1.e-8,rtol=0)
    print('Calibration on',z['n'],'stars, field excluded',z['held_out_n'],flush=True)
    print('Hipparcos minus DR4 at J1991.25',correction,'widths',z['sigma'],flush=True)
    h,=data('hipcat.csv')
    assert h['hip']=='3391' and int(h['sn'])==5
    # Orthogonal Cartesian axes used for an independent calculation of
    # the tangent-plane coordinates and the rotation of the velocity vector.
    p,e,n=sky(float(h['ra']),float(h['dec']))
    q,u,v=sky(float(tab['ra0'][0]),float(tab['dec0'][0]))
    pm=e*float(h['pm_ra'])+n*float(h['pm_de'])
    axes=np.vstack([u,v])
    catalog=np.r_[MAS*(axes@p[0])/np.dot(p[0],q[0]),axes@pm[0],float(h['plx'])]
    np.testing.assert_allclose(catalog,info['raw_hip_reference'],rtol=0.,atol=8.e-8)
    orbit,dt,parf,cs,sn,res,sig=np.loadtxt(DATA/'H003391.d').T
    assert len(dt)==int(h['ntr'])==97 and len(np.unique(orbit))==30 and sig.min()>0
    H=np.column_stack((cs,sn,cs*dt,sn*dt,parf))
    rc=np.linalg.lstsq(H/sig[:,None],res/sig,rcond=None)[0]
    assert max(abs(rc))<.002
    x=dt-(2017.5-1991.25)
    factor=5.063*23.84/MAS*31557600/149597870.7
    tt=x/(1+factor*x)
    L=np.column_stack((cs,sn,cs*tt,sn*tt,parf,0*x))
    # The per-abscissa correction is subtracted, including the parallax
    # factor and the drift in the frame since J1991.25.
    uncal=res+H@catalog-L[:,:4]@reference[:4]
    y=uncal-H@correction
    jd=2451545.+(dt-8.75)*365.25
    rows=np.column_stack((jd,2+0*x,y,sig,orbit,L,H))
    check(2,rows,2.e-7)
    effects=H@correction
    print('Projected corrections in mas, min, median, max',np.quantile(effects,[0,.5,1]),flush=True)


def gaia(tab):
    assert set(tab['source_id'])=={5000774703569900800} and len(tab)==105
    rows=[]
    # Work row by row, excluding the sky mapper. Keep observer times and
    # barycentric time corrections separate until converting TCB to TDB.
    for i in sorted(range(len(tab)),key=lambda j:tab['obs_time_tcb'][j][1]):
        r=tab[i]
        flags=np.ma.filled(np.asarray(r['used_by_agis_al']),False)
        assert not flags[0]
        if not np.any(flags):continue
        g=0 if not rows else rows[-1][4]+1
        for j in np.flatnonzero(flags):
            def at(k):
                z=r[k]
                return float(z[j] if np.ndim(z) else z)
            day=(at('obs_time_tcb')+at('obs_time_bary_corr'))/86400e9
            theta=np.deg2rad(at('scan_pos_angle'))
            s,c=np.sin(theta),np.cos(theta)
            dt=day/365.25-7.5
            f=1./(1.+5.051237*23.84/MAS*31557600/149597870.7*dt)
            design=np.array([s,c,dt*s*f,dt*c*f,f*at('parallax_factor_al'),at('colour_factor_al')])
            y=at('centroid_pos_al')-design[:4]@reference[:4]
            rows.append([day,1.,y,at('centroid_pos_error_al'),g,*design,*[0.]*5])
    rows=np.asarray(rows)
    assert len(rows)==679 and len(np.unique(rows[:,4]))==77
    rows[:,0]=Time(2455197.5,rows[:,0],format='jd',scale='tcb').tdb.jd
    check(1,rows)


def velocities():
    rows=[]
    archive=data('archive.csv')
    assert len(archive)==len(set(x['origin'] for x in archive))==446
    for x in archive:
        assert x['pipeline']=='espdr/3.6.0' and x['mask']=='G8'
        if int(x['rv_quality'])!=1 or float(x['err_mps'])<=0:continue
        day=x['date_obs'][:10]
        group=int(day>='2007-06-01')+int(day>='2014-11-01')
        rows.append([float(x['BJD_TDB']),0.,float(x['RV_mps'])-5000.,float(x['err_mps']),group]+[0.]*11)
    assert len(rows)==442
    pairs=json.loads((DATA/'public_rv.json').read_text())['parameters']
    p={x['variableName']:next((v for k,v in x.items() if k.endswith('Values')),[]) for x in pairs}
    for i,inst in enumerate(p['instrument_name']):
        if inst!='HIRES':continue
        if not all(p[k][i] for k in ['status_public','drs_qc','is_latest_drs']):continue
        if p['source_product_file_ext'][i] not in ('PUB','POSTDRS_A'):continue
        assert p['pub_bibcode'][i]=='2017arXiv1702.03571'
        t=p['rjd'][i]+2400000.
        rows.append([t,0.,p['rv'][i],p['rv_err'][i],3+int(t>=2453237)]+[0.]*11)
    rows=np.array(sorted(rows,key=lambda r:(r[4],r[0])))
    assert len(set(rows[:,0]))==len(rows)==459
    check(0,rows)


def relative():
    h=[r for r in data('sphere_astrometry.csv') if r['use']=='orbit']
    assert len(h)==4 and all(r['band']=='H2' for r in h)
    raw=np.array([[r['east_mas'],r['north_mas']] for r in h],float)
    np.testing.assert_allclose(raw,info['xy'][:4],atol=5.1e-5,rtol=0.)
    t=np.array([float(r['mjd_utc'])+2400000.5 for r in h])
    np.testing.assert_allclose(t,info['days'][:4],atol=1.e-8,rtol=0)
    xy=np.array(info['xy'])
    np.testing.assert_array_equal(xy[4:],[[463.182,580.074],[463.313,580.792]])
    np.testing.assert_allclose(info['days'][4:],[2460627.661,2460632.526],rtol=0,atol=1.e-8)
    matrix=np.zeros((12,16))
    matrix[:,0]=np.repeat(info['days'],2)
    matrix[:,1:4]=np.column_stack((np.full(12,3.),xy.ravel(),np.ones(12)))
    matrix[:,4]=np.repeat(np.arange(6),2)
    matrix[:,5:7]=np.tile(np.eye(2),(6,1))
    check(3,matrix)
    with (DATA/'image_covariance_mas2.csv').open() as f:
        r=csv.reader(f)
        axes=next(r)[1:]
        cells=list(r)
    assert [z[0] for z in cells]==axes==[k+' '+dir for k in info['labels'] for dir in ('E','N')]
    np.testing.assert_allclose(covariance,np.array([z[1:] for z in cells],float),atol=1.e-12,rtol=0)
    np.linalg.cholesky(covariance)


if __name__=='__main__':
    for key,name in [('hipcat.csv','hipcat.csv'),('CORALIE_DR1_archive.csv','archive.csv'),
                     ('public_DACE','public_rv.json'),('epoch.xml','epoch.xml')]:
        assert hashlib.sha256((DATA/name).read_bytes()).hexdigest()==info['input_sha256'][key]
    tab=Table.read(DATA/'epoch.xml',format='votable')
    velocities()
    gaia(tab)
    relative()
    hip(tab)
    print('All public-input rows verified.',flush=True)
