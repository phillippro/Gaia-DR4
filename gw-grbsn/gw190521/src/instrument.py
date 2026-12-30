"""Verify time, flux and passband conventions from the archive products.
The comparison star plays no role in the construction of the PSF or the zero point.
"""
import io,zipfile
from astropy.io import votable
from astropy.time import Time
from brightness import *
from thermal import rj
from raw_ztf import ssb0,CHECK
def check_responses():
    q=[]
    for b in 'gri':
        data=votable.parse(str(DATA/'filters'/('ztf_'+b+'.xml'))).get_first_table().to_table()
        q.append((np.array(data['Wavelength'])/10.,np.array(data['Transmission'])))
    with zipfile.ZipFile(DATA/'filters/dr4.zip') as f:
        zp=f.read(next(v for v in f.namelist() if v.endswith('/zeropt_v3.5.txt'))).decode()
        g=float(zp.strip().splitlines()[0].split()[3])
        assert g==25.7189
        t=np.loadtxt(io.BytesIO(f.read(next(v for v in f.namelist() if v.endswith('/ExtPhotSystemDR4_v3.5.txt')))))
        q.append((t[:,0],np.where(t[:,1]<5,t[:,1],0.)))
    output=[]
    for b,(x,y) in zip(BANDS,q):
        assert np.all(np.diff(x)>0) and min(y)>=0
        f=np.interp(wave,x,y,left=0.,right=0.)/wave
        delta=max(abs(f/f.sum()-W[BANDS.index(b)+1]))
        direct=(2*K/(1+Z))*np.trapz(y/(x*1.e-7)**2/x,x)/np.trapz(y/x,x)
        err=direct/rj(b)-1.
        output.append(dict(band=b,n=len(x),max_weight_error=delta,raw_coefficient=direct,
                      table_coefficient=rj(b),fractional_delta=err))
        assert delta<1.e-13 and abs(err)<.001
    write('filters.csv',output)
    return g

def gaia(zp,ev):
    # Independent regrouping and time transformation from raw G measurements.
    with zipfile.ZipFile(DATA/'dr4_coefficients.zip') as z:
        errtab=np.loadtxt(io.BytesIO(z.read(next(f for f in z.namelist() if f.endswith('AdditionalErrorsGfov.csv')))),
                   skiprows=1,delimiter=',')
    z0=ssb0()
    tr=[]
    for r in rows('J1249_phot.csv'):
        try:t,m,y,e=[float(r[k]) for k in ['g_obs_time','g_mag','g_flux','g_flux_error']]
        except ValueError:continue
        if not np.isfinite(t+y+e) or e<=0:continue
        er=np.hypot(e,np.interp(m,errtab[:,0],errtab[:,1]))
        tr.append((t+55197,y,er,r['transit_id']))
    tr.sort()
    groups=[]
    for r in tr:
        if not groups or r[0]-groups[-1][0][0]>=1.:groups.append([])
        groups[-1].append(r)
    records=[]
    unit=3631.e6*10**(-.4*zp)
    for i,batch in enumerate(groups):
        t,f,e=np.array([a[:3] for a in batch]).T
        w=e**-2
        y=w@f/w.sum()
        chi=np.sum(((y-f)/e)**2)/max(1,len(f)-1)
        err=np.sqrt(max(chi,1.)/w.sum())
        tdb=Time(w@t/w.sum(),format='mjd',scale='tcb').tdb.mjd-z0
        if not -180<=tdb<=182:continue
        idx=np.flatnonzero(ev.ids==str(i)).item()
        assert ev.b[idx]=='G'
        diff=(y*unit-ev.flux[idx]*U)
        de=np.hypot(err*unit,.011*U)-ev.e[idx]*U
        dt=86400.*(tdb-ev.t[idx])
        assert abs(dt)<.02 and abs(diff)<1.e-6 and abs(de)<1.e-6,(i,dt,diff,de)
        records.append(dict(visit=i,n=len(f),time=tdb,flux=y*unit,quoted_err=err*unit,chi_reduced=chi,
                delta_seconds=dt,delta_flux=diff,delta_error=de))
    assert len(records)==8 and sum(v['n'] for v in records)==12
    write('gaia_refit.csv',records)

def check_star(ev):
    lookup={v['id']:v for v in rows('reduction_forced.csv') if v['use']=='1'}
    star=next(v for v in rows('ps1_reference.csv') if v['objID']==CHECK)
    g,r,i=[float(star[k+'MeanPSFMag']) for k in 'gri']
    D=[]
    for b in 'rg':
        rec,w=contrast(ev,b)
        ix=np.flatnonzero(w)
        a=[lookup[v] for v in ev.ids[ix]]
        f,e,c=np.array([[float(v[k]) for v in a] for k in ['check_flux','check_err','clr']])
        ref=10**(-.4*((r if b=='r' else g)-c*(g-r)-19))
        df=U*(f-ref)
        noise=ev.noise[np.ix_(ix,ix)]-np.diag(ev.e[ix]**2)
        v=w[ix]
        control=v@df
        sec=U*np.sqrt(v@(noise+np.diag(e**2))@v)
        for kind,coef in [('additive',np.ones_like(f)),('multiplicative',ev.flux[ix]/ref)]:
            correction=(v*coef)@df
            # Propagate independent comparison-star measurement error. For
            # the multiplicative diagnostic this uses a first-order expansion.
            se=np.hypot(rec['sigma'],np.linalg.norm(v*coef*e*U))
            D.append(dict(band=b,assumption=kind,control_raw=v@f*U,
                  control_expected=v@ref*U,control=control,control_sigma=sec,control_z=control/sec,
                  original=rec['delta'],corrected=rec['delta']-correction,conservative_error=se))
    print('check star',D[0])
    write('comparison.csv',D)
    r=[]
    for band in 'rg':
        rec,w=contrast(ev,band)
        for j in np.where(w>0)[0]:
            keep=np.where(np.arange(len(w))==j,0.,np.maximum(w,0.))
            keep/=keep.sum()
            field=np.array([lookup[k]['field'] if k in lookup else 'Gaia' for k in ev.ids])
            for b in np.unique(field[w>0]):
                idx=(field==b)&(w<0)
                keep[idx]=-keep[field==b].sum()*w[idx]/w[idx].sum()
            assert abs(keep.sum())<1.e-10 and abs(keep@ev.cal@keep)<1.e-10
            r.append(dict(band=band,removed=ev.ids[j],removed_day=ev.t[j],
                 reduction=keep@ev.flux*U,error=np.sqrt(keep@ev.C@keep)*U))
    write('omit_peak.csv',r)

if __name__=='__main__':
    zp=check_responses()
    ev=Event()
    gaia(zp,ev)
    check_star(ev)
