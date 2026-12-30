"""Read both Gaia DR4 sources and the published GRAVITY astrometry once."""
from pathlib import Path
import numpy as np, csv, json
import fit_pair as fp
from astropy.time import Time
from astropy.coordinates import SkyCoord,get_body_barycentric,solar_system_ephemeris
from astropy import units as u
D=Path(__file__).resolve().parent
def run():
    a,b=[fp.read_epochs(D/(key+'_epoch.xml'),sid) for key,sid in zip('AB',('2885863400349980288','2885863400350524160'))]
    assert [a.n_ccd,b.n_ccd,len(a.al),len(b.al)]==[735,143,84,16]
    report,_=fp.fit(a,b,.4*1047.35/37.)
    (D/'pair.json').write_text(json.dumps(report,indent=2)+'\n')
    # Roberts et al. 2026 Table 4. MJD is taken to be at Earth in UTC.
    t=np.array([59859.320,60221.324])
    xy=np.array([[-2416.292,-1440.827],[-2381.907,-1442.561]])
    err=np.array([[.080,.244],[.108,.060]])
    rho=np.array([-.324,.573])
    obs=Time(t,format='mjd',scale='utc');ra,dec=b.position
    r=SkyCoord(ra*u.deg,dec*u.deg,frame='icrs')
    delta=(get_body_barycentric('earth',obs).xyz.to_value(u.au)*r.cartesian.xyz.value[:,None]).sum(0)*499.004783836/86400.
    tj=obs.tdb.jd+delta
    sep=fp.separation(a,b)
    out=dict(sid=np.array([a.source,b.source]),coord=np.array([a.position,b.position]),sep=sep,
        y=np.r_[a.al,b.al],p=np.r_[a.parallax,b.parallax],H=np.vstack([a.private,b.private]),
        jd=np.r_[a.jd,b.jd],body=np.r_[np.zeros(len(a.al)),np.ones(len(b.al))],day=np.r_[a.day,b.day],
        g_jd=tj,g_mjd=t,g_xy=xy,g_sig=err,g_rho=rho)
    np.savez_compressed(D/'cd_astrometry.npz',**out)
    v=np.diff(xy,axis=0)[0]/np.diff(tj)[0]*365.25
    plx=report['shared_parallax_mas'];r=np.linalg.norm(xy.mean(0))/plx
    m=r*np.sum((v/plx)**2)/(8*np.pi**2)
    print('reference',sep,'parallax',plx,'sky speed',v,np.linalg.norm(v),'projected AU',r,'escape mass',m,'BJD',tj)
if __name__=='__main__':run()

