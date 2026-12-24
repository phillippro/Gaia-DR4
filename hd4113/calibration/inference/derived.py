"""Science summaries across *all* posterior draws, including the 2027 clock."""
from pathlib import Path
import sys,json
import numpy as np
from predictions import FITS, OUTPUT, stats, q, MASS_RATIO, read, Time
from visibility import TARGET, LOCATIONS
from astropy import units as u
from report import neff


def utc(bjd, site):
    # BJD is a photon arrival time referred to the barycenter. The
    # topocentric, UTC time at a site must undo the light-time term too.
    t=Time(bjd,scale='tdb',format='jd',location=LOCATIONS[site],precision=1)
    x=t
    for _ in range(4):
        x=t-x.light_travel_time(TARGET,kind='barycentric',ephemeris='builtin')
    np.testing.assert_allclose((x.tdb+x.light_travel_time(TARGET,kind='barycentric',ephemeris='builtin')).jd,bjd,atol=5.e-9,rtol=0)
    return np.asarray(x.utc.isot).tolist()


def science(d,full):
    deg=np.deg2rad
    f=d['m_b']/(d['star']*MASS_RATIO+d['m_b'])
    alpha=1000.*d['parallax']*d['a_b']*f
    s=np.sin(deg(d['i_b']))
    cos=np.cos(deg(d['i_b']))*np.cos(deg(d['i_C']))+s*np.sin(deg(d['i_C']))*np.cos(deg(d['node_b']-d['node_C']))
    np.testing.assert_allclose(np.rad2deg(np.arccos(cos)),d['mutual'],atol=1.e-7,rtol=0)
    # Independently calculate the projected reflex size from the RV curve.
    check=d['K_b']/4740.470463533348*(d['P_b']/365.25)/(2.*np.pi)*np.sqrt(1-d['e_b']**2)
    np.testing.assert_allclose(f*d['a_b']*s,check,rtol=1.e-10,atol=1.e-12)
    z=d['Tp_b']+20*d['P_b']
    bjd=q(z.ravel())
    flags={}
    for k,v in dict(near_poles=np.minimum(d['mutual'],180-d['mutual'])<20,retro=d['mutual']>90,
                    inner_reverse=d['i_b']>90, high_mass=d['m_b']>3,
                    high_e=d['e_b']>.90).items():
        p=float(v.mean())
        flags[k]=dict(prob=p, n=int(v.sum()))
        if 0.<p<1:
            ess=neff(v.astype(float))
            flags[k].update(ess=ess, mcse=np.sqrt(p*(1-p)/ess))
    vals=dict(alpha_b_uas=alpha, alpha_sini_uas=alpha*s, mb_sini_Mj=d['m_b']*s,
              qb_au=d['a_b']*(1.-d['e_b']), qC_au=d['a_C']*(1.-d['e_C']),
              T2027_BJD_TDB=z, m_ratio_C=d['m_C']/(MASS_RATIO*d['star']))
    return dict(n=z.size,full=full,quantiles=[.025,.16,.5,.84,.975],
                intervals={k:q(v.ravel()) for k,v in vals.items()},probabilities=flags,
                m_b_p99=np.quantile(d['m_b'],.99),timing_sd_hr=24.*float(z.std()),
                T2027_LCO_UTC=utc(bjd,'LCO'), T2027_Paranal_UTC=utc(bjd,'Paranal'),
                T2027_TDB=Time(bjd,format='jd',scale='tdb',precision=1).isot.tolist())


def calculate(case):
    s=stats(case)
    full=s['sampling']['full']
    if full:
        names=['star','m_b','m_C','e_b','e_C','i_b','i_C','node_b','node_C','mutual',
               'K_b','parallax','Tp_b','P_b','a_b','a_C']
        with np.load(FITS/case/'full_posterior.npz') as f:
            d={k:f[k] for k in names}
            n=s['sampling']['keep']
            np.testing.assert_array_equal(f['chain'],np.broadcast_to(np.arange(24)[:,None],(24,n)))
            np.testing.assert_array_equal(f['step'],np.broadcast_to(np.arange(n)+s['sampling']['burn'],(24,n)))
        selected=read(case)
        for k,v in d.items():
            np.testing.assert_array_equal(v[:,::20].ravel(),selected[k])
            np.testing.assert_allclose(q(v.ravel()),s['diagnostics'][k]['q'],rtol=0,atol=1.e-10)
    else:
        d={k:v.reshape(24,-1) for k,v in read(case).items()}
    output=science(d,full)
    if full:
        assert s['probabilities']['retrograde']==output['probabilities']['retro']['prob']
    print(case,output['n'],output['intervals']['T2027_BJD_TDB'],output['T2027_LCO_UTC'],flush=True)
    (OUTPUT/f'{case}_derived.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    for case in sys.argv[1:] or ['extended','public']:
        calculate(case)
