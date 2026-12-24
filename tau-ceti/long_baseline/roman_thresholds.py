"""Conditions needed to change the Roman imaging conclusion at the nominal period."""
import numpy as np
import pandas as pd
from roman_noise import (ROOT, OUT, REF, BANDS, NEPTUNE, VMAG, uc, lib, tsnr_pipeline,
                         get_config)


def phase(alpha):
    return (np.sin(alpha)+(np.pi-alpha)*np.cos(alpha))/np.pi


def h(alpha):
    return np.sin(alpha)**2*phase(alpha)


def peak_phase():
    """Phase that maximizes reflected light at fixed projected separation."""
    # Below pi/2 the derivative of h has a single interior zero.
    low, high = 0., np.pi/2
    for _ in range(55):
        a = .5*(low+high)
        if 2*np.cos(a)*phase(a)-(np.pi-a)*np.sin(a)**2/np.pi > 0:
            low=a
        else:
            high=a
    return high


PEAK = peak_phase()


def distance_bound(projected_au, floor, ag):
    """Largest r that can meet the 5-sigma speckle limit at this projected offset.

    At fixed projected separation s, r=s/sin(alpha), so the reflected flux
    ratio is Ag*(Rp/s)^2 * h(alpha). The smaller root gives the largest r.
    """
    high = PEAK
    target = floor/ag*(projected_au*uc.AU/NEPTUNE)**2
    if target > h(high):
        return np.nan
    low = 0.
    for _ in range(55):
        a = .5*(low+high)
        if h(a) < target:
            low = a
        else:
            high = a
    r = projected_au/np.sin(high)
    assert np.isclose(ag*(NEPTUNE/(r*uc.AU))**2*phase(high),floor,atol=1.e-16)
    return r


def snr(cfg, row, radius, ag, hours=100., distance=None):
    # For an instantaneous eccentric-orbit snapshot the target parameter
    # sma_AU enters only as r (projected separation, light and exozodi).
    r = REF.axis_au if distance is None else distance
    alpha = row.phase_deg if distance is None else np.degrees(
        np.arcsin(row.rho*REF.distance_pc/r))
    pars = dict(v_mag=VMAG, specType='g5v', dist_pc=REF.distance_pc,
                sma_AU=r, phaseAng_deg=alpha,
                radius_Rjup=radius*uc.earthRadius/uc.jupiterRadius, geomAlb_ag=ag, exoZodi=1.)
    rate, variance, systematic = tsnr_pipeline(cfg,ROOT,pars,verbose=False)
    return rate/np.sqrt(variance.total/(3600*hours)+systematic**2)


def finite_pass(cfg, frame, limits, ag):
    """Search the brighter branch at each sampled angle for a 100 h threshold."""
    best_r = 0.
    found = None
    for q, upper in sorted(((q, r) for q, r in zip(frame.itertuples(), limits)
                            if np.isfinite(r)), key=lambda x: -x[1]):
        if upper <= best_r:
            break
        s = q.rho*REF.distance_pc
        lower = max(s/np.sin(PEAK), best_r)
        def at(r):
            return snr(cfg, q, NEPTUNE/uc.earthRadius, ag, distance=r)
        if at(lower) < 5.:
            continue
        assert at(upper) < 5.
        for _ in range(25):
            mid = .5*(lower+upper)
            if at(mid) >= 5.:
                lower = mid
            else:
                upper = mid
        best_r = lower
        found = (best_r, 1.-best_r/REF.axis_au, q.rho,
                 np.degrees(np.arcsin(s/best_r)), at(best_r))
        assert abs(found[-1]-5.) < 1.e-5
    return found if found else (np.nan,)*5


def thresholds(mode, frame):
    cfg = get_config(mode)
    w = int(round(cfg['instrument']['wavelength']*1.e9))
    ag = BANDS.loc[w, 'Ag']
    radii = []
    bound = np.inf
    checked = 0
    best = None
    frame = frame.sort_values('min_radius_earth')
    for q in frame.itertuples():
        radii.append(distance_bound(q.rho*REF.distance_pc, q.sat_5sigma, ag))
        # The infinite-exposure threshold is a lower bound for this bin.
        if q.min_radius_earth >= bound:
            continue
        checked += 1
        radius = NEPTUNE/uc.earthRadius*np.sqrt(5./q.snr100)
        for _ in range(12):
            val = snr(cfg,q,radius,ag)
            if abs(val-5.) < 1.e-5:
                break
            radius *= np.sqrt(5./val)
        assert abs(val-5.) < 2.e-4
        if radius < bound:
            bound = radius
            best = q
    assert snr(cfg,best,bound*.99,ag) < 5. < snr(cfg,best,bound*1.01,ag)
    best_r = max([r for r in radii if np.isfinite(r)], default=np.nan)
    min_e = max(0., 1.-best_r/REF.axis_au) if np.isfinite(best_r) else np.nan
    r100, e100, rho100, phase100, verify100 = finite_pass(cfg, frame, radii, ag)
    return dict(mode=mode, wl=w, albedo=ag, radius_infinite=frame.min_radius_earth.min(),
                radius_100h=bound, rho_100h=best.rho, phase_100h=best.phase_deg,
                tilt_min_deg=90.-best.phase_deg, min_albedo_RN=ag*(bound*uc.earthRadius/NEPTUNE)**2,
                max_r_au_infinite=best_r, min_e_infinite=min_e, checked=checked,
                pass_r_au_100h=r100, pass_e_100h=e100, pass_rho_100h=rho100,
                pass_phase_100h=phase100, pass_snr=verify100,
                check_snr=snr(cfg,best,bound,ag))


if __name__ == '__main__':
    d = pd.read_csv(OUT/'noise.tsv',sep='\t')
    rows=[]
    for mode,z in d.groupby('mode'):
        rows.append(thresholds(mode,z))
        print(rows[-1],flush=True)
    pd.DataFrame(rows).to_csv(OUT/'thresholds.tsv',sep='\t',index=False,float_format='%.11g')
