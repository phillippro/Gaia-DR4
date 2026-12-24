"""Roman CGI sensitivity for the conditional 16-year orbit at Tau Ceti.

Uses the unmodified roman-corgi/cgi_noise analytical model from the pinned
local inputs. Run this script with Python >=3.10 after roman_geometry.py.
"""
from pathlib import Path
from functools import lru_cache
import hashlib
import json
import sys

import numpy as np
import pandas as pd
import yaml

OUT = Path(__file__).resolve().parent/'work'/'imaging'/'roman'
INPUT = OUT/'inputs'
# The input directory holds an exact snapshot of each file needed by the model.
for name, rec in json.loads((INPUT/'github.json').read_text()).items():
    if hashlib.sha256((INPUT/name).read_bytes()).hexdigest() != rec['sha256']:
        raise ValueError('Changed input '+name)

sys.path.insert(0, str(INPUT))
import cgi_noise
import cgi_noise.cginoiselib as lib
from cgi_noise import unitsConstants as uc
from cgi_noise.tsnr_core import tsnr_pipeline

ROOT = cgi_noise.datapath
assert ROOT.resolve() == (INPUT/'cgi_noise'/'data').resolve()
# Cache only immutable input tables. The photometric and noise calculations
# below use the library's own pipeline; test uncached reference values too.
original_loader = lib.loadCSVrow
lib.loadCSVrow = lru_cache(maxsize=40)(original_loader)
REF = pd.read_csv(OUT.parent/'nominal.tsv', sep='\t').iloc[0]
BANDS = pd.read_csv(OUT/'bands.tsv', sep='\t').set_index('wavelength')
NEPTUNE = 24622000.
VMAG = 3.50


def get_config(mode):
    config = yaml.safe_load((ROOT/'Scenarios'/('OPT_IMG_'+mode+'.yml')).read_text())
    par = config['instrument']
    assert par['pp_Factor_CBE']==2. and par['bandwidth']==.1
    return config


def grid(config):
    cg, *_, cs = lib.loadCSVs(lib.getScenFileNames(config, ROOT))
    lo, hi = lib.workingAnglePars(cg,cs)
    # The library uses steps in the CG photometry and contrast stability
    # tables. Include both sides of each boundary, clipped to supported bins.
    edges = np.r_[lo, hi, cg.df.r_lam_D.values, cs.df.r_lam_D.values - .05]
    step = np.unique(np.clip(edges,lo,hi))
    return np.unique(np.r_[step[:-1]+1.e-6, step[1:]-1.e-6])


def maxphase(mode, cfg, wa, spectral_type='g5v', v=VMAG, zodi=1., verify=False):
    """Brightest phase allowed at a given projected radius, regardless of RV phase."""
    par = cfg['instrument']
    wl = int(round(par['wavelength']*1.e9))
    ag = BANDS.loc[wl, 'Ag']
    rho = wa*par['wavelength']/par['Diam']/uc.arcsec
    phase = np.arcsin(rho/REF.rho_max)
    params = dict(v_mag=v, specType=spectral_type, dist_pc=REF.distance_pc,
                  sma_AU=REF.axis_au, phaseAng_deg=np.degrees(phase),
                  radius_Rjup=NEPTUNE/uc.jupiterRadius, geomAlb_ag=ag, exoZodi=zodi)
    light = ag*(NEPTUNE/(REF.axis_au*uc.AU))**2*(
        np.sin(phase)+(np.pi-phase)*np.cos(phase))/np.pi
    signal, noise, residual = tsnr_pipeline(cfg, ROOT, params, verbose=False)
    # S/N(t) = r / sqrt(var/t + residual^2) for effective time t in seconds.
    def snr(hours):
        return signal/np.sqrt(noise.total/(hours*3600.)+residual**2)
    ceiling = signal/residual
    floor = light*5./ceiling
    if verify:
        # Check units, signs, rate-vs-time convention, caching, pupil table and
        # long-exposure limit independently of the simulated planet amplitude.
        t = lib.Target(**params)
        np.testing.assert_allclose(t.phaseAng_to_sep(t.sma_AU,t.dist_pc,t.phaseAng_deg),
                                   rho*1000.,rtol=1.e-10)
        np.testing.assert_allclose(t.albedo_from_geomAlbedo(t.phaseAng_deg,ag)*
                                   (NEPTUNE/(REF.axis_au*uc.AU))**2, light)
        seconds, _ = lib.compute_tsnr(snr(100), signal, noise, residual)
        np.testing.assert_allclose(seconds, 360000., rtol=1.e-9)
        cg, *_, cs = lib.loadCSVs(lib.getScenFileNames(cfg,ROOT))
        c = lib.coronagraphParameters(cg.df,cfg,wa,par['Diam'])
        dc = lib.contrastStabilityPars(cfg['DataSpecification']['CS_Type'],wa,cs)[0]
        np.testing.assert_allclose(floor, 5.*dc*c.PSFpeakI*c.CGintmpix/
                                   (par['pp_Factor_CBE']*c.CGcoreThruput),rtol=1.e-10)
        try:
            lib.compute_tsnr(5.,signal,noise,residual)
        except ValueError as e:
            assert 'not achievable' in str(e)
        else:
            raise ValueError('Reassess if any 5 sigma case is reachable')
    return dict(mode=mode, wa=wa, rho=rho, phase_deg=np.degrees(phase), star=spectral_type,
                V=v, exozodi=zodi, contrast=light, sat_5sigma=floor, signal=signal,
                variance_rate=noise.total, residual_rate=residual,
                snr25=snr(25), snr100=snr(100), snr_ceiling=ceiling,
                min_radius_earth=(NEPTUNE/uc.earthRadius)*np.sqrt(5./ceiling))


def optimize(mode):
    cfg = get_config(mode)
    angles = grid(cfg)
    d = pd.DataFrame([maxphase(mode,cfg,wa,verify=True) for wa in angles])
    peak = d.loc[d.snr100.idxmax()]
    sat = d.loc[d.snr_ceiling.idxmax()]
    lo = d.sat_5sigma.min()
    wl = int(round(cfg['instrument']['wavelength']*1.e9))
    # At fixed wavelength, the speckle floor is independent of V and zodi for
    # fixed stability assumptions. Cross-check the finite time sensitivity too.
    checks = []
    for v, star, z in [(3.5,'g5v',1.), (3.5,'k0v',1.), (5.,'g5v',1.), (3.5,'g5v',10.)]:
        check = maxphase(mode,cfg,peak.wa,star,v,z)
        checks.append(check)
        np.testing.assert_allclose(check['sat_5sigma'], peak.sat_5sigma, rtol=1.e-10)
    cache = lib.loadCSVrow
    try:
        lib.loadCSVrow = original_loader
        uncache = maxphase(mode,cfg,peak.wa)
    finally:
        lib.loadCSVrow = cache
    np.testing.assert_allclose(uncache['snr100'],peak.snr100,rtol=1.e-12)
    lim = BANDS.loc[wl,'max_12_20']
    assert lo>lim and d.snr_ceiling.max()<5.
    summary = dict(mode=mode, wavelength=wl, min_arcsec=d.rho.min(), max_arcsec=d.rho.max(),
                   min_sat_5sigma=lo, upper_light_12_20=lim, max_snr25=d.snr25.max(),
                   max_snr100=peak.snr100, rho_snr100=peak.rho, phase_snr100=peak.phase_deg,
                   max_snr_ceiling=sat.snr_ceiling, rho_ceiling=sat.rho,
                   best_gap=sat.sat_5sigma/sat.contrast, min_radius_earth=sat.min_radius_earth)
    return d, summary, checks


if __name__=='__main__':
    print('cgi_noise', cgi_noise.__version__, 'Python',sys.version.split()[0],
          'pandas',pd.__version__,'NumPy',np.__version__,flush=True)
    rows, sums, tests = [], [], []
    for mode in ('NFB1_HLC','WFB1_SPC','WFB4_SPC'):
        d, summary, checks = optimize(mode)
        print(summary,flush=True)
        rows.append(d)
        sums.append(summary)
        tests.extend(checks)
    for name, tab in [('noise',pd.concat(rows)),('summary',pd.DataFrame(sums)),
                      ('star_check',pd.DataFrame(tests))]:
        tab.to_csv(OUT/(name+'.tsv'),sep='\t',index=False,float_format='%.12g')
