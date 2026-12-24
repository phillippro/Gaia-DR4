"""Solve the optimistic 5-sigma CGI thresholds used in the browser.

Each instrument bin has fixed throughput and stellar leakage. Changing the
injected flux re-evaluates the model, including the planet count rate. Dust
is held at the nominal orbital distance for all samples in the browser.
"""
import numpy as np
import pandas as pd
from roman_noise import OUT, REF, VMAG, BANDS, NEPTUNE, uc, get_config, ROOT, tsnr_pipeline


def threshold(config, alpha, ag, reference, hours):
    def signal(contrast):
        params = dict(v_mag=VMAG, specType='g5v', dist_pc=REF.distance_pc,
                      sma_AU=REF.axis_au, phaseAng_deg=alpha,
                      radius_Rjup=NEPTUNE/uc.jupiterRadius*np.sqrt(contrast/reference),
                      geomAlb_ag=ag, exoZodi=1.)
        rate, variance, systematic = tsnr_pipeline(config, ROOT, params, verbose=False)
        return rate/np.sqrt(variance.total/(3600*hours)+systematic**2)
    c = reference
    for _ in range(12):
        val = signal(c)
        if abs(val-5) < 1.e-6:
            return c, val
        c *= 5./val
    raise RuntimeError((hours,c,val))


def solve():
    records = []
    d = pd.read_csv(OUT/'noise.tsv', sep='\t')
    for mode, z in d.groupby('mode'):
        cfg = get_config(mode)
        wl = round(cfg['instrument']['wavelength']*1.e9)
        ag = BANDS.loc[wl, 'Ag']
        assert len(z)%2 == 0
        for i in range(0,len(z),2):
            a,b = z.iloc[i],z.iloc[i+1]
            # The samples in noise.tsv lie just inside adjacent boundaries.
            pad = 1.e-6*a.rho/a.wa
            assert b.rho > a.rho and np.isclose(a.sat_5sigma,b.sat_5sigma,atol=0,rtol=1.e-9)
            c25,v25 = threshold(cfg, a.phase_deg, ag, a.contrast, 25.)
            c100,v100 = threshold(cfg, a.phase_deg, ag, a.contrast, 100.)
            assert c25 > c100 > a.sat_5sigma
            records.append(dict(mode=mode,lo=a.rho-pad,hi=b.rho+pad,limit25=c25,
                                limit100=c100,limit_floor=a.sat_5sigma,
                                check25=v25,check100=v100))
        print(mode,len(z)//2,'bins',flush=True)
    out = pd.DataFrame(records)
    for mode,z in out.groupby('mode'):
        np.testing.assert_allclose(z.hi.to_numpy()[:-1],z.lo.to_numpy()[1:],atol=2.e-10)
    out.to_csv(OUT/'curves.tsv',sep='\t',index=False,float_format='%.12g')


if __name__=='__main__':
    solve()
