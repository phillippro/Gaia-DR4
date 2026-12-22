"""Nominal flux and AL effects for two encounters, conditional on a simple blend.
We treat the foreground as a point source with constant throughput during
one exposure. Adopt each positive measured total flux as an unocculted
normalisation and estimate the star from other transits. This is a scale
estimate, not a likelihood for a resolved or clipped source.
"""
from pathlib import Path
import numpy as np
import pandas as pd

def scale(tab,events):
    k=['star','jpl_x_mas','jpl_y_mas','jpl_vx_mas_s','jpl_vy_mas_s']
    z=tab.merge(events[k],on='star',validate='many_to_one')
    x=z.jpl_x_mas+z.jpl_vx_mas_s*z.tdelta
    y=z.jpl_y_mas+z.jpl_vy_mas_s*z.tdelta
    angle=np.deg2rad(z.scan_deg)
    z['sep_al_mas']=x*np.sin(angle)+y*np.cos(angle)
    u=z.ref_flux/z.flux
    u=u.where((u>0)&(u<1))
    q=z.overlap_s/z.E
    z['fraction_star']=u
    z['lost_rate']=q*z.ref_flux
    z['drop_ppm']=1e6*u*q
    z['flux_snr']=z.lost_rate/z.flux_err
    # With the fixed stellar component at AL=0, centroid is (1-u)*z0
    # out of event and (1-u)*z0/(1-u*q) in event.
    z['shift_mas']=z.sep_al_mas*(1-u)*u*q/(1-u*q)
    z['al_snr']=abs(z.shift_mas)/z.al_err
    z['necessary_star_rate_5sigma']=5*z.flux_err/q.where(q>0)
    return z[['star','number_mp','transit','af','gate','E','overlap_s','sep_al_mas',
              'fraction_star','lost_rate','drop_ppm','flux_err','flux_snr',
              'shift_mas','al_err','al_snr','necessary_star_rate_5sigma']]

def run(root=Path('results')):
    z=scale(pd.read_csv(root/'contact.csv'),pd.read_csv(root/'external.csv'))
    z.to_csv(root/'signal_scale.csv',index=False)
    print(z[z.overlap_s>0].to_string(index=False))
    for n,g in z[z.overlap_s>0].groupby('number_mp'):
        print(n,'independent-CCD quadrature S/N, flux and AL separate',
              np.linalg.norm(g.flux_snr),np.linalg.norm(g.al_snr))
if __name__=='__main__':run()
