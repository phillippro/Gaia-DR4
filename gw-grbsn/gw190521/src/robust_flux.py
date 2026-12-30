"""Translate shared-exposure sensitivity tests to the same thermal benchmark.

The stress combinations are descriptive. Post-discovery pointwise contrasts
and repeated extractions of the same frames are not independent measurements.
"""
from thermal import *

def run():
    cs=rows('contrasts.csv',RES)
    prim=cs[0]
    rapid=next(v for v in cs if v['case']=='rapid' and v['band']=='r')
    baseline=float(prim['sigma'])
    sr=float(rapid['sigma'])
    out=[]
    def add(name,delta,sigma=None):
        for k in [0,2] if sigma is not None else [0]:
            f=float(delta)-k*float(sigma or 0.)
            assert f>0.
            a=maxF(1.e48)
            out.append(dict(test=name,observed_ujy=delta,assumed_error_ujy=sigma,
                   subtract_errors=k,flux_used_ujy=f,min_Liso=minL(f),max_1e48=a,
                   max_fraction=a/f,min_boost=f/a,min_mass_kpc=product(f,1.e48),
                   min_speed_23p9=vmin(f,1.e48,23.9)))
    for i,v in enumerate(r for r in cs if r['band']=='r'):
        name=v['case']+'_'+v['window']+'_'+v['baseline']+'_'+v['fields']
        add(name,v['delta'],v['sigma'])
    for v in rows('apertures.csv',RES):add('aperture_'+v['radius_pix']+'px',v['delta'])
    for v in rows('field_check.csv',RES):add('field_'+v['selection']+'_'+v['mode'],v['target'])
    for v in rows('comparison.csv',RES):
        if v['band']!='r':continue
        extra=float(v['conservative_error'])**2-baseline**2
        add('star_'+v['assumption'],v['corrected'],v['conservative_error'])
        add('star_'+v['assumption']+'_rapid',v['corrected'],np.sqrt(sr**2+extra))
    for v in rows('omit_peak.csv',RES):
        if v['band']=='r':add('omitted_'+v['removed'],v['reduction'],v['error'])
    write('robust_flux.csv',out)
    print('most severe illustrative stress',min(out,key=lambda r:r['flux_used_ujy']))
    print('cases',len(out),'L central',out[0]['min_Liso'])
if __name__=='__main__':run()
