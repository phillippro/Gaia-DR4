"""Propagate representative direct fits to the same prospective VLTI dates."""
import csv
import numpy as np
from predictions import en,pa,rho,read,q,table,PAPER
from manuscript import chain

OBS=PAPER/'observing'
MODELS=['extended','public','public_esa','extended_nohip','extended_gp','extended_rvt6',
        'extended_nightly','extended_gate4','extended_gravity_wide_own','extended_field',
        'extended_fixed60','extended_periodout_22','extended_thin_91107_own',
        'extended_thin_91115_own','extended_thin_91126_own','extended_nosp',
        'extended_nogravity','extended_old']


def run():
    rows=[]
    dates=list(csv.DictReader((OBS/'gravity.csv').open()))
    t=np.array([float(x['BJD_TDB']) for x in dates])
    med={}
    for k in MODELS:
        chain(k)
        d=read(k)
        sky=en(d,t)
        positions=np.median(sky,axis=0)
        med[k]=positions
        for j,r in enumerate(dates):
            row=dict(fit=k,utc=r['example_UTC'],bjd_tdb=t[j],draws=len(sky))
            for field,v in [('east_mas',sky[:,j,0]),('north_mas',sky[:,j,1]),
                            ('separation_mas',rho(sky[:,j])),('pa_deg',pa(sky[:,j]))]:
                row.update({field+'_'+p:float(a) for p,a in zip(['p025','p16','median','p84','p975'],q(v))})
            row['median_delta_ref_mas']=float(np.linalg.norm(positions[j]-med['extended'][j]))
            if k=='extended':
                np.testing.assert_allclose(positions[j],[float(r[h+'_mas_median']) for h in ['east','north']],rtol=0,atol=1.e-5)
            rows.append(row)
    for i,r in enumerate(rows):
        j=i%len(t)
        r['median_delta_old_mas']=float(np.linalg.norm(med[r['fit']][j]-med['extended_old'][j]))
        if j==1:
            print(r['fit'],*[round(r[h],4) for h in ['east_mas_median','north_mas_median','median_delta_ref_mas','median_delta_old_mas']],flush=True)
    table(OBS/'orbit_predictions.csv',rows)

if __name__=='__main__':run()
