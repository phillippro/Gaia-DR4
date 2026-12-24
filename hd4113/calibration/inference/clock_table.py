"""Periastron timing from every nonlinear state, including fits that restore
the astrometric linear parameters only on a thinned chain. Site times undo
the barycentric correction. Times assume a Keplerian ephemeris throughout.
"""
import numpy as np
from derived import utc, neff, FITS, read
from manuscript import chain, csvfile

MODELS=['extended','public','public_esa','extended_nightly','extended_gp','extended_rvt6',
        'extended_nohip','extended_nosp','extended_nogravity','extended_old','extended_gate4',
        'extended_fixed60']


def times(name):
    s=chain(name)['sampling']
    blocks=[]
    for j in range(4):
        with np.load(FITS/name/('production%d.npz'%j)) as f:
            a=f['p'][s['burn']:,:,:2]
            assert a.shape==(s['keep'],6,2)
            blocks.append(2451145.+a[:,:,1]+20.*a[:,:,0])
    t=np.hstack(blocks).T
    z=read(name)
    np.testing.assert_allclose(t[:,::20].ravel(),z['Tp_b']+20*z['P_b'],atol=1.e-9,rtol=0.)
    assert t.min()>2461600 and t.max()<2461700
    return t


def run():
    data={name:times(name) for name in MODELS}
    out=[]
    ref=np.median(data['extended'])
    labels=['p025','p16','median','p84','p975']
    matrix=np.stack([np.quantile(t,[.025,.16,.5,.84,.975]) for t in data.values()])
    sites={site:np.asarray(utc(matrix.ravel(),site)).reshape(matrix.shape) for site in ['LCO','Paranal']}
    for i,(name,t) in enumerate(data.items()):
        row={'fit':name,'n':int(t.size),'timing_sd_hr':float(t.std()*24),
             'ess_timing':float(neff(t)),'median_shift_hr':float((matrix[i,2]-ref)*24.)}
        for unit,measure in [('BJD_TDB',matrix),('LCO_UTC',sites['LCO']),('Paranal_UTC',sites['Paranal'])]:
            row.update({unit+'_'+k:v for k,v in zip(labels,measure[i])})
        print(name,row['n'],row['LCO_UTC_median'],round(row['timing_sd_hr'],3),round(row['median_shift_hr'],3),flush=True)
        out.append(row)
    csvfile('passage.csv',out)

if __name__=='__main__':run()
