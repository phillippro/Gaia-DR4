"""Check every saved full posterior against the local review tables and orbital identities.
Use only the exported arrays, with no call to the fitting libraries.
"""
from pathlib import Path
import csv
import hashlib
import json

import numpy as np

WORK=Path(__file__).resolve().parents[1]/'work'
PAPER=WORK/'paper'
LEVELS=[.025,.16,.5,.84,.975]
SUFFIX=['p025','p16','median','p84','p975']
GM=39.476926408897626   # au^3 yr^-2 for one solar mass
MJ=1047.5655146604772
SPEED=149597870700./(365.25*86400.)


def checksum(path):
    h=hashlib.sha256()
    with path.open('rb') as stream:
        for b in iter(lambda:stream.read(1024*1024),b''):
            h.update(b)
    return h.hexdigest()


def table(name):
    with (PAPER/'tables'/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def verify(name,rows):
    folder=WORK/'inference/samples'/name
    full=folder/'full_posterior.npz'
    item=json.loads((folder/'summary.json').read_text())
    info=item['sampling']
    assert info['full'] and info['name']==name
    assert checksum(folder/'summary.json')==(folder/'complete').read_text().strip()
    assert set(rows)==set(item['diagnostics'])
    shape=(info['n'],info['keep'])
    phys={}
    fields='P_b P_C Tp_b star m_C m_b a_C a_b K_b K_C e_b e_C i_b i_C node_b node_C mutual rho_AU v_sky_t'.split()
    error=0.
    with np.load(full,allow_pickle=False) as z,np.load(folder/'joint_draws.npz',allow_pickle=False) as thin:
        assert set(z.files)==set(rows)|{'node_b_360','chain','step'}
        assert set(thin.files)==set(z.files)-{'step','chain','logposterior'}
        assert np.array_equal(z['chain'],np.broadcast_to(np.arange(shape[0])[:,None],shape))
        assert np.array_equal(z['step'],np.broadcast_to(np.arange(shape[1])+info['burn'],shape))
        for key,r in rows.items():
            v=z[key]
            assert v.shape==shape and np.isfinite(v).all()
            if key in fields: phys[key]=v
            q=np.quantile(v,LEVELS)
            reported=np.asarray([float(r[k]) for k in SUFFIX])
            error=max(error,float(np.max(abs(q-reported))))
            np.testing.assert_allclose(q,reported,rtol=0.,atol=1.e-10)
            if key in thin:
                np.testing.assert_array_equal(v[:,::20].ravel(),thin[key])
        np.testing.assert_allclose(z['node_b_360'],phys['node_b']%360.,rtol=0.,atol=1.e-12)
    # Independent checks from the saved physical parameters. The projected
    # area rate uses increasing PA from north toward east.
    diffs={}
    def compare(test,x,y,tol):
        diffs[test]=float(np.max(abs(x-y)))
        assert diffs[test]<tol,(name,test,diffs[test],tol)
    d=phys
    star=d['star']
    b=d['m_b']/MJ
    c=d['m_C']/MJ
    for label,comp,total,period in [('b',b,star+b,d['P_b']/365.25),('C',c,star+b+c,d['P_C'])]:
        n=2*np.pi/period
        axis=d['a_'+label]
        inc=np.radians(d['i_'+label])
        e=d['e_'+label]
        compare('kepler_'+label+'_solar',n*n*axis**3/GM,total,1.e-10)
        k=SPEED*axis*n*comp/total*np.sin(inc)/np.sqrt(1-e**2)
        compare('K_'+label+'_mps',k,d['K_'+label],1.e-7)
    compare('projected_area_au2_per_year',d['rho_AU']*d['v_sky_t'],
            np.sqrt(GM*(star+b+c)*d['a_C']*(1-d['e_C']**2))*np.cos(np.radians(d['i_C'])),1.e-9)
    def poles(label):
        i=np.radians(d['i_'+label])
        o=np.radians(d['node_'+label])
        return np.sin(i)*np.sin(o),-np.sin(i)*np.cos(o),np.cos(i)
    cos_tilt=sum(x*y for x,y in zip(poles('b'),poles('C')))
    compare('pole_dot',cos_tilt,np.cos(np.radians(d['mutual'])),1.e-12)
    assert np.mean(d['mutual']>90.)==item['probabilities']['retrograde']
    timing,=[r for r in table('passage') if r['fit']==name]
    compare('periastron_days',np.quantile(d['Tp_b']+20*d['P_b'],LEVELS),
            np.array([float(timing['BJD_TDB_'+s]) for s in SUFFIX]),1.e-8)
    summary=dict(fit=name,shape=shape,retained=shape[0]*shape[1],fields=len(rows),
                 max_abs_difference_quantile=error,max_abs_difference_identities=diffs,sha256=checksum(full))
    print(summary,flush=True)
    return summary


def run():
    summaries=[]
    data=table('posterior')
    for r in table('chains'):
        name=r['case']
        cfg=json.loads((WORK/'inference/samples'/name/'config.json').read_text())
        if cfg['full']:
            summaries.append(verify(name,{q['parameter']:q for q in data if q['case']==name}))
    assert set(k['fit'] for k in summaries)=={'extended','public','public_esa','extended_gp'}
    print('Validated full posteriors',len(summaries),'states',sum(s['retained'] for s in summaries))
    (PAPER/'draw_verification.json').write_text(json.dumps(summaries,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    run()
