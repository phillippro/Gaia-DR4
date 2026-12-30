"""Separate ID-matched epoch photometry, preserving time and flag columns."""
from select_list import *
from astropy.io.votable import parse
from astropy.time import Time
import numpy as np
from collections import Counter
def val(x):return '' if np.ma.is_masked(x)else float(x)
def main():
    ids={v[k+'_id']:(v['key'],k.upper())for v in rd(P/'targets.csv')for k in 'ab'}
    rows=[]
    # matched refers to the G-flux subset. The raw astrometric join
    # is independently checked in check_epochs.py, including the visit
    # with zero usable photometric measurements.
    match={(r['source_id'],r['transit_id']):r for r in rd(P/'input/flux.csv')}
    for p in sorted(D.glob('all_PHOTOMETRY_*.votable')):
        for tab in parse(str(p)).iter_tables():
            for r in tab.array:
                j=str(r['source_id']);key,label=ids[j];v=str(r['transit_id'])
                obs=match.get((j,v))
                x=dict(key=key,body=label,source=j,transit=v,file=p.name,matched=int(obs is not None),
                       acq=int(r['transit_acq_flags']),proc=int(r['transit_proc_flags']),n=int(r['g_n_obs']))
                for f in ('g','bp','rp'):
                    for k in ['obs_time','flux','flux_error','mag']:
                        t=f+'_'+k;x[t]=val(r[t])
                        if obs is not None and t in obs and obs[t]:assert x[t]==float(obs[t])
                rows.append(x)
    assert len(rows)==len(set((v['source'],v['transit'])for v in rows))
    print(len(rows),len(match),sum(r['matched']for r in rows),len(set(r['source']for r in rows)))
    assert sum(r['matched']for r in rows)==len(match)
    for f in ('g','bp','rp'):
        used=[r for r in rows if r[f+'_obs_time']!='']
        t=np.array([r[f+'_obs_time']for r in used])
        T=Time(t+2455197.5,format='jd',scale='tcb').tdb.jd
        for u,b in zip(used,T):u[f+'_bjd']=b
    save(P/'input/epoch_flux.csv',rows,list(dict.fromkeys(k for v in rows for k in v)))
    print(Counter((x['body'],x['acq'],x['proc'])for x in rows if x['key']=='w34'))
if __name__=='__main__':main()
