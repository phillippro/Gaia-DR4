"""Combine sector, nuisance, and omission tests on the SPOC light curves.
Powers are descriptive and are not false-alarm probabilities.
"""
from robust_summary import *
import numpy as np
from wide_profile_view import unique
def main():
    raw=read('results/tess_stars_visits.csv')
    trials=stack('extended/photometry/trial_*csv')
    peaks=stack('extended/photometry/peak_*csv')
    assert len(trials)==2024 and len(peaks)==600 and len(raw)==18
    assert max(floats(trials,'check'))<1.e-6
    obs=group(raw,'key')
    assert sum(floats(raw,'n3h'))==3254
    g='key series columns'
    for r in trials+peaks:
        assert (0<=float(r['power'])<=1 and 0<=float(r['min_response'])<=float(r['transfer'])<=1.)
    full=unique([x for x in trials if x['set']=='all'],g+' P')
    top=unique([x for x in peaks if x['order']=='1'],g+' set')
    out=[]
    for k,rows in sorted(group(trials,g+' P').items()):
        c,k0,scheme,p=k;f=full[k];u=obs[c,]
        lead=top[k[:3]+('all',)]
        d={**f,'top_P':lead['P'],'top_power':lead['power'],'top_response':lead['transfer']}
        assert int(f['n'])==sum(floats(u,'n3h'))
        for subset in ['season','omit']:
            q=[x for x in rows if x['set'].startswith(subset)]
            if subset=='omit':assert len(q)==len(u)
            d[subset+'_N']=len(q)
            for a in q:
                a['phase_change']=abs((float(a['phase'])-float(f['phase'])+.5)%1.-.5)
                a['vector_change']=abs(float(a['K'])*np.exp(2j*np.pi*float(a['phase']))-float(f['K'])*np.exp(2j*np.pi*float(f['phase'])))
            t={}
            join(t,q,'K power phase_change vector_change transfer')
            d.update({subset+'_'+l:num for l,num in t.items()})
        out.append(d)
    info=[]
    for (k,),h in obs.items():
        s=dict(key=k,visits=len(h),n=int(sum(floats(h,'n_good'))),bins=int(sum(floats(h,'n3h'))),
             sectors=' '.join(t['sector']for t in h),span=max(floats(h,'last'))-min(floats(h,'first')))
        join(s,h,'crowd mad_PDC mad_SAP fraction')
        info.append(s)
    summary('photometry_targets',info)
    summary('photometry_phases',trials)
    summary('photometry_peaks',peaks)
    summary('photometry_summary',out)
    for t in top.values():
        if t['columns']=='point' and t['series']=='pdc':
            print(t['key'],t['sectors'],*(round(float(t[k]),4) for k in ('P','power','transfer')))
if __name__=='__main__':main()
