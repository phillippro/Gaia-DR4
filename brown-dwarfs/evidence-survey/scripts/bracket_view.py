"""Night-level visit, reference and registration checks.

The literature is consulted only after map formation. A peak is not a
prediction. A shared reference can correlate adjacent brackets. None of
the alternate reductions is an extra date.
"""
from robust_summary import *
import numpy as np
import math
def dist(r,s,x='E',y='N',X=None,Y=None):
    return math.hypot(float(r[x])-float(s[X or x]),float(r[y])-float(s[Y or y]))
def audit():
    b=stack('gravity/astrometry/bracket_*csv')
    q=stack('gravity/astrometry/subs_*csv')
    quality={r['night']:r for r in stack('gravity/astrometry/quality_*csv')}
    fields=group(stack('gravity/astrometry/tile_*csv'),'hd night case')
    g=group(q,'hd night case')
    cleanq=[]
    for entry in q:
        if not entry.get('method'):continue
        assert float(entry['quad'])<5.e-5 and float(entry['quad_l1'])<=.005
        cleanq.append(entry)
    more=[]
    for r in b:
        k=tuple(r[z] for z in ['hd','night','case'])
        parts=g[k]
        assert len(parts)==int(r['ngroups'])
        ids=[i for p in parts for i in p['files'].split()]
        assert len(ids)==len(set(ids))
        p=np.array([float(a['p_bad']) for a in parts])
        assert abs(p.sum()-float(r['sum_bad']))<1.e-7
        xi=np.array([[float(a[c]) for c in ['E','N']] for a in parts])
        delta=np.linalg.norm(xi[:,None]-xi,axis=2)
        ref=quality.get(r['night'],{})
        d=dict(r,nfiles=len(ids),p_max=max(p),p_min=min(p),spread=np.max(delta),
               max_quad=max(floats(parts,'quad')),max_l1=max(floats(parts,'quad_l1')),
               peak_error=max(floats(parts,'peak_err'),default=np.nan),
               max_grid=max(floats(parts,'errmax')),max_drop=max(floats(parts,'drop_distance'),default=np.nan))
        if ref:
            assert ref['hd']==r['hd'] and int(ref['n_files'])==len(ids)
            d.update(shift=dist(r,ref,X='east',Y='north'),**{c:ref.get(c,'') for c in
               'mjd formal_E formal_N delta_pub earlylate omit_file omit_baseline parity ref_delta bootstrap_dit bootstrap_file'.split()})
            if ref.get('pub_E') and ref.get('pub_N'):d.update(pub=dist(r,ref,X='pub_E',Y='pub_N'))
        if k in fields:
            f,=fields[k]
            d.update(field_ln=f['field_ln'],last_p99=f['p99'],last_max=f['worst'])
            def val(a):
                u=fields.get((k[0],k[1],a))
                return u[0] if u else None
            f0=val('adapt') or val('fine') or val('main')
            if f0:d.update(common=f0['case'],ln_vs_common=float(f['field_ln'])-float(f0['field_ln']))
        more.append(d)
    out=[]
    for k,s in sorted(group(more,'hd night').items()):
        d={a['case']:a for a in s}
        assert len(d)==len(s)
        if 'brackets' not in d:continue
        r=d['brackets'].copy()
        for v in ('careful','close','files','refined'):
            if not v in d:continue
            a=d[v]
            r.update({v+'_peak':dist(r,a),v+'_centroid':dist(r,a,'meanE','meanN'),
                      v+'_sumbad':float(a['sum_bad']),v+'_pge2':float(a['pge2'])})
            if v=='refined':
                r.update(finer_log=abs(float(a['field_ln'])-float(r['field_ln'])),
                       finer_peak_error=a['peak_error'],finer_grid_error=a['max_grid'])
        out.append(r)
    summary('bracket_groups',cleanq)
    summary('bracket_variants',more)
    summary('bracket_visits',out)
def delay():
    t=stack('gravity/astrometry/delay206_*csv')
    assert max(floats(t,'direct_error'))<.1
    assert max(floats(t,'phase_error'))<1.e-6
    assert max(floats(t,'injection_error'))<1.e-6
    main=[]
    for (i,),a in sorted(group(t,'id').items()):
        ref,=[r for r in a if r['test']=='all' and r['rank']=='1']
        out=ref.copy()
        for k in ['only','drop','omit']:
            subset=[r for r in a if r['test'].startswith(k) and r['rank']=='1']
            if not subset:continue
            out[k+'_median']=median([dist(r,ref,'east','north') for r in subset])
            out[k+'_max']=max([dist(r,ref,'east','north') for r in subset])
            out[k+'_pub_min']=min(floats(subset,'distance'))
        main.append(out)
    summary('hd206893_delay',main)
    summary('hd206893_delay_tests',t)
def archival():
    out=[]
    for n in ('58681','58708'):
        d='gravity/pi/legacy_'+n+'/'
        checks=read(d+'integration_checks.csv')
        p=read(d+'productsh206.csv')
        assert len(checks)==len(p)==11 and all(r['night']==n for r in checks)
        assert all(float(r['wave_same'])==1. for r in checks)
        out.append(dict(night=n,files=len(checks),off=sum(r['role']=='off_axis' for r in checks),
                    ndit=sum(int(r['ndit']) for r in checks if r['role']=='off_axis'),
                    checked=sum(int(r['n_archive']) for r in checks),
                    flags=sum(int(r['unlike_flags']) for r in checks),mjd=max(floats(checks,'delta_mjd')),
                    uv=max(floats(checks,'delta_u')+floats(checks,'delta_v')),
                    norm=max(floats(checks,'rel_norm')),phase=max(floats(checks,'phase_rms')),
                    calibrations=len(read(d+'verified_generated.csv'))))
    summary('hd206893_legacy',out)
if __name__=='__main__':audit();delay();archival()
