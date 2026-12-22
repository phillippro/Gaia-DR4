"""Recheck row identity, FLAME posterior summaries and physical limiting cases."""
from pathlib import Path
import csv,json
import numpy as np
from collections import Counter
from hosts import *
from fetch import collect,snapshot
def audit(field):
    selection=readrows(field/'selection.csv')
    ids=[r['source_id'] for r in selection]
    ap,done=collect()
    assert len(ids)==len(set(ids)) and set(ids)==done,(len(ids),len(done),len(set(ids)-done))
    # Check unique IDs and re-issued queries for consistent AP values.
    seen={}
    for p in sorted((D/'tap').glob('*.csv')):
        query=p.with_suffix('.adql').read_text().strip()
        requested=query.split(' IN (')[-1].split(')')[0].split(',')
        assert len(requested)==len(set(requested))
        rows=readrows(p)
        assert len(rows)==len({r['source_id'] for r in rows}) and not set(r['source_id'] for r in rows)-set(requested)
        for r in rows:
            sid=r['source_id'];assert sid not in seen or seen[sid]==r
            seen[sid]=r
    snapshot(ids)
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        rows=report(field, Path(tmp)/'tap_check.csv')
    locked=readrows(D/'hosts.csv')
    from from_mirror import cached
    reference=cached()
    assert len(locked)==len(reference)==len(rows)
    for t,u in zip(locked,rows):
        sid=t['source_id']
        assert sid==u['source_id']
        for k in ('G','g_bin','region','tap_status','valid','method','usable','distance_source'):
            assert str(t[k])==str(u[k]),(sid,k)
        for k in ('m1_msun','distance_pc','parallax_mas','M_G','m16_msun','m84_msun'):
            a,b=np.float32(t[k]),np.float32(u[k])
            assert a==b or (np.isnan(a) and np.isnan(b)),(sid,k)
        if sid in ap:
            for k,x in ap[sid].items():
                y=reference[sid][k]
                assert x==y or (k not in ('source_id','flags_flame') and np.float32(x)==np.float32(y)),(sid,k,x,y)
            assert reference[sid]['tap_status']=='ap_xp'
        else:assert reference[sid]['tap_status']=='no_ap_xp'
    assert len(rows)==len(selection)
    assert all(r['tap_status'] in ('no_ap_xp','ap_xp') for r in rows)
    assert [r['source_id'] for r in rows]==ids
    for r in rows:
        if r['method']=='FLAME':
            assert float(ap[r['source_id']]['mass_flame'])==r['m1_msun']
        if r['valid']:
            assert r['method'] in ('FLAME','dwarf_G')
            assert np.isfinite(r['m1_msun']) and r['m1_msun']>0. and r['parallax_mas']>0.
            assert abs(r['distance_pc']*r['parallax_mas']/1e3-1)<1e-12
    assert np.isclose(abs_G(1.0),4.635)
    assert np.isclose(flux_ratio(1.0,4.635),1.)
    assert np.isclose(flux_ratio(0.01,4.635),0.)
    assert np.isnan(abs_G(3.))
    assert np.all(np.diff(abs_G(np.geomspace(.078,2.75,1000)))<=0)
    assert np.isclose(a_photocentre(1.,1.,365.25,1.,1.),0.)
    assert np.isclose(a_photocentre(1.,1.,365.25,1.,0.),.6299605249474366)
    r0=estimate(dict(parallax=1.,parallax_error=.05,tentative_parallax_bias=-.02,phot_g_mean_mag=14.635,bp_rp=.823,ag=0.,ebpminrp=0.,logg=4.45))
    assert r0['method']=='dwarf_G' and np.isclose(r0['parallax_mas'],1.02)
    def stat(ss):
        good=[r for r in ss if r['valid']]
        return dict(total=len(ss),ap_xp=sum(r['tap_status']=='ap_xp' for r in ss),valid=len(good),
            valid_flame=sum(r['method']=='FLAME' for r in good),valid_proxy=sum(r['method']=='dwarf_G' for r in good),
            quality_counts=dict(Counter(r['mass_quality'] for r in good)),strict=sum(r['preferred'] for r in good),
            good_astrom_phot=sum(r['survey_quality_ok'] for r in good),
            distances=dict(Counter(r['distance_source'] for r in good)),ag_known=sum(r['ag_available'] for r in good),
            median_distance_pc=float(np.median([r['distance_pc'] for r in good])),median_mass_msun=float(np.median([r['m1_msun'] for r in good])),
            median_flame_rel_halfwidth=float(np.nanmedian([r['flame_rel_halfwidth'] for r in good])))
    ans=dict(all=stat(rows),eligible=stat([r for r in rows if r['usable']]),
             eligible_by_G={s:stat([r for r in rows if r['usable'] and r['g_bin']==b]) for b,s in enumerate(['lt12','12to14','14to15','15to16'])})
    (D/'availability.json').write_text(json.dumps(ans,indent=2,allow_nan=False)+'\n')
    print(ans['eligible'])
if __name__=='__main__':
    import sys
    audit(Path(sys.argv[1]))
