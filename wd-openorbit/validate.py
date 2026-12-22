"""Offline integrity and scientific checks for this release. Run without -O."""
from pathlib import Path
import argparse,json,numpy as np,pandas as pd

def validate(root):
    def read(f):
        t=pd.read_csv(root/f)
        assert t.source_id.dtype==np.int64
        return t
    summary=json.loads((root/'selection.json').read_text())
    files=pd.read_csv(root/'input_hashes.csv')
    oo=files[files.file.str.startswith('part')]
    assert len(oo)==311 and oo.n.sum()==4141690==summary['n']
    assert files.sha256.str.fullmatch('[a-f0-9]{64}').all() and files.file.is_unique
    assert files.n.sum()-oo.n.sum()==sum(summary['nss'].values())
    w=read('wd_parent.csv')
    assert w.source_id.is_unique and len(w)==455 and w.keep_MG_raw.all() and w.keep_MG.all()
    assert (w.flag_bits==0).all() and w.nss.value_counts().to_dict()==summary['nss_MG']==dict(primary=373,alt_poor=36,acc_only=3,no_astrometry=43)
    assert np.allclose(w.mass_function_msun,(w.semi_major_axis/w.parallax_corrected_mas)**3*(365.25/w.period)**2,rtol=1e-4)
    v=read('wd_missing.csv')
    assert set(v.source_id)==set(w[w.nss=='no_astrometry'].source_id)
    assert (v.phot_g_mean_mag>=18).sum()==37 and (w.phot_g_mean_mag>=18).sum()==242
    assert (v[v.phot_g_mean_mag<18].period<160).sum()==5
    a=read('acceleration_audit.csv')
    assert len(a)==171 and a.source_id.is_unique and set(a.solution_type)=={'JerkColour'}
    assert (a.ruwe<1.4).sum()==158 and a.significance.between(5,6).sum()==57 and (a.significance>5).all()
    assert (a.absolute_g_mag>13).sum()==18 and a[a.absolute_g_mag>13].distance_pc.max()<100
    assert len(a[a.distance_pc.between(30,75)])==28
    assert ((a.parallax/a.parallax_error)>20).all() and (a.gof<25).all()
    assert (a.phot_g_mean_mag>=18).sum()==4
    z=read('acceleration_no_orbit.csv')
    assert len(z)==153 and z.high_quality_cmd_wd.sum()==152
    assert set(z.source_id)==set(a[~a.ast_orbit & ~a.has_oo].source_id)
    assert a.ast_orbit.sum()==13 and len(a[~a.ast_orbit & a.has_oo])==5
    assert len(a[~a.ast_orbit & a.has_oo & (a.oo_flag==0)])==3
    assert set(w.source_id)&set(a.source_id)==set(w[w.solutions.fillna('').str.contains('acc:')].source_id)
    assert len(set(w.source_id)&set(a.source_id))==9
    s=read('screen.csv')
    assert len(s)==46 and set(s.source_id)==set(w[w.nss.isin(['no_astrometry','acc_only'])].source_id)
    assert s['Mj_M1_0.15'].min()>13 and (s.double_score<9).sum()==45
    assert (s['Mj_M1_0.60']<80).sum()==2 and (s['Mj_M1_0.65']<80).sum()==1
    d=s[s.dark_Mj<80]
    assert len(d)==4 and (d.double_score<1).all() and set(d.source_id)==set(read('followup.csv').source_id)
    q=read('refits.csv')
    e=read('epochs.csv.gz')
    h=read('epochs_log.csv')
    assert len(h)==len(q)==12 and q.success.all() and h.raw.sum()==1059 and h.accepted.sum()==len(e)==942
    assert e.transit_id.dtype==np.int64 and not e.duplicated(['source_id','transit_id']).any() and (e.sigma>0).all()
    assert e.groupby('source_id').size().to_dict()==dict(zip(h.source_id,h.accepted))==dict(zip(q.source_id,q.n))
    assert (h.accepted!=h.oo_n).sum()==1
    p=read('predictions.csv.gz')
    assert e[['source_id','transit_id']].equals(p[['source_id','transit_id']])
    assert all(np.all(np.diff(u.t_ast_yr)>=0) for _,u in e.groupby('source_id'))
    assert np.allclose((((p.ast_obs-p.blind_al)/p.sigma)**2).groupby(p.source_id).sum(),q.set_index('source_id').sort_index().chi2)
    assert set(d.source_id)==set(q.source_id[:4]) and q.dP_pct[:4].abs().max()<.01
    print('PASS: 455 WD orbits, 43 + 3 screened, 171 accelerations, 153 without orbit, 12 refits, 942 transits')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path('data'))
    validate(**vars(p.parse_args()))

