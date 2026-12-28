"""Data readers and projection geometry, all displayed angles in degrees."""
from pathlib import Path
from collections import defaultdict
import csv, math
import numpy as np
E=Path('../epoch_study/results')
C=Path('../results')
R=Path('results')
RAW=Path('raw')
def read(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def by(p,key='host'):
    rows=read(p);a={r[key]:r for r in rows}
    assert len(a)==len(rows)
    return a
def write(p,rows):
    rows=list(rows)
    with open(R/p,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def col(rows,k):return np.array([float(r[k]) for r in rows])
def fold(i):return 90.-np.abs(90.-np.array(i))
def amin(a,b):return np.abs(fold(a)-fold(b))
def wrap(a):return (np.asarray(a)+180.)%360.-180.
def actual(i,o,delta):
    a,b,c=map(np.deg2rad,(i,o,delta))
    return np.rad2deg(np.arccos(np.clip(np.cos(a)*np.cos(b)+np.sin(a)*np.sin(b)*np.cos(c),-1,1)))
def half(z,lo,med,hi):
    # Piecewise Gaussian quantile model. lo and hi are reported minus/plus distances.
    return med+z*np.where(z>0,hi,lo)
def meta():
    hosts=by(E/'gaia_hosts.csv');sel=by(E/'selection.csv')
    incl=by(RAW/'transit.csv','pl_name')
    measurements=defaultdict(list)
    for a in read(C/'angle_measurements.csv'):measurements[a['host']].append(a)
    def fetch(h):
        a=hosts[h];p=incl[a['planet']]
        assert p['hostname']==h and float(p['pl_orbper'])==float(a['period_d'])
        assert p['pl_orbincllim'] in ('','0') and p['pl_orbincl']
        l=float(a['lambda_deg'])
        candidates=[z for z in measurements[h] if z['catalogue']==a['angle_source'] and z['reference']==a['angle_ref'] and z['lambda_deg'] and np.isclose(wrap(float(z['lambda_deg'])),l)]
        assert len(candidates)==1,(h,candidates)
        t=candidates[0]
        il=float(p['pl_orbincl']);xp=abs(float(t['plus_lambda']));xm=abs(float(t['minus_lambda']))
        assert abs((xp+xm)/2-float(a['err_deg']))<1.e-6
        return dict(host=h,source_id=a['source_id'],inner=a['planet'],lambda_deg=l,abs_lambda=abs(l),
            lambda_lo=xm,lambda_hi=xp,angle_reference=a['angle_ref'],in_i=il,
            in_lo=abs(float(p['pl_orbinclerr2'] or 0)),in_hi=abs(float(p['pl_orbinclerr1'] or 0)),
            was_primary=int(sel[h]['use']),in_mass_mj=float(a['mass_in_mj']),in_period_d=float(a['period_d']),G=float(a['G']),
            teff=float(a['teff']),a_Rstar=float(a['a_Rstar']),stars=int(a['Nstar']))
    return fetch
def build_joint():
    fetch=meta()
    out=[]
    for f in read(C/'published_joint_fits.csv'):
        if not int(f['obliquity_in_screen']):continue
        r=fetch(f['host']);m=float(f['M_Mj']);s=float(f['i_deg']);d=float(f['min_tilt_deg'])
        r.update(outer=f['outer'],outer_mass_mj=m,mass_lo=float(f['M_Mj_minus']),mass_hi=float(f['M_Mj_plus']),
              planetary=int(m<13),benchmark=int(r['host'] in ('HAT-P-11','HD 39091')),out_period_d=float(f['P_d']),
              out_i=s,out_lo=float(f['i_deg_minus']),out_hi=float(f['i_deg_plus']),
              tilt_min=d,tilt_lo=float(f['min_tilt_deg_minus']),tilt_hi=float(f['min_tilt_deg_plus']),
              tilt_from_point_i=amin(r['in_i'],s),tilt_edge_on_inner=abs(90-s),
              tide_proxy='weak' if r['teff']>=6250 or r['a_Rstar']>=11 or r['in_mass_mj']<.3 else 'stronger',
              orbit_reference=f['reference'])
        assert r['in_hi'] and r['in_lo'] and r['outer']!=r['inner'] and r['out_period_d']>5*r['in_period_d']
        out.append(r)
    assert len(out)==12 and sum(t['planetary'] for t in out)==9
    return out
def build_gaia():
    fetch=meta();out=[]
    for v in read(E/'targets.csv'):
        if not (int(v['nonannual']) and v['lambda_deg']):continue
        r=fetch(v['host']);i=r['in_i'];assert abs(fold(i)-float(v['inner_folded_i']))<1e-6
        il=float(v['folded_i_deg_min']);ih=float(v['folded_i_deg_max'])
        r.update(tilt_min=amin(i,float(v['folded_i_deg'])),tilt_point_outer_i=float(v['folded_i_deg']),
          sampled_i_lo=il,sampled_i_hi=ih,largest_delta_in_profile=max(amin(i,il),amin(i,ih)),
          outer_mass_scale=float(v['dark_Mj']),period_scale=float(v['P_yr']),P_min=float(v['P_yr_min']),P_max=float(v['P_yr_max']),
          reach_25yr=int(v['upper_edge']),beyond_acc=int(v['after_acceleration']),status=v['review'])
        out.append(r)
    assert len(out)==19 and sum(r['was_primary'] for r in out)==16
    return out
if __name__=='__main__':
    write('joint_pairs.csv',build_joint())
    write('gaia_only_profiles.csv',build_gaia())
