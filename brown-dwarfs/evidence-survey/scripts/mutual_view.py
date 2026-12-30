"""Compact the independent CD-35 2722 B dynamics experiments. No count
of numerical optima is interpreted as a probability of a model."""
from robust_summary import *
import numpy as np
S='spectral/profiles/mutual/'
def count(a,key):return sum(int(r[key]) for r in a)
def whole(a):
    t=floats(a,'first_warning_d');m=[x for x in t if x>=0.]
    assert all(int(q['n_rv'])>0 for q in a)
    x=dict(n=len(a),years=a[0]['years'],end=sum(r['outcome']=='end' for r in a),
           ordered=count(a,'ordered'),retained=count(a,'retained'),
           clean=sum(r['approach']=='none' for r in a),deep=sum(r['outcome'].startswith('close') for r in a),
           far=sum(r['outcome']=='far' for r in a),
           warnings=len(m),median_warning_yr=median(m)/365.25 if m else '',
           energy_max=max(floats(a,'energy_drift')),n_complete=len(floats(a,'rms_dv')))
    assert x['end']+x['deep']+x['far']==len(a)
    for key in ['spacing','nbody_chi','rms_dv','max_dv','Kout','Kin','Pout','Pin']:
        v=floats(a,key)
        if v:
            for k,y in zip(['05','50','95'],np.percentile(v,[5,50,95])):x[key+k]=y
    return x
def integrations():
    rows=[]
    for mask in ('grid_grid','CC_','EC_'):
        data=stack(S+mask+'*.csv')
        for (case,),a in group(data,'case').items():
            ids=[int(r['draw']) for r in a]
            assert len(set(ids))==len(ids)
            if len(a)!=int(a[0]['N']):continue
            assert min(ids)==0 and max(ids)==len(a)-1
            rows.append(dict(case=case,retro=a[0]['retro'],**whole(a)))
    summary('cd_mutual',rows)
    arch=[];table=[];fine=[]
    for (tier,),a in group(stack(S+'arch_*.csv'),'tier').items():
        assert len({q['id'] for q in a})==len(a)
        if len(a)!=int(a[0]['ntotal']):continue
        for r in sorted(a,key=lambda q:int(q['id'])):
            i=np.degrees(np.arccos(float(r['cos1'])))
            if tier=='co':
                r.update(plane='prograde' if float(r['tilt'])<1. else 'opposite',inc=round(i))
                arch.append(r)
            else:
                r.update(inc=i,bin=int(min(179.,round(float(r['tilt']),7))//30)*30)
                fine.append(r)
        if tier!='co':
            for (lo,),g in sorted(group(a,'bin').items()):
                table.append(dict(tier=tier,min_tilt=lo,max_tilt=lo+30,**whole(g)))
    assert len(arch)==36
    summary('cd_archived_dynamics',arch)
    summary('cd_archived_nodes',fine)
    summary('cd_archived_angle_bins',table)
    summary('cd_archived_predictions',stack(S+'curve_co_*.csv'))
def fits():
    rows=[];checks=[]
    for key in ('pilot','bounds','phase','starts'):
        models=stack(S+'fits/fit_'+key+'_*.csv')
        passed=stack(S+'fits/screen_'+key+'_*.csv')
        for (tag,m),a in sorted(group(models,'tag model').items()):
            good=[r for r in a if int(r['accurate'])]
            if not good:continue
            b=[r for r in passed if r['tag']==tag and r['model']==m]
            if not b and not tag.startswith('kep_'):continue
            if b:
                assert max(int(q['tested']) for q in b)==len(b)
                assert all(float(q['velocity_check'] or 0.)<.005 for q in b)
                checks.extend(dict(key=key,**r) for r in b)
            v=dict(key=key,tag=tag,model=m,returned=len(a),accurate=len(good),tested=len(b),
                   ordered_both=sum(r['retain_both']=='1' for r in b),
                   clean=sum(r['retain_both']=='1' and r['clean']=='1' for r in b))
            for flag,y in [('any',good),('both',[q for q in b if q['retain_both']=='1']),
                  ('quiet',[q for q in b if q['clean']=='1' and q['retain_both']=='1']),
                  ('same_alias',[q for q in b if q['retain_both']=='1' and abs(float(q['Pin'])-87.35)<5.])]:
                if not y:continue
                w=min(y,key=lambda q:float(q['chi']))
                for k in 'chi nvar Pout Pin eout ein Kout Kin trial m_out m_in spacing boundary forward_approach reverse_approach velocity_check'.split():
                    if k in w:v[flag+'_'+k]=w[k]
            rows.append(v)
    summary('cd_refit_dynamics',rows);summary('cd_refit_checks',checks)
if __name__=='__main__':integrations();fits()
