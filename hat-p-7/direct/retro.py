"""Audit the exploratory, all-mass GR tolerance study on the selected draw."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from analyse import load, read_table, save, initial, RESULTS, LOSS, TIMES

TRIALS={'retro9':(1.e-9,range(124,126)), 'retro10':(1.e-10,range(120,128)),
        'retro11':(1.e-11,range(124,126)), 'retro12':(1.e-12,range(124,126))}


def trial_rows(records,g,ids,eps):
    """Check identities, forces, event times, last state and original GR convention."""
    fixed=initial().set_index('j')
    assert set(records.group)=={g}
    assert not records.duplicated(['j','snapshot']).any()
    ids=sorted(ids)
    x=records.loc[records.snapshot=='latest'].sort_values('j')
    assert x.j.to_list()==ids
    assert set(records.j)==set(ids)
    assert (records.eps==eps).all() and (records.gr==1).all() and (records.Qp==1.e4).all()
    assert (records.id==65).all() and (records.source==fixed.loc[124,'source']).all()
    assert (records.B==records.j%2).all() and (records.phase==records.j//2%4).all()
    assert np.allclose(records.qc0,fixed.loc[124,'qc0'],rtol=1.e-13)
    assert np.isfinite(records.select_dtypes('number').values).all()
    assert (records.ias_warnings==0).all()
    assert set(x.state)<=LOSS|{'active','stellar_encounter'}
    for row in x.itertuples():
        v=records[records.j==row.j]
        assert row.yr==v.yr.max()
        assert (v.snapshot=='first').sum()==(row.t_HJ>=0)
        assert (v.snapshot=='terminal').sum()==(row.state!='active')
        assert row.reason in ('age','terminal','post_capture','budget')
        for field in TIMES:
            t=getattr(row,'t_'+field)
            assert np.all(v['t_'+field].values==np.where(v.yr>=t,t,-1.))
        if row.reason=='age':
            assert row.yr==2e6
        if row.reason=='post_capture':
            assert row.t_HJ>=0 and 10000<=row.yr-row.t_HJ<10000.002
        if row.t_HJ>=0:
            first=v[v.snapshot=='first'].iloc[0]
            assert np.isclose(row.t_HJ,first.yr) and 0<first.a<.1 and 0<=first.e<.1
            assert int(first.psi>90)==row.retro_first
            assert first.dmin>=first.rdis
    return x


def study(folder=RESULTS):
    records=load('full',folder)
    original=trial_rows(records[records.j.between(120,127)],'full',range(120,128),1.e-8)
    rows=[original]
    for g,(eps,ids) in TRIALS.items():
        v=read_table(folder/f'{g}_snapshots.tsv.gz')
        rows.append(trial_rows(v,g,ids,eps))
    cases=pd.concat(rows).sort_values(['phase','B','eps'],ascending=[True,True,False]).copy()
    # Each tolerance refers to the same initial Cartesian state. There is no
    # population estimate for these selected repeats.
    cases['elapsed_after_first']=np.where(cases.t_HJ>=0,cases.yr-cases.t_HJ,np.nan)
    cases['retrograde_capture']=np.where(cases.t_HJ>=0,(cases.psi_first>90).astype(int),
        np.where((cases.yr>=2.e6)|cases.state.isin(LOSS),0,np.nan))
    cases['ordered']=np.where((cases.t_e90>=0)&(cases.t_c10>=0), (cases.t_c10<cases.t_e90).astype(int),np.nan)
    keep=['group','j','id','phase','B','source','eps','gr','qc0','t_c10','t_e40','t_e90','ordered',
          't_flip','t_q03','t_compact','t_HJ','a_first','e_first','psi_first','retrograde_capture',
          'yr','state','reason','a','e','psi','dmin','rdis','min_d_over_dis','elapsed_after_first',
          'current_HJ_yr','longest_HJ_yr','in_HJ','ias_warnings','steps','cpu_s']
    assert len(cases)==22 and (cases.j==125).sum()==5
    save(cases[keep],folder/'draw65.tsv')
    print(cases.loc[cases.j==125,['group','eps','t_c10','t_e90','t_HJ','psi_first','yr',
                                'state','reason']].to_string(index=False))
    return cases


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--folder',type=Path,default=RESULTS)
    study(p.parse_args().folder)
