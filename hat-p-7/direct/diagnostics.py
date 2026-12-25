"""Post hoc stability, threshold and exposure checks. See diagnostics.md."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from analyse import RESULTS, HERE, LOSS, initial, paired, read_table, save
from mechanism import orbital_inputs


def stability(group):
    """Use the actual c mass, as used to generate the Jacobi orbit."""
    d=initial(group=='rep').copy()
    w=orbital_inputs(group)
    assert np.array_equal(d.id,w.id) and np.allclose(d.qc0,w.qc)
    d['population']='replication' if group=='rep' else 'original'
    d['ma']=w.star
    d['mc']=w.mass/1047.35
    d['mu']=u=d.mc/(d.ma+d.mc)
    d['ac']=w.sma
    d['ec']=e=w.ecc
    d['a_crit']=d.ac*(.464-.380*u-.631*e+.586*u*e+.150*e**2-.198*u*e**2)
    d['passes']=d.a_crit>=3.
    d['on_grid']=u.between(.1,.9)&e.between(0.,.8)
    assert d.groupby('id')[['passes','on_grid','a_crit']].nunique().max().max()==1
    return d


def inward(x,q):
    event=x.qcmin_to_obs<q
    observed=x.status.isin(LOSS|{'active'})
    return pd.Series(np.where(event,1.,np.where(observed,0.,np.nan)),index=x.index)


def selection(d):
    """No membership changes with the outcome or follow-up."""
    return [('passes',d.passes),('passes_on_grid',d.passes&d.on_grid),
            ('fails',~d.passes),('passes_qc0_gt10',d.passes&(d.qc0>10))]


def stability_contrasts(table,design):
    stable=[]; thresholds=[]
    for (g,t),x in table.groupby(['group','age'],sort=False):
        d=design['rep' if g=='rep' else 'main']
        v=x.sort_values('j').reset_index(drop=True)
        assert np.array_equal(v.j,d.j)
        for name,mask in selection(d):
            z=v[mask]
            if not len(z): continue
            for k in ['e40','e90','q03','HJ','retro_first','HJ_at','loss','disrupted','escaped']:
                stable.append(dict(group=g,age=t,subset=name,**paired(z,k)))
        for q in (10.,9.,8.,6.5,3.):
            v['inward']=inward(v,q)
            if q==10.:
                k=d.qc0>10
                delta=abs(v.qcmin_to_obs-10.)
                assert (delta[k]>1.e-10).all()
                assert np.allclose(v.inward[k],v.c10[k],equal_nan=True)
            for floor in sorted({q,10.}):
                z=v[d.qc0>floor]
                thresholds.append(dict(group=g,age=t,start_gt=floor,cross_below=q,**paired(z,'inward')))
    return pd.DataFrame(stable),pd.DataFrame(thresholds)


def combined_stability(folder=RESULTS):
    """Repeat the predefined subsets on the validated survival classifications."""
    data=read_table(folder/'agreement_outcomes.tsv')
    design=read_table(folder/'stability_inputs.tsv')
    rows=[]
    for (g,t),x in data.groupby(['group','age'],sort=False):
        pop='replication' if g=='rep' else 'original'
        d=design[design.population==pop].set_index('j').sort_index()
        v=x.set_index('j').sort_index()
        assert v.index.is_unique and v.index.equals(d.index)
        assert all(v[k].equals(d[k]) for k in ['id','phase','B'])
        for name,mask in selection(d):
            if not mask.any(): continue
            for k in ['HJ_at','retro_at','loss']:
                rows.append(dict(group=g,age=t,subset=name,**paired(v[mask],k)))
    result=pd.DataFrame(rows)
    save(result,folder/'stability_agreement.tsv')
    return result


def direct_window(data,cutoff,name):
    t=data['t_'+name]
    event=(t>=0)&(t<=cutoff)
    observed=(data.yr>=cutoff)|data.state.isin(LOSS)
    return np.where(event,1.,np.where(observed,0.,np.nan))


def exposure(folder):
    screen=read_table(HERE.parent/'recheck/results/branches.tsv')
    direct=read_table(folder/'latest.tsv')
    rows=[]
    for old,x in screen.groupby('step'):
        x=x.sort_values('j').reset_index(drop=True)
        assert len(x)==192 and np.array_equal(x.j,np.arange(192))
        for group,z in direct[direct.group!='rep'].groupby('group'):
            z=z.sort_values('j').reset_index(drop=True)
            for k in ['id','phase','B','source']: assert np.array_equal(x[k],z[k])
            assert np.allclose(x.q0,z.qc0) and (x.shared_yr<=1.e6).all()
            for key,early in [('c10','cross10'),('e40','excite40')]:
                good=x['shared_'+early].notna()
                assert np.array_equal(good,(x.q0>10 if key=='c10' else x.q0>=8))
                data=z.assign(screen=x['shared_'+early],shared=direct_window(z,x.shared_yr,key),
                              at_1M=direct_window(z,1.e6,key)).loc[good]
                for name in ('screen','shared','at_1M'):
                    observed=data.screen.notna()&data[name].notna()
                    rows.append(dict(group=group,step=old,metric=key,window=name,
                        compared=int(observed.sum()),
                        changed=int((observed&(data.screen!=data[name])).sum()),
                        **paired(data,name)))
    return pd.DataFrame(rows)


def omitted(raw):
    """Audit the independent no-c comparison over exactly the 13 exterior draws."""
    ic=initial()
    eligible=ic[ic.qc0>10].reset_index(drop=True)
    assert len(eligible)==104
    assert not raw.duplicated(['j','age']).any()
    assert set(raw.j)==set(eligible.j)
    assert set(raw.age)=={100000,500000,1000000,2000000}
    assert set(raw.state)<={'active','disruption_A','disruption_B','stellar_encounter','unresolved_exit'}
    assert np.isfinite(raw.select_dtypes('number').to_numpy()).all()
    assert (raw.warnings==0).all()
    assert (raw.dx0<1.e-12).all() and (raw.dv0<1.e-12).all()
    assert (raw.eps==1.e-8).all() and (raw.gr==0).all() and (raw.Qp==1.e4).all()
    wide=raw[raw.B==1]
    assert np.allclose(wide.B_a0,730.,rtol=1.e-10)
    assert np.allclose(wide.B_e0,.7,rtol=1.e-10)
    assert (wide.outer_error<1.e-12).all() and ((wide.v_scale>0)&(wide.v_scale<1)).all()
    assert (raw.yr<=raw.age).all() and (raw.loc[raw.state=='active','age']==raw.loc[raw.state=='active','yr']).all()
    for j,branch in raw.groupby('j'):
        assert branch.age.is_monotonic_increasing and branch.steps.is_monotonic_increasing
        assert (branch.state.iloc[:-1]=='active').all()
        assert branch.emax.is_monotonic_increasing and branch.qmin.is_monotonic_decreasing
        assert branch.age.iloc[-1]==2_000_000 or branch.state.iloc[-1]!='active'
    rows=[]
    for t in sorted(raw.age.unique()):
        z=raw[raw.age<=t].sort_values(['j','age']).drop_duplicates('j',keep='last')
        assert len(z)==len(eligible)
        for k in ('j','id','phase','B'): assert np.array_equal(eligible[k],z[k])
        assert np.allclose(eligible.qc0,z.qc0)
        assert ((z.age==t)|z.state.ne('active')).all()
        for event in ['e40','e90','HJ']:
            z=z.assign(**{event:direct_window(z,t,event)})
            rows.append(dict(group='no_c',age=t,
                max_e0=z.emax[z.B==0].max(),max_e1=z.emax[z.B==1].max(),
                min_q0=z.qmin[z.B==0].min(),min_q1=z.qmin[z.B==1].min(),
                max_psi0=z.psi_max[z.B==0].max(),max_psi1=z.psi_max[z.B==1].max(),
                max_dL_L=z.dL_L.max(),max_dE_E=z.dE_E.max(),**paired(z,event)))
    return pd.DataFrame(rows)


def run(folder=RESULTS):
    d={g:stability(g) for g in ('main','rep')}
    stable,thresholds=stability_contrasts(read_table(folder/'outcomes.tsv'),d)
    save(pd.concat(d.values(),ignore_index=True),folder/'stability_inputs.tsv')
    save(stable,folder/'stability_contrasts.tsv')
    save(thresholds,folder/'thresholds.tsv')
    comp=exposure(folder)
    save(comp,folder/'screen_agreement.tsv')
    if (folder/'no_c.tsv').exists():
        save(omitted(read_table(folder/'no_c.tsv')),folder/'no_c_contrasts.tsv')
    print(stable[(stable.subset=='passes')&(stable.age==2_000_000)&
                 stable.endpoint.isin(['e90','HJ','HJ_at','loss'])][[
        'group','pairs','endpoint','without','with_B','unknown0','unknown1','p_flip']].to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--folder',type=Path,default=RESULTS)
    run(p.parse_args().folder)
