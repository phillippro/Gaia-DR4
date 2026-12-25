"""Stellar dissipation after retrograde capture. Excluded from all ensemble counts."""
import argparse
from pathlib import Path
import gzip
import math

import numpy as np
import pandas as pd

from analyse import HERE, RESULTS, read_table, save
from continuation import A_OVERLAP, E_OVERLAP, PSI_OVERLAP, SCALES
from decay import check, YEAR_SECONDS

J=125
AGES=(1_000_000,2_000_000)
OFFSETS=(1000,5000,10000)
FILES={'host_ias':'reference','host16':'weak16','host32':'weak32'}
GUARDS={'guard_b','guard_c','guard_B','midpoint_failed'}


def records(work,stem):
    """Select a whole run and identify its independent overlap, without splicing sites."""
    local=work/(stem+'.tsv')
    if stem=='reference': return local,None,None
    resumed=work/'recovery'/local.name
    if resumed.exists():
        assert resumed.read_bytes().startswith(local.read_bytes()),'Unexpected local history'
        assert read_table(resumed).reason.iloc[-1] in {'budget','end'}|GUARDS
        local=resumed
    remote=work/'pi'/local.name
    if remote.exists():
        # Only a fetched, final run is stored at pi/weakN.tsv.
        assert read_table(remote).reason.iloc[-1] in {'end'}|GUARDS
        return remote,local,'local'
    partial=work/'pi'/local.name.replace('weak','early')
    if partial.exists():
        # An early transfer contains an actual prefix of the independent
        # calculation. It provides checks only at coincident output times.
        return local,partial,'pi'
    return local,None,None


def export(folder,work=HERE/'work/host'):
    """Compress finished text records. Do not overwrite a prior data release."""
    folder.mkdir(exist_ok=True,parents=True)
    outputs={}
    for name,stem in FILES.items():
        path,second,site=records(work,stem)
        if second is not None:
            original=read_table(second)
            assert original.reason.iloc[-1] in ({'budget','end'} if site=='local' else {'sample','budget','end'})
            assert original.yr.iloc[-1]>=original.yr.iloc[0]+10000.
            extra=folder/(name+'_'+site+'.tsv.gz')
            assert not extra.exists(),extra
            outputs[extra]=gzip.compress(second.read_bytes(),mtime=0)
        d=read_table(path)
        if name=='host_ias':
            assert len(d)==4 and d.warnings.eq(0).all()
        else:
            assert d.reason.iloc[-1] in GUARDS|{'end'}
            assert d.reason.iloc[-1]!='end' or d.yr.iloc[-1]==AGES[-1]
        dest=folder/(name+'.tsv.gz')
        assert not dest.exists(),dest
        outputs[dest]=gzip.compress(path.read_bytes(),mtime=0)
    for dest,raw in outputs.items():
        dest.write_bytes(raw)


def hot(x):
    return 0<x.a<.1 and 0<=x.e<.1


def compare(x,y):
    """Apply the same criteria as the original overlap at every requested time."""
    assert x.yr==y.yr
    diff={'d_'+k:abs(x[k]-y[k]) for k in ['a','e','psi','wA','wb']}
    rel=diff['d_a']/y.a
    ok=(rel<A_OVERLAP and diff['d_e']<E_OVERLAP and diff['d_psi']<PSI_OVERLAP
        and hot(x)==hot(y))
    return dict(yr=x.yr,relative_delta_a=rel,**diff,hot_split=int(hot(x)),hot_ias=int(hot(y)),passes=int(ok))


def state(x,age,valid,mu):
    out=dict(outcome='open',period_d=np.nan,psi_deg=np.nan,a=np.nan,e=np.nan,loss_yr=np.nan)
    v=x[x.yr==age]
    if valid and len(v):
        row=v.iloc[-1]
        out.update(outcome='hot' if hot(row) else 'outside',a=row.a,e=row.e,psi_deg=row.psi,
                   period_d=math.tau*365.25*math.sqrt(row.a**3/mu))
    return out


def validate_split(x,n,start,limit):
    assert x.iloc[0].reason=='anchor' and x.iloc[0].yr==start and x.iloc[0].steps==0
    assert x.j.eq(J).all() and x.resolution.eq(n).all() and x.reason.eq('anchor').sum()==1
    assert x.yr.is_monotonic_increasing and x.steps.is_monotonic_increasing
    assert set(x.reason.iloc[1:-1])<={'sample','budget'}
    assert x.iloc[-1].reason in GUARDS or (x.iloc[-1].reason=='end' and x.iloc[-1].yr==AGES[-1])
    assert np.isfinite(x.select_dtypes('number').to_numpy()).all()
    assert x.a.between(0,.1,inclusive='neither').all() and (x.e>=0).all() and (x.e<.22).all()
    assert x.dmin.is_monotonic_decreasing and x.emax.is_monotonic_increasing
    assert (x.dmin>1.1*limit).all() and (x.q>1.1*limit).all()
    assert np.allclose(x.a*(1.-x.e),x.q,rtol=1.e-9,atol=1.e-12)
    assert (x.max_dL_Lb+1.e-11>=x.dL_Lb).all()
    if x.iloc[-1].reason=='end':
        assert set(AGES)<=set(x.yr)


def build_overlap(x,other):
    """Common physical times only. The partial series never contributes a new age state."""
    common=[]
    assert x.yr.iloc[0]==other.yr.iloc[0] and x.j.eq(J).all() and other.j.eq(J).all()
    assert other.resolution.eq(x.resolution.iloc[0]).all()
    assert other.yr.is_monotonic_increasing and other.steps.is_monotonic_increasing
    assert other.reason.iloc[-1] in ('budget','end')
    a=x.drop_duplicates('yr',keep='last').set_index('yr',drop=False)
    b=other.drop_duplicates('yr',keep='last').set_index('yr',drop=False)
    for t in sorted(set(a.index)&set(b.index)):
        u,v=a.loc[t],b.loc[t]
        test=compare(u,v)
        test['hot_pi']=test.pop('hot_split')
        test['hot_local']=test.pop('hot_ias')
        common.append(dict(j=J,resolution=int(u.resolution),**test))
    return common


def run(folder=RESULTS):
    anchor=folder/'anchors/full_125_check.txt'
    meta=np.fromstring(anchor.read_text(),sep=' ')
    j,N,start,G,n0,eps,Qb,first,gravity,inside=meta[:10]
    assert (j,N,eps,Qb,gravity,inside)==(J,4,1.e-8,10000,-1,1)
    mu=G*(meta[10]+meta[18])
    rdis=2*meta[19]*np.cbrt(meta[10]/meta[18])
    tau=.5/n0/1.e7
    ref=read_table(folder/'host_ias.tsv.gz')
    assert ref.yr.tolist()==[start]+[first+d for d in OFFSETS]
    assert ref.j.eq(J).all() and ref.warnings.eq(0).all() and ref.steps.is_monotonic_increasing
    assert np.isfinite(ref.to_numpy()).all() and (ref.dmin>rdis).all()
    assert (ref.max_accel_rel<1.e-7).all() and (ref.max_spin_rel<5.e-8).all() and (ref.max_kick_rel<1.e-8).all()
    for key,val in [('tau_A',tau/10.),('tau_b',.5/n0/Qb),('rdis',rdis)]:
        assert np.allclose(ref[key],val,rtol=1.e-13,atol=0)
    positions=read_table(folder/'continued_outcomes.tsv').set_index(['group','j','resolution','age'])
    history=read_table(folder/'continuation_history.tsv').set_index(['group','j','resolution'])
    events=read_table(folder/'survivors.tsv').set_index(['group','j','age'])
    tests=[];states=[];rates=[];cross=[]
    for n in SCALES:
        x=read_table(folder/f'host{n}.tsv.gz')
        validate_split(x,n,start,rdis)
        other_local=folder/f'host{n}_local.tsv.gz'
        other_pi=folder/f'host{n}_pi.tsv.gz'
        assert not (other_local.exists() and other_pi.exists())
        if other_local.exists():
            cross.extend(build_overlap(x,read_table(other_local)))
        if other_pi.exists():
            cross.extend(build_overlap(read_table(other_pi),x))
        h=history.loc['full',J,n]
        assert h.overlap_passed and abs(h.anchor_yr-start)<1.e-6
        for k in ['a','e','psi']:
            assert abs(h['anchor_'+k]-x.iloc[0][k])<1.e-8
        for _,y in ref.iterrows():
            u=x[x.yr==y.yr]
            if u.empty:
                assert x.yr.iloc[-1]<y.yr and x.reason.iloc[-1] in GUARDS
                break
            tests.append(dict(j=J,resolution=n,offset_yr=y.yr-first,**compare(u.iloc[-1],y)))
        completed=[r for r in tests if r['resolution']==n]
        valid=len(completed)==4 and all(v['passes'] for v in completed)
        # Same sparse grid as slurm/products.py. Do not splice across a guard.
        sel=(x.reason!='sample')|(x.yr%20_000==0)|x.yr.isin(ref.yr)
        series=x[sel].assign(group='host',t_HJ=first)
        rates.append(dict(check(series,anchor,.1),overlap_passed=int(valid)))
        for t in AGES:
            old=events.loc['full',J,t]
            original=positions.loc['full',J,n,t]
            key=dict(j=J,resolution=n,age=t)
            original_hot=old.outcome=='hot'
            states.append(dict(**key,model='original',tau_A_s=tau*YEAR_SECONDS,
                               outcome=old.outcome,loss_yr=old[f'loss_yr_{n}'],period_d=old[f'period_d_{n}'],
                               psi_deg=old[f'psi_deg_{n}'],a=original.a_at if original_hot else np.nan,
                               e=original.e_at if original_hot else np.nan))
            states.append(dict(**key,model='weak_host',tau_A_s=tau*YEAR_SECONDS/10.,
                               **state(x,t,valid,mu)))
    for name,rows in [('check',tests),('states',states),('decay',rates)]:
        save(pd.DataFrame(rows),folder/f'host_{name}.tsv')
    if cross: save(pd.DataFrame(cross),folder/'host_build_check.tsv')
    return pd.DataFrame(states)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export',type=Path,help='Collect completed local runs to a fresh destination')
    parser.add_argument('--folder',type=Path,default=RESULTS)
    args=parser.parse_args()
    if args.export:
        export(args.export)
    else:
        print(run(args.folder).to_string(index=False))
