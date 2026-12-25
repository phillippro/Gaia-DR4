"""Independent checks on timing, paired tests, endpoint identities and Slurm accounting."""
from collections import Counter,defaultdict
from datetime import datetime,timedelta
import csv
import gzip
import hashlib
import json
import math
import sys
from itertools import product
from functools import lru_cache

import numpy as np
import pandas as pd
import analyse as a
import endpoints

sys.path.insert(0,str(a.HERE/'slurm'))
import account


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def elements_to_vector(mu,a,e,inc,node,arg,M):
    """Independent forward model for the elliptic Jacobi orbit, without REBOUND."""
    assert mu>0 and a>0 and 0<=e<1
    x=M%(2*np.pi)
    lo,hi=0.,2*np.pi
    for _ in range(65):
        E=.5*(lo+hi)
        if E-e*math.sin(E)<x:
            lo=E
        else:
            hi=E
    p=np.array([math.cos(node),math.sin(node),0.])
    q=np.array([-math.sin(node)*math.cos(inc),math.cos(node)*math.cos(inc),math.sin(inc)])
    u=math.cos(arg)*p+math.sin(arg)*q
    w=math.sqrt(1.-e*e)*(-math.sin(arg)*p+math.cos(arg)*q)
    r=a*((math.cos(E)-e)*u+math.sin(E)*w)
    v=math.sqrt(mu/a)/(1.-e*math.cos(E))*(-math.sin(E)*u+math.cos(E)*w)
    return np.r_[r,v]


def check_jacobi(ic,meta,points):
    """Check every mass, element, phase and reference frame against the selected row."""
    j=int(meta[0])
    m=points[:,0]
    assert (meta[1],meta[2],meta[4])==(ic.id,ic.phase,ic.source)
    assert abs(meta[5]-ic.sma*(1.-ic.ecc))<1.e-10
    assert abs(meta[6]-39.476926421373)<1.e-12
    expected_masses=[ic.star,1.84/1047.35,ic.mass/1047.35,.15]
    expected_radii=[1.99*.00465047,16.9*4.26352e-5,0.,0.]
    assert np.allclose(m,expected_masses[:len(m)],rtol=1.e-13,atol=0)
    assert np.allclose(points[:,1],expected_radii[:len(m)],rtol=1.e-13,atol=0)
    assert np.abs(m@points[:,2:]).max()<1.e-12
    orbits=[(3.,0.,0.,0.,0.,ic.Mb),
            (ic.sma,ic.ecc,np.pi/18.,ic.phi,ic.w+np.pi,ic.Mc),
            (730.,.7,np.deg2rad(ic.IB),ic.nodeB,ic.wB,ic.MB)]
    for i in range(1,len(m)):
        actual=points[i,2:]-np.average(points[:i,2:],axis=0,weights=m[:i])
        expected=elements_to_vector(meta[6]*sum(m[:i+1]),*orbits[i-1])
        assert np.max(np.abs(expected[:3]-actual[:3]))<1.e-10,(j,i)
        assert np.max(np.abs(expected[3:]-actual[3:]))<1.e-11,(j,i)


def check_inputs():
    for name in ('protocol.sha256','supplements.sha256','rep.sha256','retro.sha256','no_c.sha256','checks.sha256','endpoints.sha256',
                 'host.sha256','from_start.sha256','earlier.sha256','results/verified.sha256','results/rep.sha256','results/compact.sha256',
                 'results/bridge.sha256','results/allmass.sha256','results/no_c_build.sha256'):
        for line in (a.HERE/name).read_text().splitlines():
            h,path=line.split()
            # Binary hashes are specific to the archived remote GCC build.
            if not path.startswith('work/'):
                assert digest(a.HERE/path)==h,(name,path)
    reference=dict((p,h) for h,p in (line.split() for line in
                   (a.HERE/'results/compact_reference.sha256').read_text().splitlines()))
    assert digest(a.HERE/'validation/compact.reference.h')==reference['compact.h']
    inputs={p:h for h,p in (line.split() for line in (a.HERE/'host.sha256').read_text().splitlines())}
    kernel=json.loads((a.HERE/'results/kernel_check.json').read_text())
    assert '-ffp-contract=off' in kernel['flags'] and '-ffast-math' not in kernel['flags']
    assert kernel['layout']==[784,48,8,776,8]
    assert set(kernel['inputs'])=={'compact','compact.c','compact.h','model.h','allmass.h'}
    for name,h in kernel['inputs'].items():
        assert inputs['work/host/'+name]==h
    cases=kernel['comparisons']
    assert len(cases)==5
    assert {(x['start'],x['resolution']) for x in cases}=={
        ('anchor',16),('anchor',32),('checkpoint',16),('checkpoint',32),('handoff',32)}
    assert all(x['records_match'] and x['steps']>0 and len(x['state_sha256'])==64 for x in cases)
    assert next(x['initial_yr'] for x in cases if x['start']=='handoff')==844500.
    for line in (a.HERE/'results/conditional_sources.sha256').read_text().splitlines():
        h,path=line.split()
        local=path.replace('work/conditional/','work/host/').replace('export/anchors/','results/anchors/')
        if local.startswith('work/'):
            assert inputs[local]==h
        else:
            assert digest(a.HERE/local)==h
    for line in (a.HERE/'results/pi_export.sha256').read_text().splitlines():
        h,path=line.split()
        assert digest(a.HERE/'results'/path)==h,path
    pairs={}
    for prefix in ['','rep_']:
        info=json.loads((a.HERE/'inputs'/(prefix+'initial.json')).read_text())
        ic=a.HERE/'inputs'/'rep_ic.tsv' if prefix else a.HERE.parent/'recheck/results/initial.tsv'
        assert hashlib.sha256(ic.read_bytes().replace(b'\t',b',')).hexdigest()==info['ic_sha256']
        selected=a.read_table(ic)
        assert len(selected)==96
        assert digest(a.HERE/'inputs'/(prefix+'states.txt'))==info['states_sha256']
        lines=(a.HERE/'inputs'/(prefix+'states.txt')).read_text().splitlines()
        assert len(lines)==192
        vectors=[]
        for j,line in enumerate(lines):
            row=[float(x) for x in line.split()]
            assert row[0]==j and row[3]==j%2 and row[8]==3+j%2
            points=np.array(row[9:]).reshape(-1,8)
            assert len(points)==row[8] and np.isfinite(points).all()
            check_jacobi(selected.iloc[j//2],row,points)
            m,r=points[:,0],points[:,1]
            rel=points[1:3,2:]-points[0,2:]
            vectors.append(rel)
            pos,vel=rel[0,:3],rel[0,3:]
            assert abs(np.linalg.norm(pos)-3)<1.e-12
            assert abs(np.linalg.norm(vel)**2-row[6]*(m[0]+m[1])/3)<1.e-10
            assert abs(np.dot(pos,vel))<1.e-11 and np.cross(pos,vel)[2]>0
            assert abs(np.linalg.norm(vel)/3-row[7])<1.e-12
            if j%2:
                assert np.max(np.abs(rel-vectors[j-1]))<1.e-12
            pairs[bool(prefix),j]=(m,r,row[7])
    return pairs


def probability(deltas):
    """Convolution of independent symmetric draw totals, using exact integer coefficients."""
    return _probability(tuple(sorted(abs(int(x)) for x in deltas if x)),abs(sum(deltas)))


@lru_cache(None)
def _probability(deltas,threshold):
    coefficients=[1]
    for d in deltas:
        shifted=[0]*d
        coefficients=[x+y for x,y in zip(coefficients+shifted,shifted+coefficients)]
    return sum(v for i,v in enumerate(coefficients)
               if abs(2*i-len(coefficients)+1)>=threshold)/sum(coefficients)


def verify_contrasts(folder):
    tests=a.read_table(folder/'contrasts.tsv')
    x=a.read_table(folder/'outcomes.tsv')
    assert not x.duplicated(['group','age','j']).any()
    groups={(g,t):z.sort_values('j') for (g,t),z in x.groupby(['group','age'])}
    checked=partial=bounded=0
    for row in tests.itertuples():
        z=groups[row.group,row.age]
        assert len(z)==192
        if row.subset=='qc0_gt10': z=z.loc[z.qc0>10]
        elif row.subset=='qc0_ge8': z=z.loc[z.qc0>=8]
        elif row.subset=='qc0_le10': z=z.loc[z.qc0<=10]
        else: assert row.subset=='all'
        assert len(z)==2*row.pairs and z.id.nunique()==row.draws
        branches=[Counter(z[row.endpoint][z.B==B].fillna(-1)) for B in (0,1)]
        assert [r[1] for r in branches]==[row.without,row.with_B]
        assert [r[-1] for r in branches]==[row.unknown0,row.unknown1]
        if row.unknown0+row.unknown1:
            assert math.isnan(row.p_flip)
            assert abs((row.with_B-row.without-row.unknown0)*100/row.pairs-row.min_delta_pp)<1.e-10
            assert abs((row.with_B-row.without+row.unknown1)*100/row.pairs-row.max_delta_pp)<1.e-10
            if np.isfinite(row.min_p_possible):
                # Independently enumerate every assignment of individual unresolved
                # trajectories for small sets, then block the signed outcomes.
                if row.unknown0+row.unknown1<=12:
                    values=z[row.endpoint].to_numpy(copy=True)
                    missing=np.isnan(values)
                    directions=z.B.to_numpy()*2-1
                    raw=[]
                    for bits in product([0,1],repeat=int(missing.sum())):
                        values[missing]=bits
                        deltas=(values*directions).reshape(row.draws,-1).sum(axis=1)
                        raw.append(probability(deltas))
                    assert math.isclose(min(raw),row.min_p_possible,rel_tol=1.e-12,abs_tol=1.e-14)
                    assert math.isclose(max(raw),row.max_p_possible,rel_tol=1.e-12,abs_tol=1.e-14)
                    bounded+=1
            partial+=1
        else:
            m=z.groupby(['id','B'])[row.endpoint].sum().unstack()
            diffs=(m[1]-m[0]).astype(int).tolist()
            assert math.isclose(row.p_flip,probability(diffs),rel_tol=1.e-12,abs_tol=1.e-15)
            assert math.isclose(row.delta_pp,100*sum(diffs)/row.pairs,abs_tol=1.e-10)
            checked+=1
    # Independent classification from one physical state per branch and horizon.
    for (g,t),z in groups.items():
        assert np.array_equal(z.j,np.arange(192))
        active=z.status=='active'
        expected=(z.a_at>0)&(z.a_at<.1)&(z.e_at<.1)
        assert np.array_equal(z.HJ_at[active],expected[active])
        assert not ((z.HJ_at==1)&(z.HJ!=1)).any()
        assert not ((z.HJ_at==1)&(z.loss==1)).any()
        assert (z.loc[z.status.isin(a.LOSS),'loss']==1).all()
        assert (z.loc[z.status.isin(a.LOSS),'HJ_at']==0).all()
        assert z.loc[~(active|z.status.isin(a.LOSS)),'HJ_at'].isna().all()
        for name in ('c10','e40','e90','q03','HJ'):
            times=z.loc[z[name]==1,'t_'+name]
            assert np.all((times>=0)&(times<=t))
    return dict(complete_tests=checked,partial_tests=partial,validated_p_ranges=bounded,branch_horizons=len(x))


def verify_paired_states(folder):
    """Unpack both arms. Check the direct event times, classifications and paired margins."""
    table=a.read_table(folder/'pairs_2myr.tsv')
    assert table.age.eq(2_000_000).all()
    assert not table.duplicated(['group','id','phase']).any()
    assert table.groupby('group').size().to_dict()=={k:96 for k in a.SETTINGS}
    direct=a.read_table(folder/'outcomes.tsv')
    direct=direct[direct.age==2_000_000].set_index(['group','j']).sort_index()
    agreed=a.read_table(folder/'agreement_outcomes.tsv')
    agreed=agreed[agreed.age==2_000_000].set_index(['group','j']).sort_index()
    census=a.read_table(folder/'census.tsv')
    census=census[census.age==2_000_000].set_index(['group','mode','B'])
    contrasts=a.read_table(folder/'agreement_contrasts.tsv')
    contrasts=contrasts[(contrasts.age==2_000_000)&(contrasts.subset=='all')].set_index(['group','endpoint'])
    assert (table.j_0%2==0).all() and (table.j_1==table.j_0+1).all()
    flags={}
    for b in [0,1]:
        k=pd.MultiIndex.from_arrays([table.group,table[f'j_{b}']])
        d=direct.loc[k]
        for key in ['id','phase','source','qc0']:
            assert np.array_equal(table[key].to_numpy(),d[key].to_numpy())
        for key in ['direct_until_yr','t_c10','t_e90','t_HJ','psi_first']:
            col='observed_yr' if key=='direct_until_yr' else key
            assert np.array_equal(table[f'{key}_{b}'],d[col],equal_nan=True)
        for name,mode,source in [('direct','direct',d),('outcome','combined',agreed.loc[k])]:
            labels=table[f'{name}_{b}']
            hot=labels.str.startswith('hot_')
            lost=labels.isin(a.LOSS|{'cause_open'})
            assert np.array_equal(lost,source.loss.eq(1))
            assert np.array_equal(hot,source.HJ_at.eq(1))
            assert np.array_equal(labels.eq('hot_retrograde'),source.retro_at.eq(1))
            assert np.array_equal(labels.eq('other_active'),source.loss.eq(0)&source.HJ_at.eq(0))
            assert np.array_equal(labels.eq('open'),source.loss.isna()&source.HJ_at.isna())
            for g,x in labels.groupby(table.group):
                counts=census.loc[g,mode,b]
                for cause in a.LOSS|{'cause_open','open','other_active'}:
                    assert x.eq(cause).sum()==counts[cause]
            if mode=='combined':
                flags[b]={'loss':lost,'HJ_at':hot}
    for g,x in table.groupby('group'):
        for endpoint in ['loss','HJ_at']:
            left,right=[flags[b][endpoint].loc[x.index] for b in (0,1)]
            r=contrasts.loc[g,endpoint]
            assert ((left&right).sum(),(left&~right).sum(),(~left&right).sum(),(~left&~right).sum())==(
                    r.both,r.only0,r.only1,r.neither)
    return len(table)


def verify_earlier(folder):
    """Audit the older figure separately. Its branch IDs have no cross-study identity."""
    cells=a.read_table(a.HERE/'inputs/earlier_1myr.tsv')
    pairs=cells.pivot(index=['id','phase'],columns='B',values='status')
    assert pairs.shape==(96,2) and pairs.notna().all().all()
    table=a.read_table(folder/'earlier_contrasts.tsv')
    assert len(table)==25 and not table.duplicated(['subset','endpoint']).any()
    assert table['sample'].eq('earlier').all() and table.age.eq(1_000_000).all()
    outside=cells.loc[cells.qc0_gt10==1,'id'].unique()
    assert len(outside)==14
    for r in table.itertuples():
        if r.endpoint=='other_stop':
            present=pairs.isin(['disruption','encounter','lost','wide'])
        elif r.endpoint=='c10_early':
            assert r.subset=='qc0_gt10'
            present=cells.pivot(index=['id','phase'],columns='B',values='c10_early')
        else:
            assert r.endpoint in cells.status.values
            present=pairs.eq(r.endpoint)
        ext=present.index.get_level_values('id').isin(outside)
        take={'all':np.ones(len(pairs),dtype=bool),'qc0_gt10':ext,'qc0_le10':~ext}[r.subset]
        x=present[take].astype(int)
        assert r.unknown0==r.unknown1==0 and len(x)==r.pairs==r.draws*4
        assert (x[0].sum(),x[1].sum())==(r.without,r.with_B)
        contrast=x[1]-x[0]
        assert ((contrast<0).sum(),(contrast>0).sum())==(r.only0,r.only1)
        d=contrast.groupby(level=0).sum().tolist()
        assert math.isclose(r.p_flip,probability(d),abs_tol=1.e-14)
        assert math.isclose(r.delta_pp,100*sum(d)/len(x),abs_tol=1.e-10)
    return len(cells)


def verify_continuations(folder):
    original=a.read_table(folder/'outcomes.tsv').set_index(['group','age','j'])
    extended=a.read_table(folder/'continued_outcomes.tsv')
    checks=a.read_table(folder/'overlap.tsv').set_index(['group','j','resolution'])
    history=a.read_table(folder/'continuation_history.tsv').set_index(['group','j','resolution'])
    assert not any(x.index.duplicated().any() for x in [original,checks,history])
    assert not extended.duplicated(['group','j','age','resolution']).any()
    # No censored state may be filled without both a prior first event and a
    # successful overlapping comparison at that resolution.
    amended=0
    for r in extended.itertuples():
        ref=original.loc[r.group,r.age,r.j]
        if r.source=='IAS15':
            assert (r.HJ_at,r.retro_at,r.loss)==(ref.HJ_at,ref.retro_at,ref.loss)
        elif r.source=='unresolved':
            assert math.isnan(r.HJ_at) and math.isnan(ref.HJ_at)
        else:
            key=r.group,r.j,r.resolution
            assert checks.loc[key,'passes']==1
            assert math.isnan(ref.HJ_at) and ref.HJ==1
            assert history.loc[key,'at_'+str(r.age)]==(
                'loss' if r.loss else 'non_HJ' if not r.HJ_at else 'retrograde' if r.retro_at else 'prograde')
            if r.loss:
                assert r.source.split('split_then_')[-1] in a.LOSS and r.HJ_at==0
            else:
                assert r.a_at>0 and (r.a_at<.1 and r.e_at<.1)==bool(r.HJ_at)
            amended+=1
    w=extended.pivot(index=['group','j','age'],columns='resolution',values=['HJ_at','retro_at','loss'])
    complete=w.dropna()
    disagree=(complete.xs(16,axis=1,level=1)!=complete.xs(32,axis=1,level=1)).any(axis=1)
    consensus=a.read_table(folder/'agreement_outcomes.tsv').set_index(['group','age','j'])
    assert consensus.index.equals(original.index)
    for k in ('HJ_at','retro_at','loss'):
        # An independent pivot checks each outcome separately. Disagreement over
        # obliquity, for example, need not invalidate occupancy.
        ab=w[k].reorder_levels(['group','age','j']).reindex(original.index)
        measured=original[k].notna()
        agree=(ab[16]==ab[32]) & ~measured
        diff=ab.notna().all(axis=1) & ~measured & ~agree
        expected=original[k].copy()
        expected[agree]=ab[16][agree]
        assert np.array_equal(expected,consensus[k],equal_nan=True)
        for source,mask in [('IAS15',measured),('agreed',agree),('disagreement',diff),
                            ('unresolved',~(measured|agree|diff))]:
            assert np.array_equal(consensus[k+'_source']==source,mask)
    summary=a.read_table(folder/'agreement_contrasts.tsv')
    assert (summary.direct+summary.agreed+summary.disagree+summary.unresolved==2*summary.pairs).all()
    assert (summary.disagree+summary.unresolved==summary.unknown0+summary.unknown1).all()
    circular=a.read_table(folder/'decay_check.tsv').set_index(['group','j','resolution'])
    assert circular.index.is_unique and set(circular.index)==set(history.index)
    assert (circular.overlap_passed==history.overlap_passed.reindex(circular.index)).all()
    near=circular[(circular.complete==1)&(circular.overlap_passed==1)&(circular.max_sampled_e<=.001)]
    assert len(near) and np.isfinite(near.ratio).all()
    assert np.allclose(near.measured_a8_drop,near.start_a**8-near.end_a**8,atol=1.e-23,rtol=1.e-9)
    assert np.allclose(near.ratio,near.measured_a8_drop/near.circular_host_a8_drop,atol=1.e-14)
    return dict(overlap_checks=len(checks),overlap_passes=int(checks.passes.sum()),
                max_relative_a=float(checks.relative_delta_a.max()),max_absolute_e=float(checks.d_e.max()),
                max_absolute_psi_deg=float(checks.d_psi.max()),supplemental_states=amended,
                resolved_disagreements=int(disagree.sum()),
                near_circular_intervals=len(near),min_decay_ratio=near.ratio.min(),
                max_decay_ratio=near.ratio.max(),
                agreed_occupancy_updates=int((consensus.HJ_at_source=='agreed').sum()),
                split_steps_expanded=int(history.split_steps.sum()))


def verify_events(folder,pairs):
    events=a.read_table(folder/'events.tsv.gz')
    traces=a.read_table(folder/'traces_audit.tsv.gz').set_index(['group','j'])
    latest=a.read_table(folder/'latest.tsv')
    assert len(latest)==len(traces) and not traces.index.duplicated().any()
    masks=defaultdict(int)
    times={}
    for r in events.itertuples():
        key=r.group,r.j
        mask=int(r.mask)
        assert 0<mask<16384 and not (mask & masks[key])
        masks[key]|=mask
        for i in range(14):
            if mask & (1<<i): times[r.group,r.j,i]=r.yr
    for r in latest.itertuples():
        key=r.group,r.j
        summary=traces.loc[key]
        assert summary['mask']==masks[key]
        assert math.isclose(r.yr,summary['last'],abs_tol=1.e-6)
        for i,name in enumerate([*['t_'+e for e in a.TIMES],'first_exit']):
            ref=getattr(r,name)
            assert math.isclose(ref,times.get((*key,i),-1),abs_tol=1.e-6), (key,i,name)
        m,rad,mean_motion=pairs[r.group=='rep',r.j]
        assert abs(2*rad[1]*(m[0]/m[1])**(1/3)-r.rdis)<1.e-12
        assert abs(r.tau_A*2*mean_motion*1.e7-1)<1.e-10
        assert abs(r.tau_b*2*mean_motion*r.Qp-1)<1.e-10
        assert math.isclose(r.a,summary.final_a,rel_tol=2.e-8,abs_tol=1.e-10)
        assert math.isclose(r.e,summary.final_e,rel_tol=2.e-8,abs_tol=1.e-10)
        if r.state=='escape':
            assert summary.final_d>5000 and r.t_wide100>=0
        if r.state in ('disruption_A','impact_A'):
            assert summary.final_d<r.rdis and r.dmin<r.rdis
        elif r.state=='disruption_c':
            assert summary.final_dc<2*rad[1]*(m[2]/m[1])**(1/3)
        elif r.state=='disruption_B':
            assert r.dmin_B<2*rad[1]*(m[3]/m[1])**(1/3)
        elif r.state=='active':
            assert r.reason in ('age','post_capture','budget')
            assert r.dmin>=r.rdis
        assert r.state!='failed'
    return dict(traced_branches=len(traces),trace_samples=int(traces.rows.sum()),
                first_event_steps=len(events),event_times=len(times),
                max_trace_dL_Lb=float(traces.peak_dL_Lb.max()),
                ias_warnings=int(latest.ias_warnings.sum()),accepted_steps=int(latest.steps.sum()))


def verify_cascade(folder):
    """Reconstruct the ordered paths from event bitmasks, independent of the derived flags."""
    horizon=2_000_000
    events=a.read_table(folder/'events.tsv.gz')
    stages=defaultdict(dict)
    for r in events[events.yr<=horizon].itertuples():
        for bit in (1,2,8,1024):
            if int(r.mask)&bit:
                stages[r.group,r.j][bit]=r.yr
    summary=a.read_table(folder/'cascade.tsv').set_index(['group','B','mode'])
    assert summary.index.is_unique and len(summary)==4*len(a.SETTINGS)
    assert summary.age.eq(horizon).all()
    for mode,file in [('direct','outcomes'),('combined','agreement_outcomes')]:
        data=a.read_table(folder/(file+'.tsv'))
        sample=data[(data.age==horizon)&(data.qc0>10)]
        for (group,wide),block in sample.groupby(['group','B']):
            row=summary.loc[group,wide,mode]
            path=[]; entries=[]
            for r in block.itertuples():
                m=stages[group,r.j]
                if not {1,2,8}.issubset(m) or not m[1]<m[2]<=m[8]:
                    continue
                path.append(r)
                if 1024 in m and m[8]<m[1024]:
                    entries.append(r)
            assert row.n==len(block) and row.draws==block.id.nunique()
            assert row.ordered==len(path)==row.loss+row.hot+row.open+row.other_active
            assert row.ordered_draws==len({r.id for r in path})
            assert row.hot==sum(r.HJ_at==1 for r in path)
            assert row.loss==sum(r.loss==1 for r in path)
            assert row.other_active==sum(r.HJ_at==r.loss==0 for r in path)
            assert row.first_after==len(entries)
            assert row.first_after_draws==len({r.id for r in entries})
            assert row.first_after_loss==sum(r.loss==1 for r in entries)
            assert row.first_after_hot==sum(r.HJ_at==1 for r in entries)
            assert row.first_after_hot_open==sum(math.isnan(r.HJ_at) for r in entries)
            assert row.first_after_retro_at==sum(r.retro_at==1 for r in entries)
            assert row.first_after_retro_open==sum(math.isnan(r.retro_at) for r in entries)
    sequence=a.read_table(folder/'sequence.tsv')
    for r in sequence[sequence.age==horizon].itertuples():
        for mode in ('direct','combined'):
            row=summary.loc[r.group,r.B,mode]
            assert row.crossed==r.crossings and row.c_before_e40==r.c_then_e40
            assert row.c_before_e90==r.c_then_e90 and row.first_after<=r.c_then_e40_then_HJ
    return len(summary)


def verify_candidates(folder,pairs):
    """Independent periods from the masses, and survival using only states at the given age."""
    rows=a.read_table(folder/'survivors.tsv')
    states=a.read_table(folder/'continued_outcomes.tsv').set_index(['group','age','j','resolution'])
    ref=a.read_table(folder/'agreement_outcomes.tsv').set_index(['group','age','j'])
    attained=a.read_table(folder/'outcomes.tsv')
    attained=attained[attained.HJ==1]
    assert not rows.duplicated(['group','age','j']).any()
    keys=['group','age','j']
    assert set(map(tuple,rows[keys].to_numpy()))==set(map(tuple,attained[keys].to_numpy()))
    first=a.read_table(folder/'captures.tsv').set_index(['group','j'])
    checks=0
    for row in rows.itertuples():
        k=row.group,row.age,row.j
        specific=ref.loc[k]
        assert row.HJ_at_source==specific.HJ_at_source and row.loss_source==specific.loss_source
        assert (row.outcome=='hot')==(specific.HJ_at==1)
        assert (row.outcome=='loss')==(specific.loss==1)
        assert (row.outcome=='open')==pd.isna(specific.HJ_at)
        masses,_,_=pairs[row.group=='rep',row.j]
        mu=39.476926421373*(masses[0]+masses[1])
        def days(axis):
            return math.tau*365.25*math.sqrt(axis**3/mu)
        initial=first.loc[row.group,row.j]
        assert math.isclose(days(initial.a_first),row.period_first_d,rel_tol=1.e-10)
        assert initial.t_HJ==row.t_HJ<=row.age
        window=[]
        for n in [16,32]:
            state=states.loc[(*k,n)]
            period=getattr(row,f'period_d_{n}')
            angle=getattr(row,f'psi_deg_{n}')
            when=getattr(row,f'loss_yr_{n}')
            assert math.isfinite(period)==math.isfinite(angle)==(state.HJ_at==1)
            assert math.isfinite(when)==(state.loss==1)
            if state.HJ_at==1:
                assert math.isclose(days(state.a_at),period,rel_tol=1.e-10)
                assert angle==state.psi_at and 0<=angle<=180.
                window.append(83.<angle<111.)
                checks+=1
            if state.loss==1:
                assert row.t_HJ<=when<=row.age
        if len(window)==2 and window[0]==window[1]:
            assert row.in_psi_interval==int(window[0])
        else:
            assert pd.isna(row.in_psi_interval)
    closest=a.read_table(folder/'sampled_matches.tsv')
    history=a.read_table(folder/'continuation_history.tsv')
    expected={(g,j,'direct') for g,j in first.index}
    expected.update((x.group,x.j,f'follow{x.resolution}') for x in history.itertuples() if x.overlap_passed)
    assert len(closest)==len(expected)==len(set(zip(closest.group,closest.j,closest.series)))
    assert set(zip(closest.group,closest.j,closest.series))==expected
    for x in closest.itertuples():
        entry=first.loc[x.group,x.j]
        assert x.t_HJ==entry.t_HJ and x.times>0 and 0<=x.band_times<=x.times
        if x.series=='direct':
            assert abs(x.delta_pct)<=abs(100*(entry.period_ratio_first-1))+1.e-7
            assert x.yr<=entry.end_yr
        if x.band_times:
            assert 83.<x.band_psi_deg<111. and abs(x.delta_pct)<=abs(x.band_delta_pct)+1.e-9
        else:
            assert not 83.<x.psi_deg<111.
            assert all(math.isnan(getattr(x,'band_'+k)) for k in ['yr','a','e','period_d','psi_deg','delta_pct'])
        masses,_,_=pairs[x.group=='rep',x.j]
        mu=39.476926421373*sum(masses[:2])
        for prefix in (['','band_'] if x.band_times else ['']):
            t,axis,e,p,angle,diff=(getattr(x,prefix+k) for k in ['yr','a','e','period_d','psi_deg','delta_pct'])
            assert t>=x.t_HJ-1.e-6 and 0<axis<.1 and 0<=e<.1 and 0<=angle<=180.
            assert math.isclose(math.tau*365.25*math.sqrt(axis**3/mu),p,rel_tol=1.e-10)
            assert abs(100*(p/2.204735417-1)-diff)<1.e-9
    return dict(entries=len(first),ages_after_entry=len(rows),period_checks=checks+len(rows),
                saved_grids=len(closest),grids_inside_angle_band=int(closest.band_times.gt(0).sum()))


def verify_census(folder):
    counts=a.read_table(folder/'census.tsv')
    raw=a.read_table(folder/'outcomes.tsv')
    direct=a.read_table(folder/'contrasts.tsv')
    combined=a.read_table(folder/'agreement_contrasts.tsv')
    keys=['group','age','endpoint']
    tables=[v[v.subset=='all'].set_index(keys) for v in [direct,combined]]
    original=raw.groupby(['group','age','B'])
    assert len(counts)==2*original.ngroups
    assert not counts.duplicated(['group','age','B','mode']).any()
    for row in counts.itertuples():
        assert row.mode in ('direct','combined') and row.B in (0,1)
        assert row.n==row.hot+row.other_active+row.loss+row.open==96
        assert row.loss==sum(getattr(row,k) for k in a.LOSS)+row.cause_open
        assert row.open>=row.failed+row.stellar_encounter
        sample=original.get_group((row.group,row.age,row.B))
        for k in a.LOSS|{'failed','stellar_encounter'}:
            primary=(sample.status==k).sum()
            assert primary<=getattr(row,k)
            if row.mode=='direct': assert primary==getattr(row,k)
        for name,k in [('first_HJ','HJ'),('first_retro','retro_first'),
                       ('hot','HJ_at'),('loss','loss'),('retro_at','retro_at')]:
            table=tables[int(row.mode=='combined' and not name.startswith('first'))]
            contrast=table.loc[row.group,row.age,k]
            assert getattr(row,name)==(contrast.with_B if row.B else contrast.without)
            if k in ('HJ','retro_at'):
                miss=row.first_open if k=='HJ' else row.retro_at_open
                assert miss==(contrast.unknown1 if row.B else contrast.unknown0)
    return len(counts)


def verify_loss_history(folder):
    """Check the envelope using raw endpoints, then compare at every direct horizon."""
    series=a.read_table(folder/'loss_history.tsv')
    last=a.read_table(folder/'latest.tsv')
    contrasts=a.read_table(folder/'contrasts.tsv')
    counts=contrasts[contrasts.endpoint=='loss'].set_index(['group','subset','age'])
    parts=series.groupby(['group','subset','B'])
    assert parts.ngroups==len(a.SETTINGS)*4
    for (g,s,B),curve in parts:
        cases=last[(last.group==g)&(last.B==B)&((last.qc0>10)==(s=='qc0_gt10'))]
        assert curve.yr.is_monotonic_increasing and curve.yr.is_unique
        assert curve.yr.iloc[0]==0 and curve.yr.iloc[-1]==2_000_000
        assert curve.lower.is_monotonic_increasing and curve.upper_after.is_monotonic_increasing
        available=set(curve.yr)
        assert set(cases.loc[cases.yr<2_000_000,'yr'])<=available
        for t in a.AGES[:4]:
            assert t in available
        ends=cases.yr.to_numpy()
        terminal=cases.state.isin(a.LOSS).to_numpy()
        for row in curve.itertuples():
            n=np.count_nonzero((ends<=row.yr)&terminal)
            u=np.count_nonzero((ends<=row.yr)&~terminal&(ends<2_000_000))
            assert (n,u,len(cases))==(row.loss,row.open_after,row.pairs)
            assert math.isclose(row.lower,n/row.pairs)
            assert math.isclose(row.upper_after,(n+u)/row.pairs)
            if row.yr in a.AGES:
                direct=counts.loc[g,s,row.yr]
                assert n==(direct.with_B if B else direct.without)
                assert u==(direct.unknown1 if B else direct.unknown0)
    return len(series)


def verify_incidence(folder):
    """Recount draws without treating the four phase measurements as independent."""
    limits=a.read_table(folder/'incidence.tsv')
    assert len(limits)==60
    assert not limits.duplicated(['group','age','B','endpoint','mode']).any()
    direct=a.read_table(folder/'outcomes.tsv')
    combined=a.read_table(folder/'agreement_outcomes.tsv')
    for row in limits.itertuples():
        assert row.mode in ('direct','combined') and row.age==2_000_000
        v=direct if row.mode=='direct' else combined
        x=v[(v.group==row.group)&(v.age==row.age)&(v.B==row.B)]
        assert len(x)==96 and row.draws*row.phases_per_draw==len(x)
        positive=set(x.id[x[row.endpoint]==1])
        open_ids=set(x.id[x[row.endpoint].isna()])-positive
        negative=set(x.id)-positive-open_ids
        assert (len(positive),len(open_ids),len(negative))==(row.yes,row.unknown,row.no)
        assert len(set(x.id))==row.draws==sum([row.yes,row.no,row.unknown])
        p=row.upper95
        assert 0<p<=1
        if row.no==0:
            assert p==1
        else:
            # Complementary tail, evaluated by counting draws without an event.
            prob=math.fsum(math.comb(row.draws,k)*(1-p)**k*p**(row.draws-k)
                           for k in range(row.no))
            assert abs(prob-.95)<1.e-12
    return len(limits)


def verify_returns(folder):
    """Match every accepted split stop to a direct handoff and recheck physical terminations."""
    from continuation import load_split,read_bridges
    split=load_split(folder)
    bridges=read_bridges(folder,split)
    guards=split[split.reason.str.startswith('guard_')|(split.reason=='midpoint_failed')]
    ns=steps=physical=0
    for (g,j,n),x in bridges.items():
        for leg,s in x.groupby('leg'):
            ns+=1
            d=s.sort_values(['yr','steps'])
            begin=d[d.snapshot=='handoff'].iloc[0]
            last=d[d.snapshot=='latest'].iloc[0]
            assert begin.steps==0 and begin.state=='active'
            assert d.steps.is_monotonic_increasing and d.dmin.is_monotonic_decreasing
            assert d.rdis.nunique()==d.t_HJ.nunique()==1
            assert d.ias_warnings.eq(0).all() and (d.state!='failed').all()
            assert ((d[d.state=='active'].dmin>=begin.rdis)).all()
            assert len(guards[(guards.group==g)&(guards.j==j)&
                              (guards.resolution==n)&(guards.leg==leg)])==1
            steps+=int(last.steps)
            if last.state!='active':
                end=d[d.snapshot=='terminal'].iloc[0]
                assert end.state==last.state and end.yr==last.yr and end.reason=='terminal'
            if last.state in a.LOSS:
                physical+=1
                if last.state in ('impact_A','disruption_A'):
                    assert last.dmin<begin.rdis and np.isclose(last.t_dmin,last.yr,atol=1.e-6,rtol=0)
                if last.state=='escape':
                    assert last.t_wide100>=begin.yr
            for t in a.AGES:
                if begin.yr<t<last.yr or (t==last.yr and last.state=='active' and last.reason=='age'):
                    age=d[d.snapshot==f'age{t}'].iloc[0]
                    assert age.yr==t and age.state=='active'
    table=a.read_table(folder/'returns.tsv')
    assert not table.duplicated(['group','j','resolution','leg']).any()
    assert len(table)==len(guards) and (table.reason!='no_return').sum()==ns
    assert int(table.steps.sum())==steps and table.state.isin(a.LOSS).sum()==physical
    return dict(guards=len(guards),returns=ns,unfollowed=len(guards)-ns,
                direct_steps=steps,physical_losses=physical)


def verify_stability(folder):
    raw=a.read_table(folder/'stability_inputs.tsv')
    d=a.read_table(folder/'agreement_outcomes.tsv')
    table=a.read_table(folder/'stability_agreement.tsv')
    base=a.read_table(folder/'stability_contrasts.tsv').set_index(['group','age','subset','endpoint'])
    assert len(table)==3*4*d.groupby(['group','age']).ngroups
    assert not table.duplicated(['group','age','subset','endpoint']).any()
    subsets={}
    for pop,x in raw.groupby('population'):
        assert len(x)==192 and x.j.is_unique
        u=x.mc/(x.ma+x.mc)
        bound=x.ac*((.464-.380*u)+x.ec*((.586*u-.631)+x.ec*(.150-.198*u)))
        ok=bound>=3.
        grid=(u>=.1)&(u<=.9)&(x.ec>=0)&(x.ec<=.8)
        assert np.allclose(x.a_crit,bound,rtol=1.e-12,atol=1.e-12)
        assert ok.equals(x.passes) and grid.equals(x.on_grid)
        for label,cond in [('passes',ok),('fails',~ok),('passes_on_grid',ok&grid),
                           ('passes_qc0_gt10',ok&(x.qc0>10))]:
            subsets[pop=='replication',label]=set(x.j[cond])
    states=d.groupby(['group','age'])
    for r in table.itertuples():
        v=states.get_group((r.group,r.age))
        u=v[v.j.isin(subsets[r.group=='rep',r.subset])]
        assert r.pairs==len(u)//2 and r.draws==u.id.nunique()
        for b,count,unknown in [(0,r.without,r.unknown0),(1,r.with_B,r.unknown1)]:
            w=u[u.B==b][r.endpoint]
            assert len(w)==r.pairs and w.sum()==count and w.isna().sum()==unknown
        if r.endpoint!='retro_at':
            ref=base.loc[r.group,r.age,r.subset,r.endpoint]
            assert ref.pairs==r.pairs and ref.draws==r.draws
            assert ref.without<=r.without<=ref.without+ref.unknown0
            assert ref.with_B<=r.with_B<=ref.with_B+ref.unknown1
    return len(table)


def verify_host(folder):
    """Verify the separate host-only lag test against the Cartesian start and age records."""
    raw_files={name:h for h,name in (line.split() for line in (a.HERE/'results/host_raw.sha256').read_text().splitlines())}
    assert set(raw_files)=={'host16.tsv','host32.tsv','host16_local.tsv','host32_local.tsv','host_ias.tsv'}
    for name,h in raw_files.items():
        assert hashlib.sha256(gzip.decompress((folder/(name+'.gz')).read_bytes())).hexdigest()==h
    binaries=[]
    for n in (16,32):
        h,path=(a.HERE/f'results/conditional{n}.sha256').read_text().split()
        assert path==f'work/conditional/compact{n}' and len(h)==64
        binaries.append(h)
    assert binaries[0]==binaries[1]
    f=folder/'anchors/full_125_check.txt'
    raw=np.fromstring(f.read_text(),sep=' ')
    assert len(raw)==48 and raw[0]==125 and raw[1]==4
    parts=raw[10:42].reshape(4,8)
    mu=raw[3]*sum(parts[:2,0])
    pos,vel=(parts[1,2:]-parts[0,2:]).reshape(2,3)
    sma,ecc,_,h=endpoints.orbit(mu,pos,vel)
    initial=dict(a=sma,e=ecc,psi=endpoints.angle(h,raw[-6:-3]),
                 wA=np.linalg.norm(raw[-6:-3]),wb=np.linalg.norm(raw[-3:]))
    ref=a.read_table(folder/'host_ias.tsv.gz')
    n0=math.sqrt(mu/27.)
    assert abs(n0-raw[4])<1.e-13
    assert np.allclose(ref.tau_A*n0*2.e8,1.,atol=1.e-13,rtol=0)
    assert np.allclose(ref.tau_b*n0*2.e4,1.,atol=1.e-13,rtol=0)
    checks=a.read_table(folder/'host_check.tsv')
    states=a.read_table(folder/'host_states.tsv')
    rates=a.read_table(folder/'host_decay.tsv')
    control=a.read_table(folder/'decay_check.tsv')
    control=control[(control.group=='full')&(control.j==125)].set_index('resolution')
    assert len(states)==8 and not states.duplicated(['age','resolution','model']).any()
    assert set(states.model)=={'original','weak_host'} and set(states.age)=={1000000,2000000}
    assert len(rates)==2 and rates.j.eq(125).all()
    total=0
    for n in [16,32]:
        x=a.read_table(folder/f'host{n}.tsv.gz')
        total+=int(x.steps.iloc[-1])
        for z in (x.iloc[0],ref.iloc[0]):
            assert z.yr==raw[2]
            for name,v in initial.items():
                assert math.isclose(z[name],v,rel_tol=1.e-10,abs_tol=1.e-10),(n,name)
        d=checks[checks.resolution==n]
        assert len(d)==4 and d.passes.eq(1).all()
        for q in d.itertuples():
            left=x[np.isclose(x.yr,q.yr,rtol=0,atol=1.e-7)].iloc[-1]
            right=ref[np.isclose(ref.yr,q.yr,rtol=0,atol=1.e-7)].iloc[-1]
            assert abs(left.a/right.a-1)<.001 and abs(left.e-right.e)<.001
            assert abs(left.psi-right.psi)<.1
            assert math.isclose(abs(left.a/right.a-1),q.relative_delta_a,abs_tol=1.e-14)
        rate=rates[rates.resolution==n].iloc[0]
        assert math.isclose(control.loc[n].coefficient/10.,rate.coefficient,rel_tol=1.e-12,abs_tol=0)
        assert math.isclose(rate.tau_A_s,ref.tau_A.iloc[0]*31557600.,rel_tol=1.e-12)
        for r in states[states.resolution==n].itertuples():
            old=r.model=='original'
            assert math.isclose(r.tau_A_s,(10 if old else 1)*rate.tau_A_s,rel_tol=1.e-12)
            if old and r.age==2000000:
                assert r.outcome=='loss' and math.isnan(r.period_d)
                z=a.read_table(folder/f'bridgefull{n}_snapshots.tsv.gz')
                z=z[(z.j==125)&(z.snapshot=='terminal')].iloc[0]
                assert z.state=='disruption_A' and abs(z.yr-r.loss_yr)<1.e-6
                continue
            if not old:
                records=x[x.yr==r.age]
                if records.empty:
                    assert r.outcome=='open' and x.yr.max()<r.age and math.isnan(r.period_d)
                    continue
                q=records.iloc[-1]
                assert q.a==r.a and q.e==r.e and q.psi==r.psi_deg
            assert math.isclose(r.period_d,365.25*math.tau*math.sqrt(r.a**3/mu),rel_tol=1.e-12)
            assert (r.outcome=='hot')==(0<r.a<.1 and r.e<.1)
    cross=a.read_table(folder/'host_build_check.tsv')
    assert not cross.duplicated(['resolution','yr']).any()
    assert set(cross.resolution)=={16,32}
    equal_states=other_peaks=0
    for n,s in cross.groupby('resolution'):
        sites=[site for site in ('local','pi') if (folder/f'host{n}_{site}.tsv.gz').exists()]
        assert len(sites)==1
        def sampled(name):
            d=a.read_table(folder/name)
            assert d.j.eq(125).all() and d.resolution.eq(n).all()
            assert d.yr.is_monotonic_increasing and d.steps.is_monotonic_increasing
            # compact.c updates this statistic only in record(). Additional
            # wall-clock outputs differ between sites even at identical states.
            assert np.array_equal(d.dL_Lb.cummax(),d.max_dL_Lb)
            return d.drop_duplicates('yr',keep='last').set_index('yr')
        primary=sampled(f'host{n}.tsv.gz')
        other=sampled(f'host{n}_{sites[0]}.tsv.gz')
        pi,local=(primary,other) if sites[0]=='local' else (other,primary)
        assert {16:{848380.},32:{801320.,844500.}}[n]<=set(local.index[local.reason=='budget'])
        assert list(s.yr)==sorted(float('%.15g'%t) for t in set(pi.index)&set(local.index))
        times=sorted(set(pi.index)&set(local.index))
        keys=pi.columns.difference(['reason','cpu_s','max_dL_Lb'])
        assert set(keys)==set(local.columns)-{'reason','cpu_s','max_dL_Lb'}
        equal_states+=int(pi.loc[times,keys].eq(local.loc[times,keys]).all(axis=1).sum())
        other_peaks+=int((pi.loc[times,'max_dL_Lb']!=local.loc[times,'max_dL_Lb']).sum())
        for column,key in [('d_e','e'),('d_psi','psi'),('d_wA','wA'),('d_wb','wb'),('d_a','a')]:
            assert np.allclose(s[column],abs(pi.loc[times,key]-local.loc[times,key]),rtol=1.e-11,atol=1.e-14)
        assert np.allclose(s.relative_delta_a,s.d_a.to_numpy()/local.loc[times,'a'].to_numpy(),
                           rtol=1.e-11,atol=1.e-14)
        assert len(s)>1 and s.yr.max()-s.yr.min()>10000.
        assert np.array_equal(s.passes,((s.relative_delta_a<.001)&(s.d_e<.001)&
                                       (s.d_psi<.1)&(s.hot_pi==s.hot_local)).astype(int))
    return dict(reference_steps=int(ref.steps.iloc[-1]),split_steps=total,
                cross_build_checks=len(cross),cross_build_passes=int(cross.passes.sum()),
                cross_build_equal_states=equal_states,cross_build_different_sampled_peaks=other_peaks,
                comparisons=len(checks),age_records=len(states),
                local_classifications=sum(int((folder/f'host{n}_pi.tsv.gz').exists()) for n in [16,32]))


def verify_from_start(folder):
    """The new trial changes only A's lag. Keep the two builds distinct."""
    verify_lag_sources(json.loads((folder/'start_build.json').read_text()))
    z=a.read_table(folder/'start_comparison.tsv')
    assert len(z)==12 and not z.duplicated(['build','QA','eps','j']).any()
    assert set(z.j)=={124,125} and (z.B==z.j%2).all()
    assert z.ias_warnings.eq(0).all()
    assert (z.entry==(z.t_HJ>=0)).all() and (z.retro_entry==(z.psi_first>90.)).all()
    local=z[z.build=='local']
    other=z[z.build=='pi']
    assert len(local)==8 and len(other)==4 and other.QA.eq(1.e7).all()
    assert set(local.QA)=={1.e7,1.e8} and set(local.eps)==set(other.eps)=={1.e-8,1.e-10}
    assert np.allclose(z.tau_A_s*z.QA,(z.tau_A_s*z.QA).iloc[0],rtol=1.e-13)
    orig=a.read_table(folder/'draw65.tsv').set_index(['group','j'])
    direct=a.read_table(folder/'start_records.tsv.gz')
    reference={g:a.read_table(folder/(g+'_snapshots.tsv.gz')) for g in other.group.unique()}
    compared=agreed=0
    for r in other.itertuples():
        v=orig.loc[r.group,r.j]
        assert math.isclose(v.yr,r.observed_yr,abs_tol=1.e-6) and v.state==r.state
        assert v.t_HJ==r.t_HJ and v.eps==r.eps
        # The follow-up horizons differ. Compare the event row before either
        # post-entry pause. Without an event, compare the actual final state.
        q=local[(local.QA==1.e7)&(local.eps==r.eps)&(local.j==r.j)]
        assert len(q)==1
        q=q.iloc[0]
        left=reference[r.group]
        right=direct[direct.group==q.group]
        def snapshot(table,j,entry):
            key='first' if entry else 'latest'
            row=table[(table.j==j)&(table.snapshot==key)]
            assert len(row)==1
            return row.iloc[0].drop(['group','wall_s','cpu_s'])
        x=snapshot(left,r.j,r.entry)
        y=snapshot(right,r.j,q.entry)
        assert set(x.index)==set(y.index)
        equal=x.eq(y)
        compared+=1
        agreed+=int(equal.all())
        if r.j==125:
            assert equal.all(),list(equal.index[~equal])
    return dict(local_runs=len(local),local_ias_steps=int(local.steps.sum()),cluster_references=len(other),
                nonruntime_comparisons=compared,all_fields_equal=agreed)


def verify_lag_sources(meta):
    """Recompute all source digests for the two local stellar-lag builds offline."""
    src={k:(a.HERE/k).read_bytes() for k in ['model.h','direct.c','endpoints.c']}
    assert '-ffp-contract=off' in meta['flags'] and meta['compiler']
    hashes=meta['hashes']
    assert set(hashes)=={q+'/'+name for q in ['q7','q8'] for name in [*src,'direct','endpoints']}
    assert hashes['q7/direct']!=hashes['q8/direct']
    for path,s in src.items():
        assert hashlib.sha256(s).hexdigest()==hashes['q7/'+path]
        if path=='model.h':
            assert s.count(b'i?Qp:1e7')==1
            s=s.replace(b'i?Qp:1e7',b'i?Qp:1e8')
        if path=='direct.c':
            assert s.count(b'0x4850374941531501ULL')==1
            s=s.replace(b'0x4850374941531501ULL',b'0x4850374941531508ULL')
        assert hashlib.sha256(s).hexdigest()==hashes['q8/'+path]
    host=dict((p,h) for h,p in (x.split() for x in (a.HERE/'host.sha256').read_text().splitlines()))
    assert hashes['q8/model.h']==host['work/host/model.h']


def verify_local_build(meta):
    """Match the local checkpoint manifest to the inputs and fixed-body checks."""
    code={'work/'+k for k in ['direct','allmass/bridge','allmass/handoff','fixed3/compact','fixed4/compact']}
    files={'results/anchors/full_%03d_check.txt'%j for j in (13,110,111,147)}|{'inputs/states.txt'}
    assert set(meta)==files|code
    for f in files:
        assert digest(a.HERE/f)==meta[f],f
    log=(a.HERE/'results/fixed_bodies.txt').read_text().splitlines()
    tested={s.split()[1]:s.split()[0] for s in log if len(s.split())==2}
    for n in (3,4):
        key=f'work/fixed{n}/compact'
        assert meta[key]==tested[key]
    cases=[r.split() for r in log if r.startswith('All-mass agreement ')]
    assert len(cases)==8
    assert {(int(z[2]),int(z[3]),int(z[4]),int(z[5])) for z in cases}=={
        (j,3+j%2,n,24) for j in (13,110,111,147) for n in (16,32)}


def allocation(path):
    """Use final Slurm durations if available. Never infer an exit status from a limit."""
    jobs=account.jobs()
    with (a.HERE/'slurm/arguments.tsv').open() as f:
        args=list(csv.DictReader(f,delimiter='\t'))
    assert [r['job'] for r in args]==[r['job'] for r in jobs]
    charged,held=account.account(path)
    rows=list(csv.reader(path.read_text().splitlines(),delimiter='|'))
    expected={j['job']+suffix for j in jobs for suffix in account.expand(j['array'])}
    assert len(rows)==len(expected) and {r[0] for r in rows}==expected
    unfinished={}
    complete_seconds=0
    for r in rows:
        assert len(r)==10 and r[3]=='1' and r[4]==r[2] and r[6]=='0:0'
        assert 0<=int(r[2])<=int(r[5])*60
        when=datetime.fromisoformat(r[7])+timedelta(seconds=int(r[2]))
        if r[1]=='COMPLETED':
            assert datetime.fromisoformat(r[8])==when
            complete_seconds+=int(r[4])
        else:
            assert r[1]=='RUNNING' and r[8]=='Unknown'
            unfinished[r[0]]=(r[9],int(r[5]),when.isoformat())
    assert sum(int(r[2]) for r in rows)==charged
    upper=complete_seconds+sum(60*t[1] for t in unfinished.values())
    assert upper==charged+held<=account.LIMIT==300*3600
    out=dict(jobs=len(jobs),tasks=len(rows),completed_tasks=len(rows)-len(unfinished),
             allocation_upper_core_seconds=upper,allocation_upper_core_hours=round(upper/3600,6),
             cap_core_hours=300,final_accounting=not unfinished)
    if unfinished:
        out.update(unconfirmed_task_ids=sorted(unfinished),
                   elapsed_at_snapshot_core_seconds=charged,elapsed_at_snapshot_core_hours=round(charged/3600,6),
                   elapsed_core_seconds=None,elapsed_core_hours=None)
    else:
        assert held==0
        out.update(elapsed_core_seconds=charged,elapsed_core_hours=round(charged/3600,6))
    return out


def ledger(folder):
    out=allocation(folder/'sacct.psv')
    assert out['final_accounting'] and out['tasks']==out['completed_tasks']
    return out


def main(folder=a.RESULTS,write_checks=False):
    pairs=check_inputs()
    verify_local_build(json.loads((folder/'local_build.json').read_text()))
    report=verify_contrasts(folder)
    report['matched_pairs_at_2myr']=verify_paired_states(folder)
    report['earlier_figure_labels']=verify_earlier(folder)
    report.update(verify_events(folder,pairs))
    report['continuations']=verify_continuations(folder)
    report['candidates']=verify_candidates(folder,pairs)
    report['cascade_rows']=verify_cascade(folder)
    report['incidence_limits']=verify_incidence(folder)
    report['loss_history_times']=verify_loss_history(folder)
    report['census_rows']=verify_census(folder)
    report['guard_checks']=verify_returns(folder)
    report['stability_followup_rows']=verify_stability(folder)
    report['conditional_host']=verify_host(folder)
    report['host_from_start']=verify_from_start(folder)
    verified=endpoints.verify(folder,pairs,write=write_checks)
    report['cartesian_checks']={k:int(v) for k,v in verified.derived.value_counts().sort_index().items()}
    exits=endpoints.compare_exits(a.read_table(folder/'latest.tsv'),a.read_table(folder/'events.tsv.gz'),verified)
    path=folder/'wide_exits.tsv'
    if write_checks:
        a.save(exits,path)
    else:
        pd.testing.assert_frame_equal(exits,a.read_table(path),check_dtype=False,check_exact=False,
                                      rtol=1.e-10,atol=1.e-11)
    report['wide_exits']={k:int(v) for k,v in exits.last_state.value_counts().sort_index().items()}
    report.update(ledger(folder))
    print(json.dumps(report,indent=2))
    (folder/'audit.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    main()
