"""Compare outcomes of the same phase across four settings without pooling or voting."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
from analyse import RESULTS, initial, read_table, save

MODELS=['main','tight','weak','full']
EVENTS=['c10','c_before_e40','c_before_e90','e90','q03','flip','HJ','retro_first',
        'disrupted','escaped','loss','HJ_at','retro_at']


def categories(s):
    """A mix of known Y and N is enough to establish a change even if another result is missing."""
    assert s.str.fullmatch(r'[YN?]{4}').all()
    yes=s.str.contains('Y')
    no=s.str.contains('N')
    missing=s.str.contains('?',regex=False)
    all_yes=s=='YYYY'
    all_no=s=='NNNN'
    mixed=yes&no
    unresolved=missing&~mixed
    assert (sum(x.astype(int) for x in [all_yes,all_no,mixed,unresolved])==1).all()
    return dict(n=len(s),all_yes=all_yes.sum(),all_no=all_no.sum(),mixed=mixed.sum(),
                unresolved=unresolved.sum(),any_yes=yes.sum(),any_missing=missing.sum())


def patterns(d,name):
    # Pivot by branch ID before assembling the string. Never assume file order.
    v=d.pivot(index='j',columns='group',values=name)
    v=v.loc[range(192),MODELS]
    assert v.isin([0.,1.]).to_numpy().sum()+v.isna().to_numpy().sum()==v.size
    return pd.Series([''.join('?' if np.isnan(z) else 'Y' if z else 'N' for z in row)
                      for row in v.to_numpy()],index=v.index)


def time_spans(data,flags):
    """Compare the two stages on the same branches, conditional on both occurring."""
    result={}
    for prefix,models in [('precision',MODELS[:2]),('all',MODELS)]:
        mask=flags.fillna('').str.startswith('Y'*len(models))
        for event in ('c10','e40','e90'):
            pivot=data.pivot(index='j',columns='group',values='t_'+event).loc[flags.index,models]
            measured=pivot.loc[mask]
            assert measured.ge(0).all().all() and np.isfinite(measured.to_numpy()).all()
            span=measured.max(axis=1)-measured.min(axis=1)
            result[prefix+'_'+event+'_span_yr']=span.reindex(flags.index)
    return pd.DataFrame(result)


def run(folder=RESULTS):
    tables=[]
    summary=[]
    direct=read_table(folder/'outcomes.tsv')
    agreed=read_table(folder/'agreement_outcomes.tsv')
    for t in (1_000_000,2_000_000):
        result=initial().copy()
        result.insert(0,'age',t)
        endpoints=[]
        for table,names,prefix in [(direct,EVENTS,''),(agreed,['loss','HJ_at','retro_at'],'combined_')]:
            d=table[(table.age==t)&table.group.isin(MODELS)]
            assert len(d)==192*4
            keys=result.set_index('j').loc[d.j]
            assert np.array_equal(keys[['id','phase','B']],d[['id','phase','B']])
            assert np.allclose(keys.qc0,d.qc0)
            for name in names:
                col=prefix+name
                result[col]=patterns(d,name)
                if name.startswith('c'):
                    result.loc[result.qc0<=10,col]=''
                endpoints.append(col)
        for B,branch in result.groupby('B'):
            for subset,rows in [('all',branch),('qc0_gt10',branch[branch.qc0>10]),
                                ('qc0_le10',branch[branch.qc0<=10])]:
                for name in endpoints:
                    if name in ['c10','c_before_e40','c_before_e90'] and subset!='qc0_gt10': continue
                    summary.append(dict(age=t,B=B,subset=subset,endpoint=name,**categories(rows[name])))
        selection=direct[(direct.age==t)&direct.group.isin(MODELS)]
        spans=time_spans(selection,result.set_index('j').c_before_e90)
        tables.append(result.join(spans,on='j',validate='one_to_one'))
    save(pd.concat(tables,ignore_index=True),folder/'setting_patterns.tsv')
    save(pd.DataFrame(summary),folder/'setting_counts.tsv')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--folder',type=Path,default=RESULTS)
    run(p.parse_args().folder)
