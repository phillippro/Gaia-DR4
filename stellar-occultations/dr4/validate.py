"""Offline consistency checks, injection replay and conditional uncertainty."""
from pathlib import Path
import argparse, json, tempfile
import numpy as np,pandas as pd
from scipy.stats import beta,binomtest
from stellar_epoch import calibrate

def wilson(k,n):
    if n<1:return None
    c=binomtest(int(k),int(n)).proportion_ci(confidence_level=.95,method='wilson')
    return [float(c.low),float(c.high)]

def counts(g):
    t=g[g.testable==True]
    stats=dict(targets=len(g),data=int((g.status!='incomplete').sum()),coincident=int((g.nearby==1).sum()),
               shared=int(g.shared.sum()),scored=len(t))
    for key in ('single','pair','single_image','pair_image'):
        k=int((t[key]==True).sum()) if key in t else 0
        stats[key]=[k,len(t),wilson(k,len(t))]
    return stats

def run(root,replay):
    audit=json.loads((root/'audit.json').read_text())
    n=audit['totals']['queries']
    assert n>=1000000 and audit['totals']['files']==audit['totals']['expected_files']
    assert n==sum(row['queries'] for row in audit['batches'])
    g=pd.read_csv(root/'audit_events.csv',dtype={'sso_transit':str,'stellar_transit':str})
    e=pd.read_csv(root/'external.csv',dtype={'transit_id':str})
    assert e.jpl_status.eq('ok').all()
    assert set(e.star)==set(g[g.route!='control'].star)
    assert g.star.is_unique
    results={mode:counts(sub) for mode,sub in g.groupby('route')}
    z=g.query("route=='control'")
    a=g.query("route=='A'")
    assert set(z.shift_mas)=={-1500,1500}
    results['sky']=dict(positive=int((z.shift_mas>0).sum()),negative=int((z.shift_mas<0).sum()),
                       null_per_million=1e6*len(z)/(n*2),main_per_million=1e6*len(a)/n,
                       ratio=2*len(a)/len(z))
    results['time_shift']={}
    for group in ['A','control']:
        w=g[g.route==group]
        for key in ['single','pair','single_image','pair_image']:
            cols=[key+'_early',key+'_late']
            if not set(cols).issubset(w.columns):continue
            kc=int((w[cols]==True).to_numpy().sum())
            m=int((w[['testable_early','testable_late']]==True).to_numpy().sum())
            results['time_shift'][group+'_'+key]=[kc,m]
    with np.load(root/'noise.npz') as arr: d={key:arr[key] for key in arr}
    r=pd.read_csv(root/'recovery.csv')
    assert len(r)==15 and (r.single_image<=r.single).all() and (r.pair_image<=r.pair).all()
    controls=pd.read_csv(root/'controls.csv')
    nt=len(d['star'])
    assert len(controls)==5*nt and (d['usable'].sum(axis=1)>=6).all()
    assert len(set(zip(d['star'][:,0],d['transit'][:,0])))==nt
    results['noise']=dict(transits=nt,stars=int(len(np.unique(d['star'][:,0]))),samples=int(d['usable'].sum()),
                            injections=int(r.trials.sum()))
    sham=controls[controls.duration==3]
    results['sham']={k:[int(sham[k].sum()),nt,wilson(sham[k].sum(),nt)] for k in ['single','pair','single_image','pair_image']}
    if replay:
        with tempfile.TemporaryDirectory() as dr:
            calibrate(d,Path(dr),int(r.trials.iloc[0]),20261222)
            pd.testing.assert_frame_equal(r,pd.read_csv(Path(dr)/'recovery.csv'))
            pd.testing.assert_frame_equal(controls,pd.read_csv(Path(dr)/'controls.csv'))
    (root/'summary.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=1))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--results',type=Path,default=Path('results'))
    p.add_argument('--replay',action='store_true')
    o=p.parse_args()
    run(o.results,o.replay)
