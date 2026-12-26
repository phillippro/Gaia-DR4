"""Apply the 58-star calibration and an optional residual offset to one star.

Starts from uncorrected signed along-scan visits, in microarcseconds. Default
is external calibration only. A target-level fit on these visits is in-sample.
For an independent prediction supply a training-only CCD reduction and the
group to omit. The two learned offset fractions are experimental.
"""
from pathlib import Path
import os,sys,csv,argparse
import numpy as np
R=Path(__file__).resolve().parent
UP=Path(os.environ.get('TAU_STUDY',R.parent/'independent_validation')).resolve()
sys.path.insert(0,str(UP))
from correct import correct,read_model,MODEL
PERIOD=385.2
COLS=['east','north','mu_e','mu_n','pf']
MODES=('external','partial','preserve','free')
def records(path):
    with Path(path).open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def fraction(mode,method):
    if mode in ('external','free'):return float(mode=='free')
    if mode not in ('partial','preserve'):raise ValueError('Invalid residual-offset rule')
    file='offset_point.tsv' if mode=='partial' else 'preserve_point.tsv'
    q,=[r for r in records(R/file) if r['method']==method and r['loss_stars']=='all']
    return float(q['fraction'])
def fit(X,y,use):
    b,_,rank,_=np.linalg.lstsq(X[use],y[use],rcond=None)
    if rank<X.shape[1]:raise ValueError('Rank-deficient astrometric design in training visits')
    return b
def apply(rows,method,mode='external',omit=None):
    if not rows:raise ValueError('Input has no visits')
    if len({r['source_id'] for r in rows})!=1:raise ValueError('Supply one star at a time')
    ids=[r['transit_id'] for r in rows]
    if len(set(ids))!=len(rows) or not all(ids):raise ValueError('Expected distinct nonempty transit IDs')
    if any('final_uas' in r or 'target_offset_uas' in r for r in rows):raise ValueError('Use uncorrected input')
    if not all(method in r for r in rows):raise ValueError('Missing raw AL column '+method)
    model=read_model(MODEL)
    base=[correct(r,model,method) for r in rows]
    use=np.ones(len(rows),dtype=bool) if omit is None else np.array([r['group']!=str(omit) for r in rows])
    if omit is not None and use.all():raise ValueError('Omitted group does not occur')
    X=np.array([[float(r[z]) for z in COLS] for r in rows])
    t=np.array([float(r['year_offset']) for r in rows])
    if not np.isfinite(X).all():raise ValueError('All astrometric columns must be finite')
    u=np.array([float(r['corrected_uas']) for r in base])
    frac=fraction(mode,method)
    design=X
    if mode=='preserve':
        phase=t*365.25*(2*np.pi/PERIOD)
        design=np.c_[X,X[:,:2]*np.cos(phase)[:,None],X[:,:2]*np.sin(phase)[:,None]]
    c=0. if mode=='external' else float(fit(np.c_[design,np.ones(len(t))],u,use)[-1])
    final=u-frac*c
    pred=X@fit(X,final,use)
    for i,r in enumerate(base):
        r.update(offset_rule=mode,star_used_to_learn_fraction=int(r['source_id'] in model['training_source_ids']),
                 offset_estimate_uas=c,fraction=frac,target_offset_uas=frac*c,
                 final_uas=final[i],fit5_uas=pred[i],residual5_uas=final[i]-pred[i],
                 fit_subset='all' if omit is None else 'training' if use[i] else 'omitted')
    return base
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('visits',type=Path)
    parser.add_argument('--method',choices=['median','weighted'],default='median')
    parser.add_argument('--mode',choices=MODES,default='external')
    parser.add_argument('--omit-group',help='Omit a group in the target-level fits only')
    opts=parser.parse_args()
    try:out=apply(records(opts.visits),opts.method,opts.mode,opts.omit_group)
    except (OSError,ValueError,KeyError,TypeError,np.linalg.LinAlgError) as exc:parser.error(str(exc))
    writer=csv.DictWriter(sys.stdout,fieldnames=list(out[0]),delimiter='\t',lineterminator='\n')
    writer.writeheader()
    writer.writerows(out)
if __name__=='__main__':main()
