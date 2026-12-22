"""Blind prediction: python predict.py file.json results.csv
Input is a dictionary keyed by decimal source_id. For schema see README.
Only the five epoch columns and the uncertainty calibration are consumed.
"""
from pathlib import Path
import argparse,sys
p=argparse.ArgumentParser()
p.add_argument('input',type=Path);p.add_argument('output',type=Path)
args=p.parse_args()
src=args.input.resolve();dest=args.output.resolve()
if src==dest:raise ValueError('Use separate input and output paths')
import run as R
from run import np,json,csv
def peaks(period,power):
    # Local maxima incl. endpoints, avoiding candidates within 5% of stronger peaks.
    good=(power>=np.r_[-np.inf,power[:-1]]) & (power>=np.r_[power[1:],-np.inf])
    out=[]
    for j in np.argsort(-power):
        if good[j] and all(abs(period[j]/period[m]-1)>.05 for m in out):out.append(j)
        if len(out)==5:break
    return out
def main():
    model=R.classifier()
    with np.load('training.npz',allow_pickle=False) as train:
        model.fit(train['X'],train['y']); maxpeak=train['X'][:,4].max()
    cut=float(next(d for d in csv.DictReader(open('metrics.csv')) if d['method']=='ml')['threshold_val'])
    rows=[]; errors=[]
    for sid,d in json.loads(src.read_text()).items():
        try:
            e=d['epochs']
            k=float(d.get('summary',{}).get('k',d.get('fit',{}).get('k',float('nan'))))
            a=np.column_stack([e[n] for n in ['t_ast_yr','psi','plx_factor','ast_err','ast_obs']]).astype(float)
            a[:,3]*=k
            if not np.isfinite(a).all() or np.any(a[:,3]<=0):raise ValueError('missing or nonfinite observations, uncertainty or k')
            if len(a)<15 or np.ptp(a[:,0])<1:raise ValueError('insufficient epochs or span')
            X,pp,raw,clean=R.feats(a,a[:,4,None],profiles=True)
            score=model.predict_proba(X)[0]
            row=dict(source_id=sid,n=len(a),k=k,ml_null=score[0],ml_scan=score[1],ml_orbit=score[2],accepted=int(score[2]>=cut),outside_train_peak=int(X[0,4]>maxpeak),chi5nu=X[0,0],scan_gain=X[0,2])
            for tag,vals in [('raw',raw[:,0]),('clean',clean[:,0])]:
                peaks5=peaks(pp,vals)
                for i in range(5):
                    row[f'{tag}_P{i+1}']=pp[peaks5[i]] if i<len(peaks5) else ''
                    row[f'{tag}_gain{i+1}']=vals[peaks5[i]] if i<len(peaks5) else ''
            rows.append(row)
        except Exception as exc:errors.append(dict(source_id=sid,error=str(exc)))
    if errors:R.write(str(dest)+'.errors.csv',errors)
    if not rows:raise RuntimeError('No valid sources. See error log.')
    R.write(dest,rows);print('OK',len(rows),'skipped',len(errors),'ML cut',cut,'accepted',sum(r['accepted'] for r in rows))
if __name__=='__main__':main()
