"""Blocked predictive checks on seasonal folds with relearned spectroscopy.

For each velocity/response model, compare the conditional densities through
their full-minus-training log evidence. The template, profile basis, retained
segments, velocity covariance and response priors are matched WITHIN a fold.
The zero point, A companion and noise identity are marginalized, never
selected from held data. No multiplication across the overlapping splits.
"""
from profile_view import index,H
from robust_summary import *
import numpy as np
def surface():
    rows=stack('spectral/profiles/reserved_fits_*.csv')
    info=read('spectral/epochs.csv')
    full=[];tests=[]
    for fold,idx in enumerate([11,9,2],1):
        q=[r for r in rows if int(r['fold'])==fold]
        assert len(q)==2
        a,b=q
        assert int(b['n'])==22 and int(a['n'])==22-idx and a['segments']==b['segments']
        learn=np.load(H/f'fit_learn{fold}.npz')
        z=np.load(H/f'fit_reserved{fold}.npz')
        tr=np.isin(z['T'],learn['T']);test=~tr
        assert np.all([test[j]==(int(info[i]['season'])==fold) for j,i in enumerate(z['T'])])
        # Descriptive shifts anchored to each fold's training mean.
        W=z['Q'];u=len(W)
        W=W-W[:,tr].mean(axis=1)[:,None]
        A=np.kron(np.eye(3),W.T)
        y=(A@z['v'].ravel()).reshape(3,-1)*1000.
        C=A@z['C']@A.T*1.e6
        assert min(np.linalg.eigvalsh(C))>-.00001
        for j in np.where(test)[0]:
            i=int(z['T'][j])
            k=np.arange(3)*len(tr)+j
            se=np.sqrt(np.diag(C)[k])
            full.append(dict(season=fold,ix=i,date=info[i]['date'],BERV=info[i]['BERV'],training=tr.sum(),
                segments=a['segments'],velocity=y[0,j],even=y[1,j],odd=y[2,j],
                sigma_v=se[0],sigma_even=se[1],sigma_odd=se[2],corr_noise=C[k[0],k[2]]/se[0]/se[2]))
        r=np.corrcoef(y[0,test],y[2,test])[0,1] if idx>2 else ''
        tests.append(dict(fold=fold,n_train=tr.sum(),n_test=test.sum(),segments=a['segments'],
               n_seg_obs=int(b['shifts'])-int(a['shifts']),train_r=a['r'],all_r=b['r'],held_r=r,
               v_range=np.ptp(y[0,test]),odd_range=np.ptp(y[2,test])))
    assert len({q['ix'] for q in full})==len(full)==22
    summary('cd_relearned_nights',full)
    summary('cd_relearned_folds',tests)
    return tests
def predict(tests):
    if not (H/'odds_reserved.csv').is_file():return
    odds=index(read(H/'odds_reserved.csv'),'case law rep')
    post=index(read(H/'posterior_reserved.csv'),'case law satellite')
    pairs=sorted(set(k[1:] for k in odds))
    rows=[];fits=[]
    for s in tests:
        fold=s['fold']
        for law,rep in pairs:
            q={};out=dict(fold=fold,law=law,rep=rep)
            for res in ('fixed','joint'):
                a=odds[f'learn{fold}-{res}',law,rep]
                b=odds[f'reserved{fold}-{res}',law,rep]
                assert a['profile']=='learn'+str(fold) and b['profile']=='reserved'+str(fold)
                assert a['even']==b['even'] and a['odd']==b['odd']
                for f in ['null','sat','sum','mixed','B0','ABA']:
                    q[res,f]=float(b['ln_'+f])-float(a['ln_'+f])
                out[res+'_train']=float(a['mixed']);out[res+'_all']=float(b['mixed'])
                out[res+'_predict']=exp(q[res,'mixed'])
                out[res+'_predict_B0']=exp(q[res,'B0']);out[res+'_predict_ABA']=exp(q[res,'ABA'])
                out[res+'_prior_ess']=float(a['min_ess']);out[res+'_all_ess']=float(b['min_ess'])
            for k,r in [('null','sat'),('sum','sum'),('null','null'),('sat','sat')]:
                z=q['joint',k]-q['fixed',r]
                out['ln_joint_'+k+'_vs_fixed_'+r]=z
                out['joint_'+k+'_vs_fixed_'+r]=exp(z)
            if rep=='mix' and law=='mix':
                h=post[f'learn{fold}-joint','mix','0']
                fits.append(dict(**s,**{k:v for k,v in out.items() if k!='fold'},
                    **{k:h[k] for k in ('slopeEven50','slopeOdd16','slopeOdd50','slopeOdd84')}))
            rows.append(out)
    for f in fits:
        g=[q for q in rows if q['fold']==f['fold'] and q['rep']!='mix' and q['law']=='mix']
        assert len(g)>=2
        for name in ['joint_null_vs_fixed_sat','joint_sum_vs_fixed_sum','fixed_predict','joint_predict']:
            f[name+'_rep_min']=min(floats(g,name));f[name+'_rep_max']=max(floats(g,name))
    summary('cd_relearned_predictions',fits)
    summary('cd_relearned_repeats',rows)
if __name__=='__main__':predict(surface())

