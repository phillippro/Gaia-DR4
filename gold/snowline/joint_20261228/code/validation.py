"""Hold out complete systems and their exposure. Local uncertainty and leave-survey-out transport."""
from inference import *
from scipy.stats import norm
import sys
FEATURES=[('fixed','planet'),('small_grains','planet'),('grown_grains','planet'),('inward','planet'),
        ('delay','planet'),('early','planet'),('fixed','heavy'),('fixed','jupiter'),('radius','planet')]
def crossvalidate():
    start=time.monotonic()
    terms=main_models(blocks=2,draws=160)
    rows=[];transfer=[];hold=[]
    for target in terms:target.template()
    # Reference models have identical parameter counts across test and training folds.
    halves=[[u.sub(h) for u in terms] for h in (0,1)]
    for h in (0,1):
        train=halves[1-h];test=halves[h]
        for k,(t,v) in enumerate(zip(train,test)):
            base=t.fit()
            ll0=v.calc(base.b,0.)[-1]
            noPeriod=Likelihood(t.data,'broad');noPeriodTest=Likelihood(v.data,'broad')
            val=noPeriodTest.calc(noPeriod.fit().b,0.)[-1]
            power=Likelihood(t.data,'power');powerTest=Likelihood(v.data,'power')
            other=powerTest.calc(power.fit().b,0.)[-1]
            hold.append(dict(holdout=h,survey=t.data.name,ntrain=t.n,ntest=v.n,smooth_minus_power=val-other,
                       period_minus_smooth=ll0-val,reference=ll0))
        for feat,band in FEATURES:
            for t in train+test:t.template(feat,band)
            keep=[1] if band=='jupiter' else [0,1]
            joint=Joint(*(train[k] for k in keep))
            peak=joint.best()
            for i in keep:
                tr=train[i];te=test[i]
                base=tr.fit()
                nll=te.calc(base.b,0.,True)
                own=Joint(tr).best()
                def compare(a):
                    test_diag=te.calc(tr.fit(a).b,a,True)
                    return test_diag['loglike']-nll['loglike'],test_diag
                gain,more=compare(peak)
                change=more['log_event']-nll['log_event']
                ids=np.unique(te.data.event.host,return_inverse=True)[1]
                tag=np.empty(te.n,int)
                tag[te.y]=ids
                byhost=np.bincount(tag,change)
                rows.append(dict(holdout=h,sample=tr.data.name,feature=feat,band=band,train_total=sum(t.n for t in joint.terms),
                       test=te.n,training_A=peak,predicted_gain=gain,mark_gain=change.sum(),exposure_gain=gain-change.sum(),
                       single_training_A=own,single_gain=compare(own)[0],doubling_gain=compare(1.)[0],
                       largest_abs_mark_change=max(abs(byhost)),largest_object=te.data.keys[np.argmax(abs(change))]))
            print('fold',h,feat,band,'gain',round(sum(r['predicted_gain'] for r in rows[-len(keep):]),3),
                'elapsed',round(time.monotonic()-start,1),flush=True)
            save(R/'held_out.csv',rows)
        save(R/'held_out_background.csv',hold)
    for feat,band in FEATURES:
        if band=='jupiter':continue
        for t in terms:t.template(feat,band)
        for fit,test in (terms,terms[::-1]):
            peak=Joint(fit).best()
            transfer.append(dict(feature=feat,band=band,from_survey=fit.data.name,to_survey=test.data.name,
                                 training_A=peak,profile_gain=Joint(test).delta(peak)))
    save(R/'transfer.csv',transfer)

def local():
    terms=main_models(blocks=1,draws=256)
    top=[];local=[];influence=[]
    for feat,band in FEATURES:
        for t in terms:
            if band=='jupiter' and t.data.name=='Gaia':continue
            t.template(feat,band)
            z=t.fit()
            val=t.calc(z.b,0.,True)
            positive=t.fit(1.)
            alt=t.calc(positive.b,1.,True)
            effect=alt['log_event']-val['log_event']
            row=dict(survey=t.data.name,feature=feat,band=band,slope=val['slope'],information=val['info'],
                 minimum_eigenvalue=val['min_eigen'],null_dark=sum(val['selection']),inferred_bg=sum(val['bg']))
            tag=np.empty(t.n,int)
            tag[t.y]=t.data.event.host
            labels,ids=np.unique(tag,return_inverse=True)
            score=val['efficient_mark']
            marks=np.bincount(ids,score)
            row.update(n_hosts=len(labels),raw_sd=np.sqrt(np.sum(marks**2)),largest_abs_mark=max(abs(marks)))
            z_eff=val['slope']/np.sqrt(val['info']) if val['info']>0. else np.nan
            row.update(local_z=z_eff,rms_score=np.sqrt(val['info']) if val['info']>0. else np.nan)
            local.append(row)
            contrib=rowsum(val['prob']*t.delta[:t.ne],t.y,t.n)
            for j,key in enumerate(t.data.keys):
                influence.append(dict(survey=t.data.name,feature=feat,band=band,object=key,host_index=tag[j],
                        probability_bg=val['bg'][j],feature_expectation=contrib[j],efficient_mark=score[j],doubling_mark=effect[j]))
            strength=np.bincount(ids,effect)
            for j in np.argsort(-abs(strength))[:5]:
                top.append(dict(survey=t.data.name,feature=feat,band=band,objects='|'.join(np.array(t.data.keys)[ids==j]),
                           doubling_mark=strength[j],efficient_mark=marks[j]))
        print('score',feat,band,flush=True)
    save(R/'influence.csv',influence);save(R/'largest_effects.csv',top);save(R/'local_scores.csv',local)
if __name__=='__main__':
    for j in sys.argv[1:] or ['crossvalidate','local']:dict(crossvalidate=crossvalidate,local=local)[j]()
