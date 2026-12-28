"""Recalibrate thresholds on the correlated nulls. Do not treat these as new discoveries."""
from likelihood import *
from recoveries import calibrate, summarize, rweight

def compare():
    rows,_,_,white,cuts=rbase()
    corr=load(R/'search_primary_corr.npz')
    for k in ('star','trial','group','p','a','q','ci','e','minimum'):np.testing.assert_array_equal(white[k],corr[k])
    red,cal=calibrate(corr,'primary_corr',cuts)
    save(R/'correlated_calibration.csv',cal)
    rv=read(R/'real_periods.csv')
    real=read(R/'search_observed_primary.csv')
    for a,b in zip(real,read(R/'search_observed_primary_corr.csv')):
        assert a['planet']==b['planet'] and a['host']==b['host']
        for k in ('rv_stat','gaia_stat','joint_stat','rv_p','joint_p','signal'):
            np.testing.assert_allclose(number(a[k]),number(b[k]),rtol=1e-5,equal_nan=True)
    real=[r for r in real if r['role']=='plot']
    details=[];recovered=[];results=[];stat=[]
    for tag,sim,lim in [('white',white,cuts),('correlated',corr,red)]:
        labels=np.array([t['primary'] for t in rows])[sim['star']]
        empty=sim['group']==0
        test=empty&(sim['trial']>=NNULL//2)
        thr=np.quantile(sim['signal'][empty&~test],.99)
        for survey in ['all','AAT','CLS','HARPS']:
            for label,field,cut in [('signal','signal',10.),('screen99','signal',thr),*[(k,k+'_stat',v) for k,v in lim.items()]]:
                ok=test&np.isfinite(sim[field])
                if survey!='all':ok&=labels==survey
                z=sim[field][ok]
                details.append(dict(noise=tag,survey=survey,criterion=label,threshold=cut,n=len(z),false_alarm=np.mean(z>cut)))
        for ch in ['rv','joint']:
            for eps in (.05,.20):
                inside=abs(arr(real,ch+'_p')/arr(real,'reference')-1.)<=eps
                stat.append(dict(noise_threshold=tag,channel=ch,tolerance=eps,known=len(real),
                     matches=int(np.sum(inside&(arr(real,ch+'_stat')>lim[ch])))))
        paired=(sim['group']==1)&(sim['minimum']>=.30)&(sim['minimum']<20.)
        zones={'all':paired,'jupiter':paired&(sim['q']>=.5)&(sim['q']<2.),
                       'heavy':paired&(sim['q']>=5)&(sim['q']<20.)}
        recovered+=summarize(sim,tag,lim,zones,rweight(sim['e']))[0]
        save(R/'noise_false_alarm.csv',details)
        save(R/'noise_recovery.csv',recovered)
        save(R/'noise_real.csv',stat)
        ga=Likelihood(gdata(draws=160))
        for response in ['signal','screen99','rv_05','joint_05','rv_20','joint_20']:
            t=Likelihood(rdata(response=response,correlated=(tag=='correlated'),limit99=thr,blocks=1,draws=192))
            for feat in ['fixed','small_grains','grown_grains']:
                fit=Joint(ga,t).template(feat)
                row=fit.report()
                row.update(noise=tag,response=response,nodes=len(t.data.selection),rv_doubling=Joint(t).delta(1.))
                results.append(row)
                print(tag,response,feat,*(round(row[k],3) for k in ('A','delta','doubling')),flush=True)
            save(R/'noise_sensitivity.csv',results)
if __name__=='__main__':compare()
