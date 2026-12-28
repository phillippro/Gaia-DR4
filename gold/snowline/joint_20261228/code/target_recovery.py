"""Conditional recovery of the reference companions. Never used as independent detection probabilities."""
from search import *
from recoveries import LABELS
from intact import limits

def run():
    st=Store()
    ma=read(R/'masses.csv');a=load(R/'mass_samples.npz')
    n=128
    v=by(select_periods(),'planet')
    actual=by([r for r in read(R/'search_observed_primary.csv') if r['role']=='plot'],'planet')
    summ=[];start=time.monotonic()
    for r in ma:
        if r['role']!='plot':continue
        i=int(r['star']);name=r['planet'];g=rng('conditional-power',name)
        truth=a['adopted'][int(r['key'])].astype(float)
        p,q,aa,m,e,b,ci,node,k,w,phase=truth[:,g.permutation(len(truth[0]))[:n]]
        d=np.column_stack((p,e,w,phase,ci,q,node,aa,np.ones(n)))
        sky=st.gaia(i)
        assert sky is not None
        data=st.rvdata(i)
        t=data['day'];s=np.hypot(data['err'],float(st.cal[i]['jitter']))
        off,_=rvdesign(t,data['ch'],data['activity'])
        # Same orbit, noise seed and stellar-mass draw for all searches. Only the noise process changes.
        for noise in ['independent','correlated']:
            corr=noise=='correlated';lim=limits('primary',corr)
            Y,H=simulate(d,m,t,s,sky,i,9212,'one',corr)
            z=find(t,s,off,Y,sky,H,grid())
            rec=dict(planet=name,host=r['host'],primary=r['survey'],noise=noise,trial_draws=n,method=r['method'],
                  period=actual[name]['reference'],p50=np.median(p),mass50=np.median(q),neighbours=int(r['system_multiplicity'])-1,
                  predicted_signal=np.mean(z['signal']>10),observed_signal=v[name]['rv_signal'])
            for chan in LABELS:
                pred=z[chan+'_stat']>lim[chan]
                obs=number(actual[name][chan+'_stat'])>lim[chan]
                for tag,tol in [('05',.05),('20',.20)]:
                    rec[chan+'_predicted_'+tag]=np.mean(pred&(abs(z[chan+'_p']/p-1)<tol))
                    rec[chan+'_predicted_reference_'+tag]=np.mean(pred&(abs(z[chan+'_p']/float(rec['period'])-1)<tol))
                    rec[chan+'_observed_'+tag]=int(obs and abs(number(actual[name][chan+'_p'])/float(rec['period'])-1)<tol)
            summ.append(rec)
        if len(summ)%40==0:print(len(summ)//2,'orbits',round(time.monotonic()-start,1),flush=True)
    save(R/'reference_trials.csv',summ)
    out=[]
    for tag in ['independent','correlated']:
        obs=[t for t in summ if t['noise']==tag]
        for name,sel in [('all',obs),('one',[t for t in obs if not t['neighbours']]),('several',[t for t in obs if t['neighbours']]),
              ('inclination',[t for t in obs if t['method']=='inclination_fit']),('fallback',[t for t in obs if t['method']!='inclination_fit']),
              ('over3000',[t for t in obs if float(t['period'])>3000]),('at_most3000',[t for t in obs if float(t['period'])<=3000])]:
            h,id0=np.unique([r['host'] for r in sel],return_inverse=True)
            for ch in LABELS:
                for tol in ['05','20']:
                    raw=arr(sel,ch+'_predicted_'+tol)
                    ref=arr(sel,ch+'_predicted_reference_'+tol)
                    found=arr(sel,ch+'_observed_'+tol)
                    residual=found-ref
                    se=np.linalg.norm(np.bincount(id0,weights=residual-residual.mean()))*np.sqrt(len(h)/(len(h)-1))
                    row=dict(noise=tag,group=name,channel=ch,tolerance=float(tol)/100.,n=len(sel),hosts=len(h),predicted_true=raw.sum(),
                           predicted_reference=ref.sum(),observed=int(found.sum()),gap=sum(residual),host_se_counts=se)
                    out.append(row)
                    if name=='all' and ch!='gaia' and tol=='05':print(row,flush=True)
    save(R/'reference_summary.csv',out)
def select_periods():return [r for r in read(R/'real_periods.csv') if r['role']=='plot']
if __name__=='__main__':run()
