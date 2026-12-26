"""Evaluate the externally fixed partial offset on the 25 and 99 controls."""
from offset_training import *
from outer_archive import outer_stars
import packets
SEED=23122603

def star_draws(q):
    stg=(q.batch+'_'+q.side).to_numpy()
    ids=[np.flatnonzero(stg==k) for k in sorted(set(stg))]
    rng=np.random.default_rng(SEED)
    return np.column_stack([rng.choice(v,(st.BOOT,len(v))) for v in ids])
def reductions(tab,ix,calc):
    df=tab.iloc[ix]
    J=star_draws(df)
    # The first row is the original estimate. Pair each training draw
    # with one independent within-colour evaluation resample.
    def results(v):
        pt=v[0]
        joint=np.take_along_axis(v[1:],J,axis=1)
        return pt,joint,pt[J]
    pred,scaled=calc
    out=[]
    for name in ('fixed','free'):
        base=pred[name][:,ix]
        mix=pred['partial'][:,ix]
        p,b,e=results(base-mix)
        s,k,l=results(scaled[name][:,ix]-scaled['partial'][:,ix])
        q1,q2=st.interval(np.median(b,axis=1))
        h1,h2=st.interval(np.median(e,axis=1))
        m1,m2=st.interval(k.mean(axis=1))
        out.append(dict(reference=name,n=len(ix),improved=int((p>0).sum()),
                   median=np.median(p),joint_low=q1,joint_high=q2,eval_low=h1,eval_high=h2,
                   loss_gain=s.mean(),loss_low=m1,loss_high=m2,mean=np.mean(p),
                   median_ref=np.median(base[0]),median_mix=np.median(mix[0])))
    return out
def run():
    lock()
    p=st.original()
    train=eg.read('offset_training')
    draw=eg.read('offset_draws')
    tab=st.table('comparison_stars')
    # Expand local verified packets only when the individual CSV is missing.
    if any(not (UP/b/'cache'/(sid+'.csv')).exists()
           for b in ('observation','outer') for sid in st.table('roster',UP/b).query("status=='included'").source_id):
        packets.validate(expand=True)
    stars={s.sid:s for s in [p.stars[i] for i in p.test]+st.cohort()+outer_stars()}
    assert len(stars)==124 and set(stars).isdisjoint(set(train.source_id)|{st.TAU,st.BETA})
    held={k:make(v) for k,v in stars.items()}
    rows=[];stats=[]
    for m,key in enumerate(st.METHODS):
        ref=tab[tab.method==key].set_index('source_id')
        T=train[train.method==key]
        eg.check(ref.loc[T.source_id,'cv_visits'],T.cv_fixed)
        x=draw[draw.method==key].fraction.values
        b=st.coefs(m,'visits')
        assert len(x)==len(b)==10001
        df=ref.loc[list(stars)].reset_index()
        df.loc[df.tier=='screened_RV','tier']='screened'
        assert df.batch.value_counts().to_dict()=={'original':25,'adjacent':33,'outer':66}
        A=np.stack([moments(stars[k],held[k],m,b) for k in df.source_id],axis=1)
        xvals={'fixed':0.,'free':1.,'partial':x[:,None]}
        pred={name:np.sqrt(loss(A,z)) for name,z in xvals.items()}
        scale=normalize(A)
        scaled={name:loss(scale,z) for name,z in xvals.items()}
        eg.check(pred['fixed'][0],df.cv_visits)
        eg.check(scaled['fixed']+scaled['free'],1.)
        Q=df[['source_id','hip_id','batch','tier','side']].assign(method=key,fraction=x[0])
        for name,v in pred.items():Q['cv_'+name]=v[0]
        Q['gain_fixed']=Q.cv_fixed-Q.cv_partial
        Q['gain_free']=Q.cv_free-Q.cv_partial
        rows.append(Q)
        for sample,mask in [('original',df.batch=='original'),('adjacent',df.batch=='adjacent'),
                            ('outer',df.batch=='outer'),('new',df.batch!='original')]:
            for group in (['all','orbit','caution','screened','blue','red'] if sample=='new' else ['all']):
                ix=np.flatnonzero(mask&((group=='all')|(df.tier==group)|(df.side==group)))
                assert len(ix)>0
                for row in reductions(df,ix,(pred,scaled)):
                    stats.append(dict(method=key,fraction=x[0],sample=sample,group=group,**row))
        print(key,len(df),'stars',flush=True)
    eg.save('offset_controls',pd.concat(rows,ignore_index=True))
    eg.save('offset_tests',stats)
    print(pd.DataFrame(stats).query("group=='all'")[['method','sample','reference','improved','n','median','joint_low','joint_high','loss_gain','loss_low','loss_high']].round(4).to_string(index=False))
if __name__=='__main__':run()
