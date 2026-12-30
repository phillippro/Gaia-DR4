"""Prespecified CRIRES predictions for still-private visits. Uses only public timestamps.
Also choose four 2027 dates robust to alternate velocity reductions. Validation
uses a separate integration for each reduction and fresh detector-noise trials.
"""
from forecast import *
import alternate as alt
from itertools import combinations
def models(t,rep,n,rng):
    out={}
    for name in ['null','C','CC','EC','E']:
        vec=mixdraw(name,rep,n,rng)
        y=project(np.r_[T,t],vec,name,rng)[:,len(T):]
        out[name]=y[:,:,2].copy(),vec[1][:,4].copy()
    for name in ['annual','short','long','halfyear']:
        a,j,_=synthetic_control(name,rep,t,n,rng)
        out[name]=a,j
    for i,(lab,ctl) in enumerate(alt.tests()):
        fname=F/('alternative_%02d.npz'%(rep*len(alt.tests())+i))
        with np.load(fname) as z:
            meta,x,g=[z[k][:n] for k in ('meta','x','g')]
        rv=motion(t-T[0],x,g,meta[:,13],meta[:,14],'E',True)
        wide,_,_=kepler(t,meta[:,:8])
        rv+=wide[:,:,2]*(1.-meta[:,10,None]/(MJ*meta[:,7,None]))
        out[lab+'_'+ctl]=(rv,x[:,4])
    return out
def optimize(t,train,possible):
    stats={k:covm(v,60.) for k,v in train.items()}
    methods=['E','pub21_offset','refined_offset','external0.9_offset','refined_atmos','external0.9_atmos']
    rivals=['EC','CC','annual','halfyear','null']
    def evaluate(u):
        i=sorted(u)
        if min(np.diff(t[i]))<8.:return -1.
        m={k:extract(stats[k],i) for k in methods+rivals}
        a=np.array([[affinity(m[k],m[h]) for h in rivals] for k in methods])
        # A declared design objective. Give the most difficult pipeline as much
        # weight as the average and require sensitivity to a second body.
        v=a@np.array([.28,.21,.21,.09,.21])
        return .5*v.min()+.5*v.mean()
    rng=np.random.default_rng(85214)
    best=-1.;sequence=None
    for _ in range(8):
        seq=list(rng.choice(possible,4,replace=False))
        for _ in range(10):
            old=evaluate(seq)
            for j in rng.permutation(4):
                seq.pop(j);seq.insert(j,max((evaluate(seq+[i]),i) for i in possible)[1])
            if evaluate(seq)<old+1.e-6:break
        if evaluate(seq)>best:sequence=sorted(seq);best=evaluate(seq)
    return sequence
def main():
    rng=np.random.default_rng(360803)
    archive=[r for r in read('future_spectra') if r['role']=='future']
    original=[r['calendar'] for r in read('schedule') if r['plan']=='immediate4' and r['model']=='E']
    pool=[r for r in read('site') if r['calendar']<'2027-06' and float(r['hours'])>2 and float(r['alt'])>45]
    source=[r for i,r in enumerate(pool) if (i%3==0 or r['calendar'] in original)]
    stamps=[dict(calendar=r['day'],mid_utc=r['mean_utc'],bjd=r['bjd'],berv=r['berv'],release=r['release_both']) for r in archive]+source
    t=column(stamps,'bjd')
    goal=[i for i in range(6,len(t)) if stamps[i]['calendar'] in original]
    assert len(goal)==4 and len(archive)==6
    tr=models(t,0,3072,rng)
    dates=optimize(t,tr,list(range(6,len(t))))
    print('selected',[stamps[i]['calendar'] for i in dates],flush=True)
    te=models(t,1,6144,rng)
    scenarios={'march_pair':[0,1],'april4':[0,1,2,3],'spring5':[0,1,2,3,4],'archive6':list(range(6)),'immediate4':goal,'stress4':dates}
    rows=[];metrics=[];priors={}
    for k,(rv,j) in te.items():
        # Store only contrasts so there is no spectrograph reference-frame dependence.
        priors[k]=np.column_stack([rv[:,:6]-rv[:,[0]],j]).astype(np.float32)
    np.savez_compressed(D/'future_contrasts.npz',**priors)
    for name,ids in scenarios.items():
        for idx,i in enumerate(ids):
            for k,(rv,j) in te.items():
                row=dict(plan=name,index=idx+1,model=k,day=stamps[i]['calendar'],bjd=t[i],mid=stamps[i]['mid_utc'],
                  release=stamps[i].get('release',''),berv=stamps[i]['berv'],relative_to=stamps[ids[0]]['calendar'])
                put(row,'delta',rv[:,i]-rv[:,ids[0]])
                rows.append(row)
        for sigma in [35.,60.,100.,150.]:
            st={k:extract(covm((v[:,ids],j),sigma),np.arange(len(ids))) for k,(v,j) in tr.items()}
            draw={k:v[:,ids]+np.hypot(sigma,j[:,None])*rng.normal(size=(len(v),len(ids))) for k,(v,j) in te.items()}
            # Annual or alias templates are the fits to the Hoy series. In a
            # stress test the orbital prediction alone changes extraction.
            for base in ['E','external0.9_offset','refined_offset','pub21_offset','external0.9_atmos','refined_atmos']:
                for other in ['null','annual','halfyear','CC','EC','short','long']:
                    score=lambda x:logpdf(x,st[base])-logpdf(x,st[other])
                    a=score(draw[base]);b=score(draw[other]);n=len(a)
                    sa=np.mean(a>0);sb=np.mean(b<0)
                    auc=(rankdata(np.r_[a,b])[:n].sum()-n*(n+1.)/2.)/(n*n)
                    metrics.append(dict(plan=name,base=base,other=other,sigma=sigma,n=n,sensitivity=sa,specificity=sb,balanced=.5*(sa+sb),
                        auc=auc,mc_error=.5*np.sqrt((sa*(1.-sa)+sb*(1.-sb))/n)))
    save('future_rv.csv',rows);save('future_validation.csv',metrics)
if __name__=='__main__':main()

