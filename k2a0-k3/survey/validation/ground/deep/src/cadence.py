"""Sensitivity of multi-date C-A velocity differences to the triple vs 2+2 hypothesis."""
from stkm import *
# A generic observing window. No assumptions about a specific telescope.
dates=[date(2027,4,15)+timedelta(days=i) for i in range(108)]
t=np.array([(d-date(2000,1,1)).days-17.5*365.25+4/24 for d in dates])
V=np.array([[predict(t,k,j)[0][:,:3] for j in range(-1,5)] for k in [3,22]])
T,U=V[:,:,:,2]
sep=np.minimum(abs(V[:,:,:,2]),abs(V[:,:,:,2]-V[:,:,:,1])).min(axis=(0,1))
pair=(U[None,:,:]-T[:,None,:]).reshape(-1,len(t))
def score(rows):
 z=pair[:,rows]
 return np.sqrt(np.maximum(0.,np.sum(z*z,axis=-1)-np.sum(z,axis=-1)**2/z.shape[-1])).min(axis=0)
out=pd.DataFrame(dict(date_16UTC=list(map(str,dates)),min_split=sep))
for label,z in [('triple',T),('two_pairs',U)]:
 for m,u in enumerate(z):out[label+str(m)]=u
out.to_csv('results/window.csv',index=False)
# Compare six-night patterns spaced by at least five days. Reject trials with poorly separated lines.
rng=np.random.default_rng(24352)
rows=[];detail=[]
for threshold in [0.,1.,2.,3.]:
 cand=np.flatnonzero(sep>=threshold)
 if len(cand)<6:continue
 trials=[]
 for r in range(40):
    test=np.sort(rng.choice(cand,(3000,6)),axis=1)
    test=test[(np.diff(test,axis=1)>=5).all(axis=1)]
    if len(test):trials.append(test)
 if not trials:continue
 trials=np.vstack(trials)
 scores=score(trials)
 chosen=trials[np.argmax(scores)].copy()
 for j in range(4):
    for a in range(6):
        tr=np.tile(chosen,(len(cand),1));tr[:,a]=cand
        tr=tr[(np.diff(tr,axis=1)>=5).all(axis=1)]
        chosen=tr[np.argmax(score(tr))]
 best=score(chosen)
 drop=np.array([score(np.delete(chosen,i)) for i in range(6)])
 rows.append(dict(threshold=threshold,n_available=len(cand),n_trials=len(trials),median=np.median(scores),score=best,required_sigma_for_3=best/3,worst_drop=min(drop),min_separation=min(sep[chosen]),dates=' '.join(str(dates[i]) for i in chosen)))
 for i in chosen:
    detail.append(dict(threshold=threshold,date_16UTC=dates[i],worst_split=sep[i],triple_lo=T[:,i].min(),triple_hi=T[:,i].max(),pairs_lo=U[:,i].min(),pairs_hi=U[:,i].max()))
print(pd.DataFrame(rows).round(3).to_string(index=False))
pd.DataFrame(rows).to_csv('results/cadence.csv',index=False)
pd.DataFrame(detail).to_csv('results/cadence_detail.csv',index=False)
