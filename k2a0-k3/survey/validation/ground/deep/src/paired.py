"""Pick two nights per line-separation window, then test losing a window or shifting dates."""
from itertools import combinations,product
import pandas as pd,numpy as np
d=pd.read_csv('results/window.csv');t=d.date_16UTC.values;sep=d.min_split.values
T=d.filter(regex='^triple').values.T;U=d.filter(regex='^two_pairs').values.T
D=(U[:,None,:]-T[None,:,:]).reshape(-1,len(d))
ok=np.flatnonzero(sep>=2)
blocks=np.split(ok,np.flatnonzero(np.diff(ok)>1)+1)
# Interior dates allow a common +1/-1 day change within each observing window.
choices=[list(combinations(a[1:-1],2)) for a in blocks]
seq=np.array(list(product(*choices))).reshape(-1,10)
def score(ix):
    z=D[:,ix];z-=z.mean(2,keepdims=True)
    x=ix-ix.mean(1,keepdims=True)
    z-=((z*x[None,:,:]).sum(2)/(x*x).sum(1))[:,:,None]*x[None,:,:]
    return np.linalg.norm(z,axis=2).min(0)
def worst(ix,step=2):
    return np.array([score(np.delete(ix,np.arange(i,i+step),axis=1)) for i in range(0,ix.shape[1],step)]).min(0)
b=worst(seq);i=np.lexsort((score(seq),b))[-1];q=seq[i]
print('pairs',len(seq),'min split',min(sep[q]),'metric',score(q[None,:]),'lose night',worst(q[None,:],1),'lose pair',b[i])
delta=np.repeat(np.array(list(product([-1,0,1],repeat=5))),2,axis=1)
alt=q[None,:]+delta
print('shift +/-1 day independently by window',len(alt),'min split',sep[alt].min(),'metric',min(score(alt)),'lose pair plus shifts',min(worst(alt)))
rows=pd.DataFrame(dict(date_16UTC=t[q],earliest_16UTC=t[q-1],latest_16UTC=t[q+1],min_split=sep[q],triple_lo=T[:,q].min(0),triple_hi=T[:,q].max(0),two_pairs_lo=U[:,q].min(0),two_pairs_hi=U[:,q].max(0)))
rows.to_csv('results/paired.csv',index=False)
print(rows.round(2).to_string(index=False))
pd.DataFrame(dict(choices=[' '.join(t[x]) for x in seq],nominal=score(seq),worst_drop_pair=b)).to_csv('results/pairs_tested.csv',index=False)
