from infer import *
from scipy.special import logsumexp
A=response(split=0)[rankmask];B=response(split=1)[rankmask]
rng=np.random.default_rng(94123)
# compress quadrature by stratifying the prior proposal for quick replicated checks
T=theta[::1][:4096]
n=500
rows=[]
for truth in [.15,.35,.55]:
    mix=np.array([.82,.144*truth,.144*(1-truth),.036*truth,.036*(1-truth)])
    prob=np.einsum('t,ntk->nk',mix,B)
    y=(rng.random((n,len(A),1))>prob.cumsum(1)[None,:,:]).sum(2)
    mat=np.log(np.maximum(np.einsum('qt,ntk->qnk',T,A),1e-200))
    ll=mat.reshape(len(T),-1)@np.eye(5)[y].reshape(n,-1).T+corr[:len(T),None]
    ix=np.argsort(rank[:len(T)])
    w=np.exp(ll[ix]-logsumexp(ll,axis=0)).cumsum(0)
    lo,med,hi=[rank[ix[np.argmax(w>=p,axis=0)]] for p in [.025,.5,.975]]
    rows.append([truth,n,np.median(med),np.mean((lo<=truth)&(hi>=truth)),np.mean(med-truth)])
pd.DataFrame(rows,columns=['truth','surveys','median','coverage','bias']).to_csv('checks.csv',index=False)
print(rows)
z=d[d.name.isin(s.index[rankmask])]
print('null',z[z.state==0].trigger.mean())
print('counts',s[rankmask][['nr','ng','nh']].sum())
print('solar',read('solar8').set_index('name').loc[s.index[rankmask]].sum())
print('triggers',sum((s.cat==0)&rankmask))
