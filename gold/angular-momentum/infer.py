import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import pandas as pd,numpy as np
from scipy.stats import qmc
from scipy.special import betaincinv
def read(f):return pd.read_csv(f+'.csv',dtype={'name':str,'source_id':str})
s=read('observations').set_index('name')
d=pd.read_parquet('sim.parquet')
assert len(d)==490*1280 and s.index.is_unique
fit=read('../earth-jupiter/results/masses').query("fit=='nom'").set_index(['name','idx'])
flex=read('../earth-jupiter/results/flexible_orbits').rename(columns={'j':'idx'}).set_index(['name','idx'])
for k in ['m16','m50','m84','a','e']:fit.loc[flex.index,k]=flex[k if k.startswith('m') else k+'50']
assert all(s.loc[i,'hit'+str(j)]==z.period_hit for (i,j),z in fit.iterrows())
def j(M,m,a,e):
    q=m/1047.35/M
    return q/(1+q)**2*np.sqrt(1.3271244e20*M*(1+q)*a*149597870700*(1-e**2))
J=j(1,1,5.204,.0489)
d['j0']=j(d.M,d.m0,d.a0,d.e0)/J;d['j1']=j(d.M,d.m1,d.a1,d.e1)/J
print('J',J,'counts',s[['ng','nr','nh']].sum().values)
usable=s.index!='33636'
solar=s.M.between(.9,1.1)
rankmask=solar&usable
for b in [solar,s.M>0]:
 z=d[d.name.isin(s.index[b])]
 print('sample',b.sum(),'null',z[z.state==0].trigger.mean(), 'JS',z[z.state==4].rec.value_counts(normalize=True).to_dict())
z=d[(d.state>0)&(d.state<4)].copy()
idx=s.index.get_indexer(z.name);pair=(z.state.values==3).astype(int)
total=(z.j0+z.j1).values
def obs(cut=1,mass='m50',screen='period_hit',confirmed=False):
 t=fit.reset_index().join(s.M,on='name')
 t=t[(t[screen]==1)&(t[mass]>=.3)&(t[mass]<13)&(t.a>=1)&(t.a<8)]
 if confirmed:t=t[t.flag=='K']
 t['retained']=t.name!='33636'
 t['ratio']=j(t.M,t[mass],t.a,t.e)/J
 if mass=='m50' and screen=='period_hit' and not confirmed and cut==1:t.to_csv('hosts.csv',index=False)
 v=t.groupby('name').ratio.agg(['sum','size']).reindex(s.index).fillna(0)
 return (v['size']*2-(v['sum']<cut)*(v['size']>0)).values.astype(int)
def response(cut=1,tilt=0,screen='rec',split=None):
 rec=z[screen].values
 det=z.j0.values*(rec%2)+z.j1.values*(rec//2)
 true=1+2*pair+(total>=cut)
 outcome=2*((rec%2)+(rec//2))-((det<cut)&(rec>0))
 w=(np.maximum(z.m0.values,.00001)**(z.m0.values>0)*np.maximum(z.m1.values,.00001)**(z.m1.values>0))**tilt
 if split is not None:w*=np.arange(len(w))%2==split
 R=np.bincount(idx*25+true*5+outcome,weights=w,minlength=len(s)*25).reshape(-1,5,5)
 R[:,0,0]=1
 if split is not None:
    for k in range(1,5):
        miss=R[:,k,:].sum(1)==0
        R[miss,k,:]=R[:,k,:].mean(0)
 assert R.sum(2).min()>0
 return R/R.sum(2,keepdims=True)
# uniform priors on host fraction, pair fraction, and below-threshold shares within singles and pairs
u=qmc.Sobol(4,scramble=True,seed=3377).random_base2(15)
h,b,l,r=u.T.copy();h=betaincinv(3,15,h);b=betaincinv(1,2,b)
theta=np.array([1-h,h*(1-b)*l,h*(1-b)*(1-l),h*b*r,h*b*(1-r)]).T
corr=-2*np.log(h)-14*np.log1p(-h)-np.log1p(-b)
rank=(1-b)*l+b*r
order=rank.argsort()
def post(A,y):
    K=A[np.arange(len(y)),:,y]
    assert K.max(1).min()>0
    logw=corr.copy()
    for i in range(0,len(K),50):logw+=np.log(np.maximum(theta@K[i:i+50].T,1e-250)).sum(1)
    w=np.exp(logw-logw.max());w/=w.sum()
    return np.interp([.025,.5,.975],w[order].cumsum(),rank[order]),1/(w@w)
if __name__=='__main__':
 rows=[]
 for label,cut,t,mode,mass in [('baseline',1,0,'rec','m50'),('lighter',1,-.5,'rec','m50'),('heavier',1,.5,'rec','m50'),('strict',1,0,'tight','m50'),('RV screen',1,0,'rv','m50'),('K only',1,0,'rec','m50'),('lower masses',1,0,'rec','m16'),('upper masses',1,0,'rec','m84'),('8-planet threshold',1.573445e13/J,0,'rec','m50')]:
    A=response(cut,t,mode);y=obs(cut,mass,{'rec':'period_hit','tight':'tight_hit','rv':'rv_hit'}[mode],label=='K only')
    if label=='baseline':
        np.savez_compressed('response.npz',response=A,outcome=y,solar=rankmask.values,names=s.index.to_numpy(str))
    for sample,mask in [('solar',rankmask),('all',usable),('unvetted',solar),('early',rankmask&(s.early==1))]:
        v=y[mask];q,ess=post(A[mask],v)
        rows.append([label,sample,len(v),sum(v>0),sum(v%2),sum(v>=3),*(1-A[mask,1:,0].mean(0)),*q,ess])
 out=pd.DataFrame(rows,columns='model sample n hosts below pairs singleLo singleHi pairLo pairHi p025 median p975 ESS'.split())
 print(out[(out['sample']=='solar')|(out.model=='baseline')].round(3).to_string(index=False))
 out.to_csv('ranks.csv',index=False)
