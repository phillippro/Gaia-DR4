from flare import *
from multiprocessing import Pool
W=dict(np.load('windows.npz',allow_pickle=True));d=pd.read_csv('flares.csv').query('planet').reset_index(drop=True)
bank={}
for f in sorted(glob.glob('*fast-lc.fits')):
 s,dt,t,F,S,tr,y,n,L=load(f)
 blocks=[]
 for k in range(100,len(y)-100,80):
  x=(t[k-30:k+60]-t[k])*86400;u=y[k-30:k+60]
  if np.any(tr[k-30:k+60]) or np.max(abs(u))>4*n or np.diff(x).max()>61:continue
  blocks.append((x,u))
 print(s,len(blocks));bank[s]=blocks
def worker(i):
 v=W['v'][i];x=W['z'][i,0];row=d.iloc[i];n=row.noise
 A=flare(x,v);u0=model(x,v);rng=np.random.default_rng(10001+i)
 results=[]
 for key,p in zip('bc',P):
  T=flare(x-row['delay_'+key],v)*row['weight_'+key];eta=.3*(p[4]*71492/149597870.7/p[2])**2
  for j in range(120):
   xx,yy=bank[row.sector][rng.integers(len(bank[row.sector]))]
   # no interpolation of flux, take same length real residual block
   R=yy[:len(x)]
   for a in [0,eta,.01,.1]:
    obs=u0+R+a*T
    z=fit(x,obs,n,v);M=z.jac;B=flare(x-row['delay_'+key],z.x)*row['weight_'+key]
    Q=B-M@np.linalg.lstsq(M,B,rcond=1e-9)[0]
    results.append([i,key,j,a,Q@(obs-model(x,z.x))/n**2,Q@Q/n**2])
 return results
if __name__=='__main__':
 with Pool(8) as pool:arr=pool.map(worker,range(len(d)))
 a=pd.DataFrame(sum(arr,[]),columns='i key trial amp num den'.split());a.to_csv('blind_scores.csv',index=False)
 b=a.groupby(['key','amp','trial'])[['num','den']].sum().reset_index();b['fit']=b.num/b.den;b.to_csv('blind_trials.csv',index=False)
 for key,g in b.groupby('key'):
  cut=g[(g.amp==0)&(g.trial<60)].fit.max()
  print(key,cut)
  for aa,h in g[g.trial>=60].groupby('amp'):
   print(aa,np.median(h.fit),sum(h.fit>cut),np.std(h.fit))
