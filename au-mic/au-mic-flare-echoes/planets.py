from flare import *
rng=np.random.default_rng(19122026)
d=pd.read_csv('flares.csv').query('planet').reset_index(drop=True);W=np.load('windows.npz',allow_pickle=True)
log=[];sim=[];scores=[]
for name,p in zip('bc',P):
 ideal=.3*(p[4]*71492/149597870.7/p[2])**2
 grid=[0,ideal,.001,.003,.01,.03,.1,.3,1]
 for i,(v,(x,y,s)) in enumerate(zip(W['v'],W['z'])):
  f=d.iloc[i];n=f.noise;w=f['weight_'+name];delay=f['delay_'+name]
  T=w*flare(x-delay,v);z=fit(x,y,n,v);B=z.jac;Q=T-B@np.linalg.lstsq(B,T,rcond=1e-9)[0]
  def dot(y):return Q@y/n**2
  res=y-model(x,v);sap=s-model(x,fit(x,s,n).x)
  pars=[dot(res),dot(sap),dot(Q),T@T/n**2,ideal*T.max()*1e6]
  scores.append([name,i,f.sector,f.btjd,delay,w]+pars)
  for a in grid:
   b=y+a*T;new=fit(x,b,n,v).x
   log.append([name,i,a,dot(b-model(x,new))])
sc=pd.DataFrame(scores,columns='planet event sector time delay phi num sap info raw ppm'.split());sc.to_csv('scores.csv',index=False)
l=pd.DataFrame(log,columns='planet event amp num'.split());l.to_csv('refit.csv',index=False)
for name,p in zip('bc',P):
 s=sc[sc.planet==name];D=s['info'].sum();num=s.num.values;print(name,'max ppm',s.ppm.max(),'delays',s.delay.min(),s.delay.max(),'info retained',D/s.raw.sum(),'sd',1/np.sqrt(D),'amp',num.sum()/D,'sap',s.sap.sum()/D,'dominant',s['info'].max()/D)
 print('split',s.groupby('sector').num.sum()/s.groupby('sector')['info'].sum())
 # wild sign resampling, each flare grouped by floor(BTJD)
 ids=np.unique(np.floor(s.time),return_inverse=True)[1];sg=rng.choice([-1.,1.],size=(30000,ids.max()+1))[:,ids];null=sg@num/D
 cut=np.quantile(null[:15000],.99);print('blocks',ids.max()+1,'cut',cut,'p',(1+sum(null>=num.sum()/D))/30001)
 for a,g in l[l.planet==name].groupby('amp'):
  gain=(g.num.values-num).sum()/D;power=np.mean(null[15000:]+gain>cut);print('injected,shift,power',a,gain,power);sim.append([name,a,gain,power,cut])
pd.DataFrame(sim,columns=['model','injected','refit_shift','power','threshold']).to_csv('planet_recovery.csv',index=False)
