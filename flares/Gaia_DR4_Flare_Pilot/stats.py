import numpy as np,pandas as pd
d=pd.read_csv('transits.csv',dtype={'source_id':str,'tid':str});ev=d[d.flare].copy();q=d[d.quiet]
rng=np.random.default_rng(20261219)
def test(sub):
 y=[];null=[];summ=[]
 for s,g in sub.groupby('source_id'):
  c=q[q.source_id==s]; vs=abs(c.Z5.to_numpy());a=abs(g.Z5.to_numpy());y.append(a.mean()-np.median(vs))
  null.append(rng.choice(vs,(20000,len(g))).mean(1)-np.median(vs))
  summ.append([s,len(c),len(g),np.median(abs(c.r5-np.median(c.r5)))*1.4826,np.max(a),np.median(a),np.max(abs(g.Z7))])
 print('stats',len(y),len(sub),len(q[q.source_id.isin(sub.source_id)]),np.median(abs(sub.Z5)),np.median(abs(sub.Z7)),np.mean(y),np.mean(np.mean(null,0)>=np.mean(y)),sum(abs(sub.Z5)>3),sum(abs(sub.Z7)>3))
 return pd.DataFrame(summ,columns=['source_id','quiet','events','scale','max5','med5','max7'])
v=pd.read_csv('flare_nss.csv',dtype={'source_id':str});ev=ev.merge(v[['source_id','VIM']],on='source_id')
summ=test(ev);summ.to_csv('summary.csv',index=False)
if ev.VIM.any():test(ev[ev.VIM])
if (~ev.VIM).any():test(ev[~ev.VIM])
for i,r in ev.iterrows():
 c=q[q.source_id==r.source_id];ang=abs((c.theta-r.theta+90)%180-90)
 m=c[(c.gate==r.gate)&(ang<30)]
 ev.loc[i,'nm']=len(m);ev.loc[i,'pm']=(1+sum(abs(m.r5)>=abs(r.r5)))/(len(m)+1)
ev['BH']=__import__('scipy').stats.false_discovery_control(ev.p5)
ev.to_csv('ranked.csv',index=False)
print(ev.sort_values('p5')[['source_id','t','A','r5','Z5','Z7','p5','nm','pm','BH','used','n','blend','multi','ratio']].head(9).round(3).to_string(index=False))
print('timing',ev.dt_s.max(),d.dtmax.max(),len(d),d.n.sum())
