from flare import *
d=pd.read_csv('flares.csv').query('planet').reset_index(drop=True)
s=pd.read_csv('scores.csv')
for key,p in zip('bc',P):
 u=s[s.planet==key];print(key,u.sort_values('info',ascending=False).head(3).to_string(index=False))
 for minoffset in [-60,60]:
  print('shift',minoffset,abs(orbit(d.btjd.values+minoffset/1440,p)[1]-u.delay.values).max())
 print('loo',np.min((u.num.sum()-u.num)/(u['info'].sum()-u['info'])),np.max((u.num.sum()-u.num)/(u['info'].sum()-u['info'])))
