import pandas as pd,numpy as np
from itertools import product
a=pd.read_csv('outcomes.csv').sort_values('j')
assert np.array_equal(a.j,8*(a.id-50)+2*a.phase+a.B)
assert len(a)==192 and a.j.nunique()==192
assert (a.hit==((a.aend>0)&(a.aend<.1)&(a.eend<.1))).all()
assert (a.loc[a.hit,'t']<1e6).all()
for row in a.itertuples():
 if row.trigger!='end':
  d=pd.read_csv('main/i%d.csv'%row.j)
  assert np.isclose(row.t,d.yr.iloc[-1]) and d.yr.is_monotonic_increasing
  assert np.isclose(row.eend,d.e.iloc[-1]) and np.isclose(row.aend,d.a.iloc[-1])
 else:
  v=np.load('main/s%d.npy'%row.j)
  assert len(v)==10000 and (v[:,1]>=2.2).all() and v[:,2].max()<=.65
x=a.hit.astype(int).values.reshape(24,4,2)
u=(x[:,:,1]-x[:,:,0]).sum(1);z=u[u!=0]
p=np.mean([abs(np.dot(w,z))>=abs(z.sum()) for w in product([-1,1],repeat=len(z))])
assert np.isclose(p,pd.read_csv('tests.csv').p.iloc[0])
print('Paired checks passed. Nonzero system differences',z,'p',p)
print(a.groupby(['trigger','B']).hit.agg(['sum','size']))
print('q_c strata')
print(a.groupby([pd.cut(a.qc,[0,8,10,100]),'B'],observed=True).hit.agg(['sum','size']))
print('max psi',a[a.hit].psi.max())
