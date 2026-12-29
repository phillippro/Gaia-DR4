from infer import *
rows=[]
for i in range(1,5):
 a=np.load(f'better22_{i}.npy')
 for j in np.linspace(len(a)//2,len(a)-1,80,dtype=int):
  q=decode(a[j,:-1])
  vel=simulate(q,22,raw=True)[n:,2:];w=np.array([1,q[3],q[4],q[21]])
  for rho in [0,.1,.3,1]:
   weights=w.copy();weights[1:]*=rho
   pred=vel@weights/weights.sum()
   rows.append([i,j,rho,np.std(v-pred[:N]),np.std(d.rv.values-pred[N:]),np.ptp(vel[:,2]-vel[:,0])])
df=pd.DataFrame(rows,columns='chain step coupling RV_Gaia RV_APO span_C_minus_A'.split())
df.to_csv('blend.csv',index=False);print(df.groupby('coupling').median())
