from checkdyn import *
rows=[]
for r in pd.read_csv('stability.csv').itertuples():
 if r.model==22 and r.state=='pass':
  q=decode(np.load(f'better22_{r.chain}.npy')[r.step,:-1])
  a=simulate(q,22,raw=True)[-4:,2:]
  for m,vs in zip([58617,58607,58612,58631],a):rows.append([f'{r.chain}_{r.step}',m,*list(vs[1:]-vs[0]),(q[4]+q[21])/(1+q[3]+q[4]+q[21])])
df=pd.DataFrame(rows,columns=['id','mjd','BA','CA','DA','share'])
df.to_csv('follow/pred.csv',index=False);print(df.groupby('mjd')[['BA','CA','DA','share']].quantile([.16,.5,.84]))
