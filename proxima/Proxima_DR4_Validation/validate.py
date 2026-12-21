exec(open('calibrate.py').read().split('allx=[]')[0])
zs=[]
for k in range(5):
 train=[a for i,a in enumerate(groups) if i%5!=k]
 test=groups[k::5]
 def cross(sample):
  scores=[]
  for a in sample:
   x,n=predict(a,train);m=(n>=5)&(abs(a.res.values)<.5);y=a.res.values[m]
   scores.append([x[m]@x[m],x[m]@y,y@y,len(y)])
  return np.sum(scores,0)
 q=cross(train);b=q[1]/q[0];xx,xy,yy,n=cross(test)
 zs.append([yy,yy-2*b*xy+b*b*xx,n])
 print(k,b,n)
r=np.sum(zs,0);print('5-fold rms µas',1000*np.sqrt(r[:2]/r[2]))
ids=[a.id.iloc[0] for a in groups]
m=pd.concat([pd.read_csv(f) for f in ['refs.csv','refs2.csv','near.csv']]).drop_duplicates('source_id');m=m[m.source_id.isin(ids)]
print(m[['phot_g_mean_mag','bp_rp']].describe());m.to_csv('members.csv',index=False)
