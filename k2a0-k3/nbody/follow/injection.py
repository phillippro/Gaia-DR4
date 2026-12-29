from tod import *
X,Y,T=data()
pred=pd.read_csv('pred.csv').pivot(index='id',columns='mjd',values='CA')
def cen(y):return y-y.mean(axis=-1,keepdims=True)
a=np.arange(-6,6.01,.25);b=np.arange(-45,45.01,.5)
U=cen(T[0](X-a[:,None]));V=cen(T[7](X-b[:,None]))
aa=(U*U).sum(1)[:,None];bb=(V*V).sum(1)[None,:];ab=U@V.T
rows=[]
for k,r in pred.iterrows():
 for z in [.10,.16,.20]:
  for m,y,o in zip(vis.mjd,Y,r.values):
   yy=cen((1-z)*y+z*T[8](X-o))
   u=(U@yy)[:,None];v=(V@yy)[None,:]
   f=np.clip((aa*v-ab*u)/np.maximum(1e-15,(bb*u-ab*v)+(aa*v-ab*u)),0,.5)
   R=((1-f)*u+f*v)/np.sqrt((1-f)**2*aa+f*f*bb+2*f*(1-f)*ab)
   i,j=np.unravel_index(R.argmax(),R.shape)
   rows.append([k,m,z,o,b[j]-a[i],f[i,j]])
d=pd.DataFrame(rows,columns='id mjd inj true recovered f'.split())
d['ok']=((d.recovered-d.true).abs()<3)&(d.f>.05)
print(d.groupby(['inj','mjd']).agg({'f':'median','ok':'sum'}))
print(d.groupby(['inj','id']).ok.sum().groupby(level=0).value_counts())
d.to_csv('injections.csv',index=False)
