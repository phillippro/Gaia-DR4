import numpy as np,pandas as pd,sys
z=np.load('raw'+sys.argv[1]+'.npz')
L=z['logt'];G=z['bf'];P=z['p'];A=z['a'];phi=z['phi']
def q(x,l):
 v=np.cumsum(l)/sum(l)
 return np.interp([.025,.5,.975],v-l/l.sum()/2,x)
rows=[]
for k,label in enumerate(['M09lin','D13lin','D13quad','M09quad']):
 t=np.exp(L[:,k]-L[:,k].max());g=t*G
 p=P[:,None];m=A[None,:]*.64**(2/3)*1047.35/(499.00478*p**(2/3))
 for _ in range(5):m=A[None,:]*(.64+m/1047.35)**(2/3)*1047.35/(499.00478*p**(2/3))
 region=(abs(p-5.69)<.30)&(abs(m-2.36)<.17)
 for tp,d0 in [('t',t),('joint',g)]:
  d=d0[:-2].sum(2);qp=q(P,d.sum(1));qa=q(A,d.sum(0))
  print(label,tp,'P',qp.round(3),'A',qa.round(3),'box',d[region].sum()/d.sum())
  rows.append([label,tp,*qp,*qa,d[region].sum()/d.sum(),g[:-2].sum()/t[:-2].sum(),g[:-2].sum(2)[region].sum()/t[:-2].sum(2)[region].sum()])
 print('BF',g[:-2].sum()/t[:-2].sum(),'boxBF',rows[-1][-1])
 for ix,a in [(-2,3.8),(-1,4.814)]:
  print(ix,np.interp(a,A,g[ix].sum(1))/np.interp(a,A,t[ix].sum(1)))
pd.DataFrame(rows,columns=['series','data','P025','P50','P975','tau025','tau50','tau975','box_prob','BF','BF_box']).to_csv('summary'+sys.argv[1]+'.csv',index=False)
