exec(open('joint.py').read().split('def prep')[0])
z=np.load('raw'+tag+'.npz');G=z['bf']
def likelihood(name,period=4.15):
 t0,y0,dy=pd.read_csv(name+'.csv').values.T
 x=t0-2008; X=np.array([np.ones(len(x)),x,x*x]).T
 if name in ['D13','D']:X=np.c_[X,np.sin(2*np.pi*x/period),np.cos(2*np.pi*x/period)]
 j=np.geomspace(.03,10,48);v=dy[None,:]**2+j[:,None]**2
 mat=X.T@(X[None,:,:]/v[:,:,None]);C=np.linalg.inv(mat)
 base=-.5*(np.log(v).sum(1)+np.linalg.slogdet(mat)[1]);base[[0,-1]]-=np.log(2)
 M=np.eye(len(x))[None,:,:]/v[:,:,None]-(X@C@X.T)/v[:,:,None]/v[:,None,:]
 zero=logsumexp(base-.5*(y0@M@y0))
 z=amp[:,None]*np.cos(phi);l=amp[:,None]*np.sin(phi)
 k=np.array([np.ones_like(z),-2*z,-2*l,z*z,2*z*l,l*l]).reshape(6,-1)
 def ll(p):
  D=np.column_stack([y0,np.sin(x*2*np.pi/p),np.cos(x*2*np.pi/p)])
  m=D.T@M@D
  return logsumexp(base[:,None]-.5*(m[:,[0,0,0,1,1,2],[0,1,2,1,2,2]]@k),axis=0).reshape(z.shape)-zero
 return np.array([ll(p) for p in [*P,4.5,5.69]])
def report(label,L):
 p=P[:,None];m=amp[None,:]*.64**(2/3)*1047.35/(499.00478*p**(2/3))
 for _ in range(4):m=amp[None,:]*(.64+m/1047.35)**(2/3)*1047.35/(499.00478*p**(2/3))
 sel=(abs(p-5.69)<.3)&(abs(m-2.36)<.17)
 for key,d in [('timing',np.exp(L)),('joint',np.exp(L)*G)]:
  z=d.mean(2)
  marg=z[-1]
  a95=np.interp(.95,(np.cumsum(marg)-marg/2)/marg.sum(),amp)
  out=[z[:-2][sel].mean(),z[:-2].mean(),a95,np.interp(4.81,amp,marg),np.interp(3.8,amp,z[-2])]
  rows.append([label,key,*out]); print(label,key,*['%.4g'%x for x in out])
rows=[]
b=likelihood('B')+likelihood('C2');report('BC2',b)
for period in [4.15,4.4,4.0]:
 a=likelihood('D13',period);h=likelihood('D',period)
 if period==4.15:
  report('E2',a);report('D',h)
  np.savez('bayes'+tag+'.npz',E2=a,D=h,BC2=b)
 report('all'+str(period),b+a+h)
pd.DataFrame(rows,columns=['series','data','BFbox','BFbroad','tau95_5.69','BF5.69','BF4.5']).to_csv('multi'+tag+'.csv',index=False)
