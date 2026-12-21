exec(open('pilot.py').read().split('rvs=')[0])
rng=np.random.default_rng(2312)
x=np.array([104.19881365,0,.70890311538,np.deg2rad(279.31436),135696.7])
R=3.4631/206265
def design(t):
 h=np.diag([1.e-6,1e-5,1e-7,1e-7,.01])
 return np.array([*[(model(t,x+d)-model(t,x-d))/2 for d in h],np.ones(len(t)),model(t,x,R)-model(t,x)]).T
out=[]
for j in range(200):
 x[1]=rng.uniform(0,x[0])
 t=(np.arange(10)[:,None]-4.5)*365.25+np.arange(-90,90)[None,:]
 D=design(t.ravel())
 # Greedy c-optimal sampling with 6 random visits per season plus 4 selected
 idx=np.array([rng.choice(180,10,replace=False)+i*180 for i in range(10)])
 def record(ids):
  A=D[ids.flatten()]
  q=A[:,-1]-A[:,:-1]@np.linalg.lstsq(A[:,:-1],A[:,-1],rcond=None)[0]
  return np.linalg.norm(q)
 u=record(idx)
 ids=list(idx[:,:6].flatten())
 for k in range(4):
  for i in rng.permutation(10):
   B=D[ids]
   V=np.linalg.inv(B.T@B)
   options=np.arange(180*i,180*i+180)
   A=D[options]
   gain=(A@V[:,-1])**2/(1+np.sum(A*(A@V),axis=1))
   gain[np.isin(options,ids)]=-1
   ids.append(options[np.argmax(gain)])
 v=record(np.array(ids))
 tt=t.ravel()[ids]
 signal=model(tt,x,R)
 def fit(z):return model(tt,z[:5])+z[5]-signal
 z=least_squares(fit,np.r_[x,0],x_scale='jac')
 season=np.eye(10)[np.array(ids)//180]
 out.append([u,v,np.linalg.norm(z.fun),np.linalg.norm(project(tt,x,R,1.,season))])
np.savetxt('strategy.csv',out,delimiter=',',header='random_norm_ms,selected_norm_ms,selected_nonlinear_norm_ms,annual_offsets_norm_ms')
print(np.percentile(out,[16,50,84],axis=0))
