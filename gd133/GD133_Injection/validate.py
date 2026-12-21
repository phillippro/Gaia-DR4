exec(open('run.py').read().split('null=np.concatenate')[0])
rng=np.random.default_rng(914)
thr=np.quantile(np.loadtxt('null_cal.txt'),.99)
p=2.94
periods=np.array(meta)[:,0]
for e in [.863]:
 for amt in [2.055,32.046]:
  vals=[]
  for i in range(16):
   N=256
   u,v,m=rng.uniform(0,2*np.pi,(3,N))
   q=rng.uniform(-1,1,N) if amt<10 else np.zeros(N)
   # independent direct rotations in the plane
   B=basis(p,e,m)
   def dot(a,b):return a[:,None]*b
   X=dot(np.cos(v),B[:,:,0])+dot(np.sin(v),B[:,:,1])
   Y=dot(-np.sin(v),B[:,:,0])+dot(np.cos(v),B[:,:,1])
   X2=dot(np.cos(v),B[:,:,2])+dot(np.sin(v),B[:,:,3])
   Y2=dot(-np.sin(v),B[:,:,2])+dot(np.cos(v),B[:,:,3])
   S=dot(np.cos(u),X)+dot(np.sin(u),X2)+dot(-q*np.sin(u),Y)+dot(q*np.cos(u),Y2)
   z=score(noise(N)+S*angle(amt))
   vals.extend(zip(z.max(1)>thr,abs(periods[z.argmax(1)]/p-1)<=.1))
  a,b=np.array(vals).T
  print(amt,len(a),a.sum(),(a&b).sum())
