from phot import *
a=pd.read_csv('phot.csv')
for label in ['PDCSAP','SAP']:
 for ks in [[25,51,52],[25,51],[25,52],[51,52]]:
  xx=[];yy=[];s=[];D=[]
  for k in ks:
   z=a[a.key==label+str(k)];x=z.time.values;y=z.ppt.values;Q=np.linalg.qr(np.vander((x-x.mean())/np.ptp(x),3))[0]
   r=y-Q@(Q.T@y);xx.extend(x);yy.extend(r/r.std());D.append(Q);s.extend([r.std()]*len(x))
  t=np.array(xx);Q=block_diag(*D);s=np.array(s);R=np.array(yy)
  J=1200
  g=np.unique(np.floor((t-t.min())/2.5),return_inverse=True)[1]
  Y=np.c_[R,R[:,None]*rng.choice([-1,1],(g.max()+1,J))[g]]
  per=np.r_[11.7,11.6865,13.7,7.367119,3.8960474,2.3414,1/np.arange(1/15,1/2,1/(8*np.ptp(t)))]
  obs=[];mx=np.zeros(J+1);amps=[]
  for p0 in np.array_split(per,30):
   h=2*np.pi*t[None,:]/p0[:,None]
   V=np.stack([np.sin(h),np.cos(h)],axis=2)/s[:,None];V-=Q@(Q.T@V)
   U=np.linalg.qr(V)[0];Z=U.transpose(0,2,1).reshape(-1,len(t))@Y
   B=Z[::2]**2+Z[1::2]**2;mx=np.maximum(mx,B.max(0));obs.extend(B[:,0])
   amps.extend(np.linalg.norm(np.linalg.pinv(V)@R,axis=1))
  b=np.argmax(obs)
  print(label,ks,round(per[b],5),np.round(amps[:6],3),np.round([np.mean(mx>=w) for w in obs[:6]],4),round(np.mean(mx>=mx[0]),4),flush=True)
  if len(ks)==3:pd.DataFrame(dict(P=per,power=obs,amplitude=amps)).to_csv('gls'+label+'.csv',index=False)
