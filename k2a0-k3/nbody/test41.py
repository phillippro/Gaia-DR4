from infer import *
def basis(P,e,tp):
 M=2*np.pi*(t-tp)/P;E=M+.85*e*np.sign(np.sin(M))
 for _ in range(8):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 x=np.cos(E)-e;z=np.sin(E)*np.sqrt(1-e**2)
 return np.c_[x*ca,x*sa,z*ca,z*sa]
err=np.hypot(s,.08)
def isolate(Y):
 def res(a,full=False):
  H=np.c_[X,basis(*a[:3]),basis(*a[3:])]/err[:,None];r=Y/err
  b=np.linalg.lstsq(H,r,rcond=None)[0]
  return (H,r-H@b) if full else r-H@b
 opt=least_squares(res,[710.5,.26,-351.,24.067,.18,-3.2],x_scale='jac',max_nfev=30)
 H,r=res(opt.x,True);Q=np.linalg.qr(np.c_[H,opt.jac])[0]
 return r,Q
def component(r,Q,P):
 Z=basis(P,0,0)/err[:,None];Z-=Q@(Q.T@Z)
 b=np.linalg.lstsq(Z,r,rcond=None)[0]
 return np.linalg.svd(b.reshape(2,2),compute_uv=False)[0]*1000,np.linalg.norm(Z@b)**2
def best41(r,Q):
 return max([(P,*component(r,Q,P)) for P in np.linspace(40.82,41.68,45)],key=lambda x:x[2])
def run():
 r,Q=isolate(y);print('observed',best41(r,Q),component(r,Q,41.29),np.std(r*err),flush=True)
 rows=[];rng=np.random.default_rng(123)
 for i in (1,2,3,4):
  chain=np.load(f'better3_{i}.npy')
  for x in chain[rng.integers(len(chain)//2,len(chain),size=40)]:
   q=decode(x[:-1]);al,rv=simulate(q,3);b,*_=calc(q,3,detail=True)
   clean=X@b+b[2]*al
   delta=clean-(X@b+b[2]*simulate(q,3,kep=True)[0])
   rd,Qd=isolate(clean)
   rr,Qr=isolate(y-rd*err)
   rows.append([i,*best41(rd,Qd),np.std(rd*err)*1000,np.std(delta)*1000,*component(rd,Qd,41.29),*best41(rr,Qr)])
 df=pd.DataFrame(rows,columns='chain P amp power residual_rms raw_rms amp41 pow41 correctedP correctedAmp correctedPower'.split())
 df.to_csv('interaction.csv',index=False);print(df.quantile([.025,.5,.975]).T)
 # posterior-predictive benchmark: N-body signal plus AL noise, same sky projection and frequency grid
 L=[];amp=[];periods=np.linspace(40.82,41.68,45)
 for P in periods:
  z=basis(P,0,0)/err[:,None];z-=Q@(Q.T@z)
  L.append(np.linalg.qr(z)[0].T);amp.append(np.linalg.pinv(z))
 L=np.vstack(L);amp=np.array(amp)
 # fixed posterior representative for local/window and full scan null
 q=decode(chain[np.argmax(chain[:,-1]),:-1]);b=calc(q,3,detail=True)[0]
 rd,_=isolate(X@b+b[2]*simulate(q,3)[0])
 sims=5000
 W=np.hypot(s,np.exp(q[17]))/err
 obs=np.column_stack((r,rd[:,None]+rng.normal(size=(n,sims))*W[:,None]))
 power=((L@obs).reshape(-1,4,sims+1)**2).sum(1)
 ix=power.argmax(0)
 freq=np.arange(1/1500,1/10,1/(6*np.ptp(t)));full=[]
 for F in freq:
  z=basis(1/F,0,0)/err[:,None];z-=Q@(Q.T@z);full.append(np.linalg.qr(z)[0].T)
 maxs=np.zeros(sims+1)
 for j in range(0,len(full),60):
  maxs=np.maximum(maxs,((np.vstack(full[j:j+60])@obs).reshape(-1,4,sims+1)**2).sum(1).max(0))
 df=pd.DataFrame(dict(local=power.max(0),full=maxs))
 df.to_csv('sim.csv',index=False);print('null',df.iloc[0],(df>=df.iloc[0]).mean())
if __name__=='__main__':run()
