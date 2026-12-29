from phot import *
from scipy.linalg import block_diag
from astropy.io import fits
a=pd.read_csv('phot.csv')
pp=np.array([11.70,11.6881422,11.707,13.7,7.367119,3.8960474,2.3414])
out=[]
for label,keys in [('PDC',['PDCSAP25','PDCSAP51','PDCSAP52']),('SAP',['SAP25','SAP51','SAP52']),('FFI',['FFI2.6_'+str(k) for k in [25,51,52,78,79]]),('BG',['BKG'+str(k) for k in [25,51,52,78,79]]),('G',['g']),('BP',['bp']),('RP',['rp'])]:
 for deg in ([0] if len(keys)==1 else [1,2]):
  x=[];sig=[];y=[];Qs=[]
  for key in keys:
   z=a[a.key==key];t=z.time.values;r=z.ppt.values
   Q=np.linalg.qr(np.vander((t-t.mean())/np.ptp(t),deg+1))[0];v=r-Q@(Q.T@r)
   x.extend(t);y.extend(v/v.std());sig.extend([v.std()]*len(t));Qs.append(Q)
  x=np.array(x);y=np.array(y);sig=np.array(sig);Q=block_diag(*Qs)
  def proj(period):
   ph=2*np.pi*x/period;V=np.c_[np.sin(ph),np.cos(ph)]/sig[:,None];V-=Q@(Q.T@V)
   return np.linalg.qr(V)[0].T
  for dur in [.75,2.5,4.5]:
   J=1200;_,g=np.unique(np.floor((x-x.min())/dur),return_inverse=True)
   Y=y[:,None]*rng.choice([-1,1],(g.max()+1,J))[g]
   scores=[]
   for period in pp:
    V=proj(period);scores.append((1+np.sum(np.linalg.norm(V@Y,axis=0)>=np.linalg.norm(V@y)))/(J+1))
   print(label,deg,dur,np.round(scores,4),flush=True);out.append([label,deg,dur,*scores])
pd.DataFrame(out,columns=['key','deg','duration']+list(map(str,pp))).to_csv('red.csv',index=False)
