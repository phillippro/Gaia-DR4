from model import *
from dynamics import draws
import pandas as pd,glob
rng=np.random.default_rng(1738)
def invert(P,A,M):
 f=A/28.70274/(P/365.25)**(2/3)
 m=f*M**(2/3)
 for j in range(20):m=f*(M+m)**(2/3)
 return m
def stats(k,q):
 r,d,b,g=likelihood(q,True);M=rng.normal(.804,.015,len(q))
 o=dict(al_rms=r.std(1),rv_rms=d.std(1),plx=b[:,2],gamma=g,jal=np.exp(q[:,14]),jrv=np.exp(q[:,15]))
 for j in ([7,0] if k==0 else [7,16,0] if k==41 else [16,7,0]):
  P,e,T,A,i,w,O=q[:,j:j+7].T
  m=invert(P,A,M)
  name={7:'short',0:'wide',16:'third'}[j]
  for key,z in dict(P=P,e=e,alpha=A,inc=abs(i)*180/np.pi,K=tw*1731.45684*A/28.70274/P*abs(np.sin(i))/np.sqrt(1-e*e),mass=m*1047.35,a=((M+m)*(P/365.25)**2)**(1/3)).items():o[name+'_'+key]=z
  M+=m
 if k:
  inner,outer=('short','third') if k==41 else ('third','short')
  o['radial_gap']=o[outer+'_a']*(1-o[outer+'_e'])-o[inner+'_a']*(1+o[inner+'_e'])
  o['K3_rv_signal_rms']=orbit(q[:,16:23])[:,n:].std(1)
 return pd.DataFrame(o)
if __name__=='__main__':
 rows=[];ev=[]
 for k in [0,12,41]:
  q=draws(k)
  df=pd.concat([stats(k,z) for z in np.array_split(q,8)])
  df.quantile([.025,.16,.5,.84,.975]).T.to_csv('stats%d.csv'%k)
  if k:print(k,'overlap',np.mean(df.radial_gap<0))
  for f in sorted(glob.glob(f'chain{k}_*.npz')):
   z=np.load(f);ev.append([k,f,len(z['q']),float(z['logZ'])])
 pd.DataFrame(ev,columns=['model','run','N','logZ_offset']).to_csv('evidence.csv',index=False)
