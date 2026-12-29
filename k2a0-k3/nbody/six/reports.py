from summary import *
from effects import effect
a=np.loadtxt('fine');e=pd.read_csv('effects.csv')
e['refine']=a[:,4]-a[:,3]
e['ok']=(abs(e.delta)<1)&(abs(e.refine)<1)&(a[:,4]>-1e8)
e.to_csv('checked.csv',index=False)
print(e[e.ok].groupby('k')[['Gother','alpha','K','power']].quantile([.16,.5,.84]).round(4))
def load(k,j,i):
 if j>=0:return np.load('chain%d_%d.npy'%(k,j))[i,:-1].copy()
 if j==-5:return np.load('high%d.npy'%i)
 if j==-3:return np.load('coplanar.npy')
 if j==-4:return np.load('targeted.npy')[i].copy()
 return np.load(('init' if j==-1 else 'low')+'%d.npz'%k)['x']
def stats(k,j,i):
 x=load(k,j,i);M=Model(k);m=M.masses(x)
 d=M.evaluate(x,h=M.h/4,detail=True)
 if d is None:return [np.nan]*7
 g=d[4];p=x[M.O+18];inc=x[M.O+21];h=0 if k!=23 else 2
 r=(p/365.2569)**(2/3)*m[4]/(m[4]+m[h])**(2/3)
 f=M.sim(x,M.h/4);w=m[4]/(m[h]+m[4])
 F=f[:,h]-f[:,4]
 W=2*pi/3.896
 U=np.array([np.cos(W*t),np.sin(W*t)]).T
 B=np.c_[U*sa[:,None],U*ca[:,None]]
 S=np.c_[np.cos(W*tr),np.sin(W*tr),np.ones(len(tr))]
 A=(F[:n,0]*ca+F[:n,1]*sa)*d[3]*1000*(g[h]*w-g[4]*(1-w))
 alpha=np.linalg.norm(np.linalg.lstsq(B,A,rcond=None)[0].reshape(2,2),2)
 K=np.linalg.norm(np.linalg.lstsq(S,F[n:-4,2]*w,rcond=None)[0][:2]) if h==0 else 0
 return [p,m[4]*1047.35,x[M.O+19],inc*180/pi,alpha,K,r*d[3]*1000]
rows=[]
for v in pd.read_csv('stability.csv').query('years==100000 and k>=23 and k!=31').itertuples():
 k,j,i=map(int,[v.k,v.chain,v.step])
 rows.append([k,j,i,v.flag,v.stop,*stats(k,j,i)])
z=pd.DataFrame(rows,columns='k chain step flag years P mE ecc inc alpha K host_a'.split());print(z.round(4).to_string(index=False));z.to_csv('direct.csv',index=False)
