import numpy as np
t,x,y,p,z,s,n=np.loadtxt('AL.txt').T
D=np.array([p]+[f*t**i for i in range(4) for f in (x,y)]).T
freq=np.linspace(1/500,1/5,12000)
def run(k):
 w=1/np.hypot(s[k],.3);Q=np.linalg.qr(w[:,None]*D[k])[0];v=w*z[k];r=v-Q@(Q.T@v);gain=[]
 for f in np.array_split(freq,60):
  a=2*np.pi*f[:,None]*365.25*t[k]
  b=np.stack([u(a)*c[k]*w for u in (np.sin,np.cos) for c in (x,y)],axis=2)
  B=np.linalg.qr(b-Q@(Q.T@b))[0]
  gain.extend(np.sum((B.transpose(0,2,1)@r)**2,axis=1))
 return np.array(gain)
full=run(t<9);print('global peak',1/freq[full.argmax()],full.max())
j=abs(1/freq-46.1)<.5; print('local',1/freq[j][full[j].argmax()],full[j].max())
for i in range(5):
 a=run(np.arange(len(t))//14!=i);print('remove',i,1/freq[a.argmax()],a.max(),a[j].max())
np.savetxt('scan.txt',np.c_[1/freq,full])
