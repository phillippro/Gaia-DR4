import numpy as np,glob
def quant(x,w):
 i=np.argsort(x);return np.interp([.025,.16,.5,.84,.975],np.cumsum(w[i])/w.sum(),x[i])
def load(name):
 a=np.vstack([np.load(f).real for f in glob.glob(name+'[0-9]*.npy')])
 return a.T
def calc(a,cap=800,pcap=1000,kind=0):
 w,m,i,p,e,s,ms,*_=a
 w=w*((m>2)&(m<cap)&(p<pcap))
 if kind==1:w=w*m
 if kind==2:w=w*2*e
 if kind==3:w=w*e**(-.133)*(1-e)**2.03
 w=w/w.sum()
 return [quant(x,w) for x in [m,i,p,e,s,ms]],[(w*(m<80)).sum(),(w*(i>90)).sum(),1/(w@w)]
if __name__=='__main__':
 for f in sorted(glob.glob('*.npy')):
  a=np.load(f).real.T
  b,r=calc(a);print(f,np.round(b[:3],1).tolist(),np.round(r,4),a[-1].min())
