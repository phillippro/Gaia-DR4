import numpy as np,glob
def load(f):
 d=np.load(f);P,m,h,O,w,L,e=d['x'].T
 a=768024*(P/365.25)**(2/3)*.122**(-2/3)*m*3.00349e-6
 K=a/768024*10879131/P*np.sqrt((1-h*h)/(1-e*e))
 return np.array([P,m,np.degrees(np.arccos(h)),e,a,K]),d['wt'],d
def quant(v,w):
 i=v.argsort();return np.interp([.16,.5,.84],np.cumsum(w[i]),v[i])
if __name__=='__main__':
 for f in sorted(glob.glob('test*.npz')):
  x,w,d=load(f);print(f,np.round([d['logZ'],d['err'],d['ll'].max()],2),*[np.round(quant(v,w),2).tolist() for v in x],np.round([w[(x[2]>i-5)&(x[2]<i+5)].sum() for i in [35,70]],4))
