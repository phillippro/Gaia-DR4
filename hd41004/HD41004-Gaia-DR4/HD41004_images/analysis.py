import csv,numpy as np
from scipy.special import ndtr
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
def arr(r,k):return np.fromstring(r[k].strip('()'),sep=',')
im=list(csv.DictReader(open('images.csv')))
ast={r['transit_id']:r for r in csv.DictReader(open('astrometry.csv'))}
windows=[];data=[];samples=[];ids=[]
for r in im:
 a=ast.get(r['transit_id'])
 if not a or not a['obs_time_bary_corr'] or r['g_class']!='0':continue
 use=a['used_by_agis_al'].strip('()').split(', ')
 f=arr(r,'af19_samples')
 for j in range(1,10):
  if arr(r,'n_samp_al')[j]!=18:continue
  start=0 if j==1 else 108+216*(j-2)
  m=6 if j==1 else 12
  z=f[start:start+18*m].reshape(18,m)
  h=np.deg2rad(arr(r,'scan_pos_angle')[j])
  t=(arr(a,'obs_time_tcb')[j]+float(a['obs_time_bary_corr']))/3.15576e16-7.5
  w=arr(r,'sample_size_al')[j];x0=arr(r,'sample_pos_al')[j]+(m-1)/2*arr(r,'shear_term_al')[j]
  p=float(a['parallax_factor_al']);s,d=np.sin(h),np.cos(h)
  dy=(104.382+3.575*t)*s+(-252.513+12.179*t)*d
  u=arr(a,'centroid_pos_al')[j]
  pred=(-42.74*s+65.188*d)*t+25.17*p
  v=(pred-x0)/w
  if not (np.isfinite(z).all() and 4<v<13 and 57<w<61 and z.sum()>10000 and abs(z.sum(1).argmax()-v)<1.5):continue
  data.append([t,h,p,u,arr(a,'colour_factor_al')[j],w,x0,dy,v,j,int(use[j]=='true'),arr(r,'gates')[j]])
  windows.append(z)
  ids.append(r['transit_id']);samples.append(z.sum(1))
t,h,p,u,c,w,x0,dy,v,j,used,gates=np.array(data).T;ids=np.array(ids);F=np.array(samples);F/=F.sum(1)[:,None]
print('windows',len(F),sum(used),len(set(ids)),len(set(ids[used==1])))
x=np.arange(18)[None,:]
def prof(delta,sigma):
 a=(delta+.5)/sigma;b=(delta-.5)/sigma
 return ndtr(a)-ndtr(b)
def fit(q,shape=(.68,.21,.11),sign=1):
 # integrated mixture of Gaussian line-spread functions, common to both stars
 def model(b):
  mu,scale,amp,bg=b.T[:,:,None]
  def g(dx):return shape[0]*prof(dx,scale)+shape[1]*prof(dx,1.48)+shape[2]*prof(dx,4.)
  return amp*(g(x-mu)+q*g(x-mu-sign*dy[:,None]/w[:,None]))+bg
 b=np.c_[v,np.full(len(v),.67),np.ones(len(v)),np.zeros(len(v))]
 for it in range(9):
  y=model(b)
  weight=1/np.maximum(y,.006)**.5
  J=np.stack([(model(b+e*.0001)-y)*10000 for e in np.eye(4)],axis=2)*weight[:,:,None]
  db=(np.linalg.pinv(J)@((F-y)*weight)[:,:,None])[:,:,0]
  b=np.clip(b+db,np.c_[v-.9,v*0+.45,v*0+.6,v*0-.01],np.c_[v+.9,v*0+1.,v*0+1.4,v*0+.01])
 return x0+b[:,0]*w,model(b)
if __name__=='__main__':
 for q in [0,.054]:
  a,m=fit(q);print(q,np.percentile(a-u,[5,50,95]),np.median(np.sum((F-m)**2,axis=1)),np.median(np.abs(a-u)[used==1]))
 print('times',np.sort([np.mean(t[ids==i])*365.25 for i in set(ids[used==1])]).round(2))
