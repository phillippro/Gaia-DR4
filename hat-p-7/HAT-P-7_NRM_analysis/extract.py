import numpy as np,pandas as pd,os
from astropy.io import fits
from scipy.ndimage import median_filter,gaussian_filter,maximum_filter
from itertools import combinations
p=np.array([[0,0],[-91,21],[-87,-30],[-77,-56],[-73,26],[-64,-69],[-46,21],[-23,-40],[-5,-19]])
tri=np.array([[p[i]-p[j],p[j]-p[k],p[k]-p[i]] for i,j,k in combinations(range(9),3)])
def image(f):
 a=fits.getdata('data/'+f).astype(float)
 b=median_filter(a,3);a=np.where(abs(a-b)>np.maximum(550,b*1.3),b,a)
 y,x=np.unravel_index(gaussian_filter(b,2).argmax(),a.shape)
 u,v=np.indices(a.shape);r=np.hypot(u-y,v-x)
 return a-np.median(a[r>140]),r,y,x
def measure(a,r,width=75):
 ft=np.fft.fftshift(np.fft.fft2(a*np.exp(-(r/width)**4)))
 y,x=(tri+256).transpose(2,0,1)
 return np.angle(ft[y,x].prod(axis=1)),abs(ft[y,x]).mean()/abs(ft[256,256]),abs(ft)
if __name__=='__main__':
 d=pd.concat([pd.read_csv('cal12.csv'),pd.read_csv('cal.csv'),pd.read_csv('keck.csv').query("object=='KOI-0002'")]).sort_values('koaid')
 out=[];c=[];fs={}
 for row in d.itertuples():
  f=row.koaid
  if not os.path.exists('data/'+f):continue
  key=f[5:7]+'_'+(row.targname if '2012' in f else row.object)[-4:]
  a,r,y,x=image(f);v,b,ft=measure(a,r)
  if key.endswith('0002'):fs.setdefault(key,[]).append(ft)
  c.append([v,measure(a,r,55)[0],measure(a,r,95)[0]])
  out.append([key,f,row.rotposn+row.parang-row.instangl,x,y,b,np.std(v)*57.3,a.max()])
 t=pd.DataFrame(out,columns='key file rot x y vis rms peak'.split());t.to_csv('frames.csv',index=False);np.save('phases.npy',c)
 print(t.groupby('key')[['vis','rms']].median().round(3));print(t[t.key.str.endswith('0002')].round(3).to_string(index=False))
 for k,l in fs.items():
  ft=np.mean(l,0);yx=np.array(np.where((maximum_filter(ft,9)==ft)&(ft>ft.max()*.01))).T-256
  print(k,np.percentile(np.min(np.linalg.norm(yx[:,None,:]-tri.reshape(-1,2)[None,:,:],axis=-1),axis=0),[0,50,95,100]))
