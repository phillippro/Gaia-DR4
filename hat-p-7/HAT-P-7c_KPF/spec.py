from basic import *
from scipy.ndimage import gaussian_filter1d as gf,median_filter as mf
from scipy.signal import find_peaks,correlate
files=sorted(glob.glob('spectra/KP*'))
A=fits.open('spectra/maralt.fits')
def get(f,arm):
 with fits.open(f) as d:
  return np.hstack([a.data[:4080,4:2044] if k==0 else a.data[:4080,50:2090] for k,a in enumerate(d[arm:arm+2])])/65536.
def trace(img,arm):
 z=gf(np.median(img[:,1700:1900],1),17)
 i=find_peaks(z,distance=75,prominence=(np.percentile(z,95)-np.median(z))*.12)[0]
 if arm==3 and i[0]>100:i=np.r_[i[0]-90,i[:-1]]
 xx=np.arange(90,4050,100);ys=[]
 for x in xx:
  zz=gf(np.median(img[:,x-40:x+40],1),17)
  y=np.clip(i[:,None]+np.arange(-38,39),0,4079)
  ys.append(i+np.argmax(zz[y],axis=1)-38)
 yy=np.array(ys)
 for k in range(3):
  c=np.polyfit(xx,yy,3);yp=np.vander(xx,4)@c; yy=np.where(abs(yp-yy)>3,yp,yy)
 return (np.vander(np.arange(4080),4)@c).T
def strip(img,tr):
 xs=np.arange(4080)
 return np.array([np.sum(img[np.clip(np.round(y).astype(int)[:,None]+np.arange(-27,28),0,4079),xs[:,None]],axis=1) for y in tr])
def norm(y):
 b=mf(y,size=(1,5))
 y=np.where(abs(y-b)>6*np.median(abs(y-b),axis=1)[:,None]+.0001,b,y)
 return y-gf(y,17,axis=1)
def l1(arm,key):
 return A[('GREEN' if arm==1 else 'RED')+'_SCI_'+key+'2'].data
if __name__=='__main__':
 for arm in [1,3]:
  a=get(files[1],arm);tr=trace(a,arm);sp=strip(a,tr);x=norm(sp)
  z=norm(l1(arm,'FLUX'))
  for y in [x,x[:,::-1]]:
   print(arm,len(y))
   for j in [5,12,21,27]:
    q=np.array([correlate(d[300:3700],z[j,300:3700],'same')/np.linalg.norm(d[300:3700])/np.linalg.norm(z[j,300:3700]) for d in y]);i,k=np.unravel_index(q.argmax(),q.shape);print(j,i,k-1700,round(q.max(),3))
