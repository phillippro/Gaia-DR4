from extract import *
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize
t=pd.read_csv('frames.csv')
for yr in ['12','14']:
 fs=t[t.key.str.startswith(yr)&~t.key.str.endswith('0002')].nlargest(20,'vis').file
 ft=np.mean([measure(*image(f)[:2])[2] for f in fs],0)
 def obj(v):
  a,b=v
  xy=tri.reshape(-1,2)@np.array([[a,b],[-b,a]])
  return -np.log(map_coordinates(ft,xy.T+256,order=1)).mean()
 z=minimize(obj,[1.,0.],method='Powell');print(yr,z.x,z.fun,obj([1,0]))
