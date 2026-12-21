import pandas as pd,numpy as np,json
from pathlib import Path
a=pd.read_csv('cleanq').dropna(subset=['parallax','parallax_error','tentative_parallax_bias'])
x=(a.ra-94.2787658)*np.cos(np.deg2rad(23.73));y=a.dec-23.7302172
a['r']=np.hypot(x,y);a['sector']=np.floor((np.arctan2(y,x)+np.pi)/(2*np.pi)*8).clip(0,7)
a['res']=a.parallax-a.tentative_parallax_bias
def stats(d):
 w=d.parallax_error**-2
 mean=np.average(d.res,weights=w); chi=sum(w*(d.res-mean)**2)/(len(d)-1)
 formal=np.sqrt(max(1,chi)/sum(w))
 b=[]
 for v in sorted(d.sector.unique()):
  m=d.sector!=v;b.append(np.average(d.res[m],weights=w[m]))
 block=np.std(b)*np.sqrt(len(b)-1)
 return [len(d),mean,formal,block,max(formal,block),d.phot_g_mean_mag.min(),d.phot_g_mean_mag.median(),d.phot_g_mean_mag.max()]
for r in [1,2,3.02]:
 v=stats(a[a.r<r]);print(r,v)
Path('qsummary.json').write_text(json.dumps(dict(offset=v[1],se=v[4],formal=v[2],block=v[3],n=v[0])))
