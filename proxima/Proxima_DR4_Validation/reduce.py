import numpy as np,pandas as pd,glob,zipfile,io,gzip
def data(f):
 for b in ([z.read(i) for z in [zipfile.ZipFile(f)] for i in z.namelist() if not i.endswith('/')] if zipfile.is_zipfile(f) else [open(f,'rb').read()]):
  if b[:2]==b'\x1f\x8b':b=gzip.decompress(b)
  yield pd.read_csv(io.BytesIO(b))
def reduce(d,pro=False):
 d=d.reset_index(drop=True);cols='obs_time_tcb scan_pos_angle centroid_pos_al centroid_pos_error_al used_by_agis_al colour_factor_al gates'.split()
 for k in cols:d[k]=d[k].str.strip('()').str.split(', ')
 a=d.explode(cols);a=a[a.used_by_agis_al=='true'].copy()
 for k in cols:
  if k!='used_by_agis_al':a[k]=pd.to_numeric(a[k],errors='coerce')
 tt=a.obs_time_tcb*1e-9
 u=((tt+a.obs_time_bary_corr*1e-9)/86400-2739.375)/365.25
 s=np.sin(np.deg2rad(a.scan_pos_angle));c=np.cos(np.deg2rad(a.scan_pos_angle))
 X=np.array([s,c,a.parallax_factor_al,s*u,c*u,a.colour_factor_al]).T
 y=a.centroid_pos_al.values.copy();er=a.centroid_pos_error_al.values
 if pro:y*=1+768.024*(-21.942726/4.74047*u-a.obs_time_bary_corr*1e-9/499.00478)/206264806
 w=1/er
 for _ in range(3 if not pro else 1):
  b=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0];res=y-X@b
  w=np.minimum(1,3*er/(abs(res)+1e-10))/er
 z=pd.DataFrame(dict(time=tt,res=res,theta=a.scan_pos_angle,gate=a.gates,err2=er**2)).groupby(level=0)
 g=z.mean();g['sig']=np.sqrt(g.err2/z.size());g['id']=int(d.source_id.iloc[0]);return g
tar=reduce(pd.read_csv('csv.data'),True);tar.to_csv('target.csv',index=False)
assert np.max(abs(tar.res-np.loadtxt('al.txt')[:,7]))<1e-6
out=[]
for f in glob.glob('sample/ref*.dat'):
 for df in data(f):
  for id,d in df.groupby('source_id'):
   if id!=5853498713190525696 and len(d)>40:out.append(reduce(d))
print(len(out));pd.concat(out).drop_duplicates(['id','time']).to_csv('field.csv',index=False)
