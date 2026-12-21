import numpy as np,pandas as pd,glob,os,sys,shapely,time
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
def xyz(a,d):
 a,d=np.deg2rad(a),np.deg2rad(d)
 return np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],-1)
def files(k):return sorted(f for f in glob.glob(k+'/*') if '.' not in f)
def frame(f):
 out='cache/'+f.replace('/','-')
 if os.path.isfile(out):return
 a=pd.read_csv(f,dtype={'obs_id':str})
 if not len(a):return
 a=a.dropna(subset=['s_region','s_ra','s_dec']).copy()
 if not len(a):return
 a['mission']=f[0]
 a['n']=a.s_region.str.count(' ')//2
 assert a.s_region.str.startswith('Polygon ').all(), f
 a['rad']=0.
 for n,r in a.groupby('n'):
  v=np.fromstring(' '.join(r.s_region.str.slice(8)),sep=' ').reshape(len(r),int(n),2)
  pts=xyz(v[:,:,0],v[:,:,1]);cen=xyz(r.s_ra,r.s_dec)
  a.loc[r.index,'rad']=np.linalg.norm(pts-cen[:,None,:],axis=2).max(1)
 a.to_pickle(out+'.part');os.replace(out+'.part',out)
def loadg():
 m=pd.read_csv(files('m')[0]);c=pd.read_csv('mm').drop_duplicates('source_id')
 for key in ['all_source_astrometry','all_source_match','gaia_source_environment']:
  if os.path.exists(key):
   z=pd.read_csv(key)
   if 'ra' in z:c=pd.concat([c,z],ignore_index=True).drop_duplicates('source_id')
 m=m.set_index('source_id')
 for col in ['ra','dec','pmra','pmdec','parallax','parallax_error']:m[col]=m[col].fillna(c.set_index('source_id')[col])
 m=m.reset_index();m.to_csv('multi.csv',index=False)
 return m
def inside(g,r):
 t=(r.t_min.values-51544.5)/365.25-17.5
 ra,dec=g.ra.values,g.dec.values
 p=xyz(ra,dec);u=xyz(ra+90,np.zeros(len(ra)));v=np.cross(p,u)
 q=p+((np.nan_to_num(g.pmra.values)[:,None]*u+np.nan_to_num(g.pmdec.values)[:,None]*v)*np.deg2rad(t/3.6e6)[:,None])
 q/=np.linalg.norm(q,axis=1)[:,None]
 n=int(r.n.iloc[0]);z=np.fromstring(' '.join(r.s_region.str.slice(8)),sep=' ').reshape(len(r),int(n),2)
 s=xyz(z[:,:,0],z[:,:,1])
 # gnomonic polygon with propagated source at origin
 ax=np.cross(q,u);ay=np.cross(ax,q)
 dot=lambda a:np.einsum('ijk,ik->ij',s,a)
 pts=np.stack([dot(ay),dot(ax)],-1)/dot(q)[:,:,None]*206264.806
 poly=shapely.polygons(pts);origin=shapely.Point(0,0)
 return shapely.distance(shapely.boundary(poly),origin)*np.where(shapely.covers(poly,origin),1,-1)
def match(g,fr,tree,rad):
 out=[]
 for start in range(0,len(g),60000):
  b=g.iloc[start:start+60000]
  drift=np.nan_to_num(np.hypot(b.pmra,b.pmdec).values)*28/1000+2
  z=xyz(b.ra,b.dec)
  ii=tree.query_ball_point(z,rad+drift/206265)
  lens=np.fromiter(map(len,ii),int)
  if not lens.sum():continue
  i=np.repeat(np.arange(len(b)),lens);j=np.fromiter((x for row in ii for x in row),np.int64)
  k=np.linalg.norm(z[i]-tree.data[j],axis=1)<=fr.rad.values[j]+drift[i]/206265
  if not k.any():continue
  r=fr.iloc[j[k]].reset_index(drop=True);h=b.iloc[i[k]].reset_index(drop=True)
  r['source_id']=h.source_id
  for n,x in r.groupby('n'):
   r.loc[x.index,'edge_arcsec']=inside(h.loc[x.index],x)
  out.append(r[r.edge_arcsec>=-1].drop(columns=['n','rad','s_region']))
 return pd.concat(out,ignore_index=True) if out else pd.DataFrame()
if __name__=='__main__':
 os.makedirs('cache',exist_ok=True)
 with ProcessPoolExecutor(3) as pool:list(pool.map(frame,files('h')+files('j')))
 print(loadg().isna().sum())
