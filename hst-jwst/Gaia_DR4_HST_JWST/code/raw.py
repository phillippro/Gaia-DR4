from tap import *
from concurrent.futures import ThreadPoolExecutor
def bounds(k):
 return {'a':(0,6917529027641081856,72),'h':(47800,61400,40),'j':(59400,61400,25),'m':(0,6917529027641081856,1)}[k]
def get(arg):
 k,l,u=arg
 path=f'{k}1/{l}_{u}'
 if os.path.exists(path):return
 if os.path.exists(path+'.split'):return split(arg)
 if k in 'am':
  cols='source_id,ra,dec,pmra,pmdec,parallax,parallax_error,acceleration_ra,acceleration_dec,significance,solution_type'
  if k=='m':cols+=',period,semi_major_axis,semi_major_axis_error,eccentricity,period2,semi_major_axis2,semi_major_axis2_error,eccentricity2'
  tab='acceleration_astro' if k=='a' else 'multiple_orbits'
  q=f'select {cols} from gaiadr4.nss_{tab} where source_id>={l} and source_id<{u}'
 else:
  q=f"select obs_id,instrument_name,t_min,t_exptime,em_min,em_max,s_ra,s_dec,s_region from ivoa.obscore where dataproduct_type='image' and calib_level=1 and t_min>={l} and t_min<{u}"
 try:
  if fetch(k,q,path):
   n=open(path,'rb').read().count(b'\n')-1
   if n<100000 and os.path.getsize(path)<99000000:return
   os.remove(path)
  elif os.path.getsize(path+'.err')>120:return
 except Exception as e:print(e,flush=True)
 if u-l>(10**16 if k in 'am' else 25):split(arg)
def split(arg):
 k,l,u=arg;mid=(l+u)//2
 open(f'{k}1/{l}_{u}.split','w').close()
 get((k,l,mid));get((k,mid,u))
def tasks(k):
 l,u,n=bounds(k);os.makedirs(k+'1',exist_ok=True)
 return [(k,l+(u-l)*i//n,l+(u-l)*(i+1)//n) for i in range(n)]
if __name__=='__main__':
 with ThreadPoolExecutor(int(sys.argv[2])) as pool:list(pool.map(get,tasks(sys.argv[1])))
