from tap import *
import glob,pandas as pd,numpy as np,concurrent.futures as cf
os.makedirs('ext',exist_ok=True)
def ids():
 return sorted(set(int(r.split(',')[-2]) for f in glob.glob('done/*') if os.path.getsize(f)>90 for r in open(f).read().splitlines()[1:]))
def take(job):
 k,part=job
 p='ext/'+k+str(part[0])+'_'+str(part[-1])
 z='('+','.join(map(str,part))+')'
 if k=='g':q=f"select source_id,phot_g_mean_mag,bp_rp,astrometry_origin,unreliable_astrometry from gaiadr4.gaia_source where source_id in {z}"
 else:q=f"select source_id,source_id_secondary,separation,position_angle,parallax,parallax_significance,physical_flags,solution_type from gaiadr4.nss_resolved_pair where source_id in {z} or source_id_secondary in {z}"
 try:
  if fetch('a',q,p):open(p+'.list','w').write('\n'.join(map(str,part)))
 except Exception as e:print(e)
if __name__=='__main__':
 target=ids();print(len(target),flush=True)
 jobs=[]
 for k,size in [('g',280),('r',135)]:
  old=set(int(v) for f in glob.glob('ext/'+k+'*.list') for v in open(f))
  a=sorted(set(target)-old)
  jobs.extend([(k,a[i:i+size]) for i in range(0,len(a),size)])
 with cf.ThreadPoolExecutor(5) as pool:list(pool.map(take,jobs))
