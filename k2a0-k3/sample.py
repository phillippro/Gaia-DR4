from query import *
v='gaiadr4.nss_orbital_alternative_validation_criteria_k2_a0'
m='gaiadr4.nss_multiple_orbits'
cols='source_id,period,period2,eccentricity,eccentricity2,t_periastron,t_periastron2,astrometric_jitter,gof,parallax'
qs={'val.csv':f'SELECT source_id,solution_origin,strict_sample,reduced_chi2_with_jitter,hill_ratio FROM {v}', 'main.csv':f"SELECT {cols} FROM {m} WHERE solution_type='OrbitalAlternativeMultiple'",'supp.csv':f"SELECT {cols} FROM {m}_supp WHERE solution_type='OrbitalAlternativeMultiple'"}
def get(k):
 import time,os
 for j in range(6):
  if os.path.exists(k) and open(k).read(9)=='source_id':return
  query((k,esa,qs[k]+' '*j))
  time.sleep(2)
if __name__=='__main__':list(cf.ThreadPoolExecutor(3).map(get,qs))
