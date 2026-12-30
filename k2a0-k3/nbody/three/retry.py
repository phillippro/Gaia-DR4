from pull import *
for a in range(5):
 j={}
 for i,s in enumerate(ids.split(',')):
  for k,t in enumerate(['gaia_source','nss_masses']):
   j[f's{i}{2*k}']=tap(f'select * from gaiadr4.{t} where source_id={s}'+' '*a)
 pool(j)
