from pull import *
j={}
for i,s in enumerate(ids.split(',')):
 for k,t in enumerate(['gaia_source','hipparcos2_best_neighbour','nss_masses','nss_multiple_orbits']):
  j[f's{i}{k}']=tap(f'SELECT TOP 1 * FROM gaiadr4.{t} WHERE source_id={s}')
 j[f'd{i}']=tap(f'select top 1 * from gaiadr3.gaia_source where source_id={s}')
 j[f'v{i}']=('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-source':'I/355/gaiadr3','Source':s})
pool(j)
