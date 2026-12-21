from tap import fetch
import pandas as pd,concurrent.futures as cf
names=['acc_search','pairs','orbit_search']
ids=sorted(set(v for n in names for v in pd.read_csv('result/'+n+'.csv').query('`pass`==True').source_id))
z='('+','.join(map(str,ids))+')'
with cf.ThreadPoolExecutor(2) as p:
 f=p.submit(fetch,'a','SELECT TOP 150 source_id,acceleration_ra,acceleration_dec,acceleration_ra_error,acceleration_dec_error,derivative_acceleration_ra,derivative_acceleration_dec,gof,efficiency,blended,flags FROM gaiadr4.nss_acceleration_astro WHERE source_id IN '+z,'result/diagnostics.csv')
 g=p.submit(fetch,'a','SELECT TOP 150 source_id,radial_velocity,radial_velocity_error,phot_g_mean_mag,bp_rp FROM gaiadr4.gaia_source WHERE source_id IN '+z,'result/rv.csv')
