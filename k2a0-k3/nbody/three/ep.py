from astropy.io.votable import parse_single_table
from pull import ids
import numpy as np
d=parse_single_table('astro/rvs_epoch_spectrum.vot').array
for i,s in enumerate(ids.split(',')):
 a=d[d['source_id']==int(s)]
 t=np.loadtxt('rv%d'%i)[:,0]
 ix=np.abs(t[:,None]-(a['obs_time_rv'].data-2739.375))
 print(i,len(a),np.max(ix.min(1)),len(a['flux'][0]),a['is_contaminated'].sum(),a['obs_time_rv'][:2],a['index'][0][:6])
 z=a[ix.argmin(1)]
 y,e=[np.array([np.ma.filled(row,np.nan) for row in z[k]]) for k in ('flux','flux_error')]
 print(np.nanpercentile(y,[1,50,99]),np.nanmedian(e))
 np.savez('ep%d'%i,y=y,e=e,t=t,cont=z['is_contaminated'].data)
mean=parse_single_table('astro/rvs_mean_spectrum.vot').array
for i,s in enumerate(ids.split(',')):
 row=mean[mean['source_id']==int(s)][0]
 np.savetxt(f'spec{i}',np.c_[row['flux'],row['flux_error']])
