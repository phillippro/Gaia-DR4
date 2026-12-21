import pyarrow.parquet as pq,glob,numpy as np
from astropy.io import fits
for name,reg,x,y in [('AB_Aur','0101',73.941,30.551),('PDS_70','A212',212.042,-41.397)]:
 file=glob.glob('ResidualImage_'+reg+'*.parquet')[0]
 p=pq.ParquetFile(file);print(p.schema.names,p.num_row_groups)
 t=p.read(columns=['ra','dec','source_id'])
 d=np.hypot((t['ra'].to_numpy()-x)*np.cos(np.radians(y)),t['dec'].to_numpy()-y)*3600
 i=d.argmin();r=t.slice(i,1).to_pylist()[0];print(r,d[i]);assert d[i]<10
 for b in p.iter_batches(batch_size=128):
  if i>=len(b):i-=len(b);continue
  row=b.slice(i,1).to_pylist()[0];break
 h=fits.Header(dict(OBJECT=name,SOURCEID=str(r['source_id']),CRVAL1=r['ra'],CRVAL2=r['dec'],CTYPE1='RA---TAN',CTYPE2='DEC--TAN',CDELT1=30/3600000,CDELT2=30/3600000,CRPIX1=51.5,CRPIX2=51.5))
 a=fits.HDUList()
 for k in ['flux_map','flux_error_map','n_obs_map','segregation_mask']:
  v=np.array(row[k],float).reshape(102,102);print(k,np.nanpercentile(v,[0,50,100]))
  j=(fits.ImageHDU if a else fits.PrimaryHDU)(v,header=h);j.name=k
  if k.startswith('flux'):j.header['BUNIT']='electron/s'
  a.append(j)
 a.writeto(name+'.fits',overwrite=True)
