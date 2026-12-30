from field import *
from search import *
from astropy.io.votable import parse_single_table
import zipfile
def read(p):
 z=zipfile.ZipFile(p);return fits.open(io.BytesIO(z.read(z.namelist()[0])))[1].data
rv=read('EPOCH_PARAMETERS_RVS_SINGLE')
ph=read('EPOCH_PHOTOMETRY')
grid=[]
for l in open('mam'):
 v=l.split()
 try:
  T,c,d,g,j,k,m=[float(v[a].rstrip(':')) for a in [1,11,12,13,21,22,30]]
  if 0.07<m<3:grid.append([m,T,g,g+c-d,g-d,j,k])
 except:pass
np.savetxt('grid',sorted(grid))
spectra=parse_single_table('astro/rvs_mean_spectrum.vot').array
for i,s in enumerate(ids.split(',')):
 d=rv[(rv.source_id==int(s))&rv.rv_validity_flag];np.savetxt(f'rv{i}',np.c_[d.obs_time_rv-2739.375,d.radial_velocity,d.radial_velocity_error])
 a=ph[ph.source_id==int(s)]
 g=np.array([np.nanmedian(a[k+'_mag']) for k in ['g','bp','rp']])
 r=pd.read_csv(f's{i}0').iloc[0];b=table(f'x{i}2').iloc[-1]
 np.savetxt(f'sed{i}',np.r_[g,b.Jmag,b.Kmag,r.teff,r.ag])
 spec=spectra[spectra['source_id']==int(s)][0]
 np.savetxt(f'spec{i}',np.c_[spec['flux'],spec['flux_error']])
 print(i,len(d),np.percentile(d.radial_velocity,[0,50,100]),np.median(d.radial_velocity_error),len(a),g, np.nanstd(a.g_mag))
