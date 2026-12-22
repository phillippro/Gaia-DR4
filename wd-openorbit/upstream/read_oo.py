import pandas as pd,numpy as np,io,time,hashlib
from astropy.io import fits
from get_openorbit import sha,size
from pathlib import Path
block=16*1024**2
from gaia import phot
def run():
 digest=hashlib.sha256()
 Path('stage/oo').mkdir(parents=True,exist_ok=True)
 stream=Path('OpenOrbit_v2.4.fits').open('rb')
 count=0; prev=-1;good=0;ng=0
 for i in range((size+block-1)//block):
  buf=stream.read(block); digest.update(buf)
  if not i:
   with fits.open(io.BytesIO(buf),memmap=False) as f:
    dt=f[1].columns.dtype.newbyteorder('>')
    assert f[1].header['NAXIS2']==4141690 and dt.itemsize==1259
    buf=buf[f[1].fileinfo()['datLoc']:]
  else:buf=rem+buf
  n=min(len(buf)//1259,4141690-count)
  v=np.frombuffer(buf,dtype=dt,count=n); rem=buf[n*1259:]
  names=['source_id','flag_bits','period_days','sigma_period_days','a0_mas','sigma_a0_mas','eccentricity','inclination_deg','parallax_fitted_mas','sigma_parallax_mas','parallax_corrected_mas','n_epochs','reduced_chi2_orbit','F2_gaiamock_binned','gap','runner_up_period','mass_function_msun','ra','dec','sigma_eccentricity','unreliable_astrometry','rv_expected_sig_to_noise']+phot.replace('visibility_periods_used','gaia_visibility_periods_used').split()
  a=pd.DataFrame({s:v[s].astype(v[s].dtype.newbyteorder('=')) for s in names})
  for s in ('unreliable_g_photometry','rv_assumed_sb2','unreliable_astrometry'):a[s]=a[s]==84
  assert a.source_id.iloc[0]>prev and np.all(np.diff(a.source_id)>0)
  prev=a.source_id.iloc[-1];count+=len(a);good+=(a.flag_bits==0).sum();ng+=(a.phot_g_mean_mag<16).sum()
  a.rename(columns={'gaia_visibility_periods_used':'visibility_periods_used','period_days':'period','sigma_period_days':'period_error','a0_mas':'semi_major_axis','sigma_a0_mas':'semi_major_axis_error','parallax_fitted_mas':'parallax','sigma_parallax_mas':'parallax_error','inclination_deg':'inclination','F2_gaiamock_binned':'gof'},inplace=True)
  a.to_parquet('stage/oo/part%03d.parquet'%i,compression='zstd',index=False)
  if i%40==0:print(i,count,good,ng,flush=True)
 print(digest.hexdigest(),count,good,ng,flush=True)
 assert digest.hexdigest()==sha and count==4141690 and good==3670350 and ng==3298060
 stream.close()
if __name__=='__main__':run()
