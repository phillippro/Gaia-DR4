from astropy.io import fits
import glob,os,shutil
for f in glob.glob('*fits'):
 if not f.startswith('jw'):shutil.copy(f,'replay/'+f)
 elif 'nrcb1' in f:
  with fits.open(f) as hd:
   for h in hd[1:]:
    if h.name in ['SCI','DQ']:
     h.data[:1450,:]=0;h.data[:,850:]=0
   fits.HDUList([hd[0],hd['SCI'],hd['DQ']]).writeto('replay/'+f,overwrite=True,checksum=True)
