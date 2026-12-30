import io
from pathlib import Path
import numpy as np,time,sys
from astropy.io import fits
from astropy.io.votable import parse_single_table
def parse(f):
 v=parse_single_table(io.BytesIO(Path(f).read_bytes().replace(b'None',b'False'))).array
 for sid in np.unique(v['source_id'].data):
  p=Path('fits')/(str(sid)+'_EPOCH_ASTROMETRY.fits')
  if p.exists():continue
  idx=np.nonzero(v['source_id'].data==sid)[0]
  cols=[]
  for k,fmt in zip('source_id transit_id obs_time_bary_corr parallax_factor_al obs_time_tcb scan_pos_angle centroid_pos_al centroid_pos_error_al used_by_agis_al gates'.split(),['K','K','D','D','10K','10D','10D','10D','10L','10I']):
   z=v[k][idx]
   if fmt.startswith('10'):
    z=np.array([np.ma.filled(x,0 if fmt[-1]!='D' else np.nan) for x in z])
   else:z=z.filled(0 if fmt=='K' else np.nan)
   cols.append(fits.Column(name=k,format=fmt,array=z))
  tmp=p.with_suffix('.tmp');fits.BinTableHDU.from_columns(cols).writeto(tmp,overwrite=True);tmp.replace(p)
 print(f,len(list(Path('fits').glob('*.fits'))),flush=True)
Path('fits').mkdir(exist_ok=True)
seen=set()
while True:
 for f in sorted(Path('astro').glob('[012].vot')):
  if f not in seen:
   try:parse(str(f))
   except Exception as err:print(f,repr(err),flush=True)
   seen.add(f)
 if len(sys.argv)==1 or "once" in sys.argv or len(list(Path('fits').glob('*.fits')))>=1102:break
 time.sleep(4)
