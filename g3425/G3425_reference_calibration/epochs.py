from pathlib import Path
import pandas as pd,numpy as np,requests,concurrent.futures
from queries import run
p=Path('epochs');p.mkdir(exist_ok=True)
d=pd.read_csv('refs',dtype={'source_id':str});d['sep_deg']=np.hypot((d.ra-94.2787658)*np.cos(np.radians(23.73)),d.dec-23.7302172)
d=d[(d.source_id!='3425577610762832384') & (d.sep_deg<1)].sort_values('sep_deg').head(30);d.to_csv('sample.csv',index=False)
def get(s):
 for i in range(2):
  try:
   r=requests.get('https://gea.esac.esa.int/data-server/data',params={'RELEASE':'Gaia DR4','ID':s,'RETRIEVAL_TYPE':'EPOCH_ASTROMETRY','FORMAT':'csv'},timeout=40)
   if r.content.startswith(b'solution_id,') and s.encode() in r.content:(p/(s+'.csv')).write_bytes(r.content);return True
  except requests.RequestException:pass
 return False
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
 anchor=ex.submit(run,'anchors',"select g.source_id,g.ra,g.dec,g.parallax,g.parallax_error,g.tentative_parallax_bias,g.phot_g_mean_mag,g.bp_rp,g.ruwe from gaiadr4.gaia_source as g join gaiadr4.gaia_crf4 as c on g.source_id=c.source_id where 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',94.2787658,23.7302172,3.0)) and g.ruwe<1.2")
 print('recovered',sum(ex.map(get,d.source_id)),len(d))
