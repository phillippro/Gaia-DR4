from pathlib import Path
from astropy.table import Table
import numpy as np, xml.etree.ElementTree as ET,csv
with open("audit.csv","w") as out:
 w=csv.writer(out);w.writerow("source_id transit_rows unique_transits finite_al_positive_error agis_used_valid median_formal_error_mas".split())
 for g in sorted(Path("data").glob("[0-9]*.xml")):
  sid=ET.parse(g).find(".//{*}PARAM[@name='source_id']").get('value')
  assert sid==g.stem
  t=Table.read(g,format="votable")
  def vec(k):return np.ma.concatenate([x for x in t[k]])
  a=vec("centroid_pos_al");e=vec("centroid_pos_error_al")
  m=(np.isfinite(a)&np.isfinite(e)&(e>0)).filled(False)
  u=m&vec("used_by_agis_al").filled(False).astype(bool)
  w.writerow([sid,len(t),len(set(t['transit_id'])),m.sum(),u.sum(),round(float(np.median(e.data[u])),4)])
with open("rv_audit.csv","w") as out:
 w=csv.writer(out);w.writerow("source_id rows finite finite_flag_true error_median_flag_true_kms".split())
 for g in sorted(Path("data").glob("r*.xml")):
  sid=ET.parse(g).find(".//{*}PARAM[@name='source_id']").get('value')
  assert sid==g.stem[1:]
  t=Table.read(g,format="votable")
  m=np.isfinite(t["radial_velocity"].filled(np.nan))
  v=m&t["rv_validity_flag"].filled(False)
  w.writerow([sid,len(t),m.sum(),v.sum(),round(float(np.ma.median(t['radial_velocity_error'][v])),3) if v.any() else 'NA'])
