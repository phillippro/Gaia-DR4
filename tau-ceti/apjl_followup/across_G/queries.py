import json,csv,hashlib
from pathlib import Path
from urllib.parse import urlencode
def tap(q):
 return 'https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=2000000,QUERY=q))
def epochs(ids):
 return 'https://gea.esac.esa.int/data-server/data?'+urlencode(dict(ID=','.join(ids),RELEASE='Gaia DR4',RETRIEVAL_TYPE='EPOCH_ASTROMETRY',FORMAT='csv',DATA_STRUCTURE='DATAMODEL_GAIA'))
bins=[(6,7,1139766,70000000),(7,9,1139766,15000000),(9,12,59575,5000000),(12,15,5851,1000000),(15,18,685,500000),(18,25,114,500000)]
def catalog():
 d={}
 for l,h,r,c in bins:
  sql=f"""SELECT TOP 120 g.source_id,g.random_index,g.phot_g_mean_mag,g.bp_rp,g.ecl_lat,g.ecl_lon,g.parallax,g.radial_velocity,g.ruwe,g.astrometric_n_good_obs_al,f.has_epoch_astrometry FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON g.source_id=f.source_id WHERE g.random_index>{r} AND g.random_index<{c} AND g.phot_g_mean_mag>={l} AND g.phot_g_mean_mag<{h} AND f.has_epoch_astrometry='true' ORDER BY g.random_index"""
  d[f'catalog_{l:02}.csv']=tap(sql)
 return d
if __name__=='__main__':
 Path('inputs/queries.json').write_text(json.dumps(catalog(),indent=2)+'\n')
