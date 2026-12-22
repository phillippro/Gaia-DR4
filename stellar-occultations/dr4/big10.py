import requests,pandas as pd
from io import BytesIO
ids=[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,120,121,122,123,124,125,126,127,128,129]
q='SELECT s.number_mp,o.source_id,o.transit_id,o.observation_id,o.epoch,o.ra,o.dec,o.g_mag,o.fov,o.astrometric_outcome_ccd FROM gaiadr4.sso_observation AS o JOIN gaiadr4.sso_source AS s ON o.source_id=s.source_id WHERE s.number_mp IN ('+','.join(map(str,ids))+') AND s.type=3'
r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=170)
r.raise_for_status()
tab=pd.read_csv(BytesIO(r.content))
assert set(tab.number_mp)==set(ids) and len(tab)<50000
print('matched CCDs',len(tab))
with open('sso_b.csv','wb') as fp:fp.write(r.content)
