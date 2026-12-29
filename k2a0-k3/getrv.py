from pathlib import Path
import requests,io,zipfile,pandas as pd
sid=1310908754150989824
r=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(REQUEST='DOWNLOAD',DATA_STRUCTURE='DATAMODEL_GAIA',RETRIEVAL_TYPE='EPOCH_PARAMETERS_RVS_SINGLE',RELEASE='Gaia DR4',ID=str(sid),FORMAT='csv',USE_ZIP='true'),timeout=400)
r.raise_for_status()
b=io.BytesIO(r.content)
if zipfile.is_zipfile(b):
 with zipfile.ZipFile(b) as z:d=pd.concat([pd.read_csv(z.open(f)) for f in z.namelist() if f.endswith('.csv')])
else:b.seek(0);d=pd.read_csv(b)
assert set(d.source_id)=={sid}
d.to_csv('rv.csv',index=False)
