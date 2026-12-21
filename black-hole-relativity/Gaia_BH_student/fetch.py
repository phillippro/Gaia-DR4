from pathlib import Path
import requests,csv,xml.etree.ElementTree as ET
from astropy.table import Table
from io import BytesIO
out=Path('refetch');out.mkdir(exist_ok=True)
for row in csv.DictReader(open('audit.csv')):
 sid=row['source_id']
 for prefix,kind in [('','EPOCH_ASTROMETRY'),('r','EPOCH_PARAMETERS_RVS_SINGLE')]:
  try:
   res=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(ID='Gaia DR4 '+sid,RETRIEVAL_TYPE=kind,FORMAT='VOTABLE',DATA_STRUCTURE='DATAMODEL_STANDARD'),timeout=180)
   res.raise_for_status()
   assert ET.fromstring(res.content).find(".//{*}PARAM[@name='source_id']").get('value')==sid
   t=Table.read(BytesIO(res.content),format='votable')
   print(sid,kind,len(t))
   (out/(prefix+sid+'.xml')).write_bytes(res.content)
  except Exception as exc: print('failed',sid,kind,repr(exc))
