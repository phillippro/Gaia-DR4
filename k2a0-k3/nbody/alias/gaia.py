from fetch import *
import zipfile,io
def gaia(p):
 try:
  r=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(VALID_DATA='false',ID='1310908754150989824',RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT='fits',RETRIEVAL_TYPE=p,USE_ZIP_ALWAYS='true'),timeout=120)
  print(p,r.status_code,len(r.content),r.content[:60],flush=True)
  if r.ok:
   z=zipfile.ZipFile(io.BytesIO(r.content))
   for f in z.namelist():
    if f.lower().endswith('.fits'):pathlib.Path(p+'.fits').write_bytes(z.read(f))
 except Exception as e:print(e)
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(gaia,['EPOCH_PHOTOMETRY','EPOCH_PHOTOMETRY_CCD']))
