import requests,concurrent.futures as cf,pathlib
ids='1183288920550744576,6127163858734511488,5655205639330731520'
def tap(q):return ('https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
def download(z):
 f,(url,p)=z
 try:
  if pathlib.Path(f).exists():return
  r=requests.get(url,params=p,timeout=100);print(f,r.status_code,len(r.content),r.content[:90],flush=True)
  if r.ok:pathlib.Path(f).write_bytes(r.content)
 except Exception as e:print(f,e)
def pool(j):
 with cf.ThreadPoolExecutor(10) as ex:list(ex.map(download,j.items()))
def dl(i,p):return ('https://gea.esac.esa.int/data-server/data',dict(VALID_DATA='false',ID=i,RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT='fits',RETRIEVAL_TYPE=p,USE_ZIP_ALWAYS='true'))
if __name__=='__main__':
 j={'stars':tap('select * from gaiadr4.gaia_source where source_id in ('+ids+')')}
 for p in ['EPOCH_PARAMETERS_RVS_SINGLE','EPOCH_PHOTOMETRY','XP_CONTINUOUS','RVS','EPOCH_ASTROMETRY','XP_SAMPLED']:j[p]=dl(ids,p)
 pool(j)
