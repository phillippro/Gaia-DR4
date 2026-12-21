from get import *
def one(id):
 u='https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID='+id+'&RELEASE=Gaia%20DR4&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_STANDARD'
 try:
  d=urllib.request.urlopen(u,timeout=100).read()
  if d.startswith(b'solution_id'):open(id+'.csv','wb').write(d)
  print(id,len(d),d[:20])
 except Exception as e: print(e)
with concurrent.futures.ThreadPoolExecutor(4) as p:list(p.map(one,ids.split(',')[1:]))
