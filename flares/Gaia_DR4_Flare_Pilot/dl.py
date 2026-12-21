from tap import *
import csv,sys,os
def dl(arg):
 ids,kind,tag=arg
 try:
  r=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(ID=','.join(ids),RELEASE='Gaia DR4',RETRIEVAL_TYPE='EPOCH_'+kind,DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT='votable'),timeout=120)
  print(tag,kind,r.status_code,len(r.content),r.content[:80],flush=True);open(tag+kind+'.zip','wb').write(r.content)
 except Exception as e:print(e)
def fetch(ids,tag):
 open(tag+'.ids','w').write(','.join(ids))
 with cf.ThreadPoolExecutor(4) as pool:
  list(pool.map(lambda k:dl((ids,k,tag)),['ASTROMETRY','PHOTOMETRY','PHOTOMETRY_CCD']))
def rows(f):return list(csv.DictReader(open(f+'.csv')))
if __name__=='__main__':
 ids=[i['source_id'] for i in rows('m_vim_fl')+rows('high')[:5]]
 fetch(ids,'p')
