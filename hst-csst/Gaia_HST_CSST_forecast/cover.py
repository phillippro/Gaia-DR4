import requests,pandas as pd,numpy as np,concurrent.futures as cf
a=pd.read_csv('../upload/targets.csv',dtype={'source_id':str})
def check(i):
 b=a.iloc[i:i+12]
 q="SELECT TOP 5000 obs_id,instrument_name,t_min,t_max,s_ra,s_dec,s_region FROM ivoa.obscore WHERE "+' OR '.join("1=INTERSECTS(s_region,CIRCLE('ICRS',%.9f,%.9f,%.8f))"%(r.ra,r.dec,(3+28*np.hypot(r.pmra,r.pmdec)/1000)/3600) for r in b.itertuples())
 for j in range(2):
  try:
   r=requests.get('https://hst.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=55)
   if r.text.startswith('obs_id'):break
  except Exception: continue
 if r.text.startswith('obs_id'):open('foot%d.csv'%i,'wb').write(r.content)
 print(i,r.status_code,len(r.content),r.text[:85],flush=True)
with cf.ThreadPoolExecutor(4) as ex:list(ex.map(check,range(0,len(a),12)))
