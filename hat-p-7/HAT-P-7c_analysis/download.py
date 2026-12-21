import pandas as pd,requests,concurrent.futures as cf,os,time
d=pd.read_csv('koa.csv');d=d[~d.object.str.contains('0268')];d.to_csv('keck.csv',index=False);os.makedirs('data',exist_ok=True)
def fetch(r):
 p='data/'+r.koaid
 if os.path.exists(p):return
 for k in range(3):
  try:
   a=requests.get('https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand='+r.filehand,timeout=90)
   if a.content.startswith(b'SIMPLE'):
    open(p,'wb').write(a.content);return
  except Exception:pass
 print('failed',p,a.content[:80] if 'a' in locals() else '',flush=True)
if __name__=='__main__':
 print(d.groupby(['date_obs','filter','itime','coadds']).size(),flush=True)
 with cf.ThreadPoolExecutor(10) as ex:list(ex.map(fetch,d.sort_values('filter',ascending=False).itertuples()))
