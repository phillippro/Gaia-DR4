import os,pandas as pd,requests,concurrent.futures as cf
os.makedirs('spectra',exist_ok=True)
def fetch(row):
 out='spectra/'+row.file
 if os.path.exists(out) and os.path.getsize(out)==row.bytes:return
 with requests.get(row.url,timeout=240,stream=True) as r:
  r.raise_for_status()
  with open(out+'.part','wb') as f:
   for part in r.iter_content(1024*256):f.write(part)
 assert os.path.getsize(out+'.part')==row.bytes
 os.replace(out+'.part',out)
with cf.ThreadPoolExecutor(3) as ex:list(ex.map(fetch,pd.read_csv('manifest.csv').itertuples()))
