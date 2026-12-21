from getid import *
import os,zipfile,io,time
def fetch(args):
 name,s,ccd=args
 if os.path.exists(name):return
 u=dat(','.join(s)).replace('STANDARD','GAIA').replace('EPOCH_PHOTOMETRY','EPOCH_PHOTOMETRY_CCD' if ccd else 'EPOCH_PHOTOMETRY')
 for i in range(3):
  try:
   r=requests.get(u+['&USE_ZIP_ALWAYS=true','','&USE_ZIP_ALWAYS=false'][i],timeout=165)
   b=r.content
   if b.startswith(b'PK'):
    z=zipfile.ZipFile(io.BytesIO(b));ll=[z.read(k) for k in z.namelist() if k.endswith('csv')];b=b'\n'.join([ll[0].strip()]+[a.split(b'\n',1)[1].strip() for a in ll[1:]])
   if b.startswith(b'solution_id,source_id'):
    f=pd.read_csv(io.BytesIO(b),dtype={'source_id':str});assert set(f.source_id)<=set(s)
    print(name,len(f),f.source_id.nunique(),flush=True);open(name,'wb').write(b);return
   print(name,r.status_code,len(b),b[:40],flush=True)
  except Exception as e:print(name,e,flush=True)
  time.sleep(2)
def batch(ids,pre='epoch',step=50,ccd=False):
 list(cf.ThreadPoolExecutor(3).map(fetch,[(pre+str(i//step)+'.csv',ids[i:i+step],ccd) for i in range(0,len(ids),step)]))
if __name__=='__main__':batch(list(pd.read_csv('targets.csv',dtype=str).source_id))
