import requests,time,os,sys
def tap(q,fn,limit=1000000,timeout=100):
 for a in range(4):
  try:
   url='https://gea.esac.esa.int/tap-server/tap/sync'
   r=requests.get(url,params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','MAXREC':limit,'QUERY':q},timeout=timeout,stream=True)
   if r.status_code!=200:raise ValueError((r.status_code,r.text[:900]))
   with open(fn+'.part','wb') as f:
    for z in r.iter_content(2**17):f.write(z)
   with open(fn+'.part','rb') as f:
    t=f.read(512)
    if t.startswith(b'<') or not t: raise ValueError(t)
    f.seek(-1,2)
    if f.read()!=b'\n': raise ValueError("bad end")
   os.replace(fn+'.part',fn)
   print(fn,os.stat(fn).st_size,t[:120],flush=True)
   return
  except Exception as e:
   print(fn, str(e)[:1000],flush=True)
   if a==3:raise
   time.sleep(2+2**a)
if __name__=='__main__':tap(*sys.argv[1:])
