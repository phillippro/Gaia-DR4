import json,requests,concurrent.futures as cf,os
def grab(r):
 try:
  fn=str(r['id'])+'.fz'
  if os.path.exists(fn):return
  x=requests.get(r['url'],timeout=100);print(fn,x.status_code,len(x.content),x.content[:18],flush=True)
  if x.content.startswith(b'SIMPLE'):open(fn,'wb').write(x.content)
 except Exception as e:print(type(e))
if __name__=='__main__':
 a=json.load(open('req91.json'))['results']
 with cf.ThreadPoolExecutor(4) as ex:list(ex.map(grab,a[:4]))
