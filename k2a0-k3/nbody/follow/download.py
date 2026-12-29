from concurrent.futures import ThreadPoolExecutor
import requests, pathlib
def get(p):
 name,url=p
 try:
  r=requests.get(url,timeout=130);print(name,r.status_code,len(r.content),r.content[:40],flush=True)
  if r.ok:pathlib.Path(name).write_bytes(r.content)
 except Exception as e:print(name,str(e),flush=True)
def visit(m):
 f=f'apVisit-dr17-11823-{m}-172.fits'
 return f,'https://dr17.sdss.org/sas/dr17/apogee/spectro/redux/dr17/visit/apo25m/048+41_MGA/11823/'+str(m)+'/'+f
def viz(c):
 return c.replace('/','_')+'.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+requests.compat.urlencode({'-source':c,'-c':'249.46639696 +28.53227704','-c.rs':'7','-out.max':100,'-out.all':1})
if __name__=='__main__':
 jobs=[visit(m) for m in [58607,58612,58617,58631]]+[viz(c) for c in ['II/246/out','II/328/allwise','I/355/gaiadr3','II/311/wise','I/355/paramp']]+[('mam.txt','https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt')]
 with ThreadPoolExecutor(6) as p:list(p.map(get,jobs))
