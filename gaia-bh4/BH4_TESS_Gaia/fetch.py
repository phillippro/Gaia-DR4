import requests,concurrent.futures as cf,os
def get(z):
 s,k=z
 p=f'{s:04d}'
 name=f'hlsp_qlp_tess_ffi_s{p}-0000000245342563_tess_v01_llc.fits'
 path=f'hlsp/qlp/s{p}/0000/0002/4534/2563/'+name
 u=[f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=199.56075&dec=-49.64590&y=9&x=9&units=px&sector={s}',f'https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/{path[5:]}',f'https://archive.stsci.edu/missions/{path}'][k]
 try:
  a=requests.get(u,timeout=130);print(s,k,a.status_code,len(a.content),a.content[:50],flush=True)
  if a.content[:2] in [b'PK',b'SI']:open(f'{s}.'+('zip' if not k else 'fits'),'wb').write(a.content)
 except Exception as e: print(s,str(e)[:50])
with cf.ThreadPoolExecutor(10) as pool:list(pool.map(get,[(s,k) for k in range(2) for s in [11,37,38,64,99,100,101,102]]))
