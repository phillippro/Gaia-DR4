import requests,concurrent.futures
def dl(p):
 for url in ['https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/data/pub/CFHT/'+p+'i.fits','https://ws-cadc.canfar.net/data/pub/CFHT/'+p+'i.fits.fz']:
  try:
   r=requests.get(url,timeout=28);print(p,r.status_code,len(r.content),r.content[:24],flush=True)
   if r.content.startswith(b'SIMPLE'):open(p+'.fits','wb').write(r.content);return
  except Exception as e:print(e)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(dl,['3107532','3168566','3168705','3169374','3252248']))
