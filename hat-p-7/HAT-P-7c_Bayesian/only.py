import requests,concurrent.futures
def run(inst):
 q=f"select * from koa_reduced_data where instrument='KPF' and targname='HAT-P-7' and filetype='FITS'"
 r=requests.get('https://koa.ipac.caltech.edu/TAP/sync',params=dict(query=q,format='csv',request='doQuery',lang='ADQL'),timeout=90)
 print(inst,r.status_code,r.text[:480]);open(inst+'.onlyfits','w').write(r.text)
with concurrent.futures.ThreadPoolExecutor(2) as ex:list(ex.map(run,["kpf"]))
