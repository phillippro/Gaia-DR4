import requests,concurrent.futures
def run(inst):
 q=f"select koaid,object,ra,dec,date_obs from koa_{inst} where 1=contains(point('ICRS',ra,dec),circle('ICRS',292.247186,47.969544,0.01))"
 r=requests.get('https://koa.ipac.caltech.edu/TAP/sync',params=dict(query=q,format='csv',request='doQuery',lang='ADQL'),timeout=90)
 print(inst,r.status_code,r.text[:480]);open(inst+'.koa','w').write(r.text)
with concurrent.futures.ThreadPoolExecutor(2) as ex:list(ex.map(run,['hires','kpf']))
