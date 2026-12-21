import requests
q="select * from koa_nirc2 where 1=contains(point('ICRS',ra,dec),circle('ICRS',292.247186,47.969544,0.02))"
r=requests.get('https://koa.ipac.caltech.edu/TAP/sync',params=dict(query=q,format='csv',request='doQuery',lang='ADQL'),timeout=150)
open('koa.csv','wb').write(r.content);print(len(r.content),r.text[:260])
