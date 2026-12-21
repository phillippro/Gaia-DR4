import requests
q="select * from koa_nirc2 where koaid like 'N2.20120814%' and fwiname='Kp'"
r=requests.get('https://koa.ipac.caltech.edu/TAP/sync',params=dict(query=q,format='csv',request='doQuery',lang='ADQL'),timeout=150)
open('night12.csv','wb').write(r.content);print(len(r.content),r.text[:260])
