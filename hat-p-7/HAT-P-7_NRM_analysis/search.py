import requests,pandas as pd
q="""select koaid,targname,object,ra,dec,filter from koa_nirc2 where fwoname='9holeMsk' and (targname in ('KOI0002','KOI-0002','HAT-P-7','HAT-P-7A','Hat-P-7','HAT-P7','KOI2'))"""
r=requests.get('https://koa.ipac.caltech.edu/TAP/sync',params=dict(query=q,format='csv',request='doQuery',lang='ADQL'),timeout=90)
open('masksearch.csv','wb').write(r.content);print(r.text[:220],len(r.content))
