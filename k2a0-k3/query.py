import requests,concurrent.futures as cf
def query(p):
 i,url,q=p
 try:
  r=requests.get(url,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=45)
  open(str(i),'w').write(r.text)
  print(i,r.status_code,r.text[-900:],flush=True)
 except Exception as e:print(e)
esa='https://gea.esac.esa.int/tap-server/tap/sync'
ari='https://gaia.ari.uni-heidelberg.de/tap/sync'
q="SELECT table_name FROM TAP_SCHEMA.tables WHERE table_name LIKE 'gaiadr4.nss%'"
s="SELECT nss_solution_type, count(*) AS n FROM gaiadr4.nss_two_body_orbit GROUP BY nss_solution_type"
if __name__=='__main__':list(cf.ThreadPoolExecutor().map(query,[(1,esa,q),(2,ari,q),(3,esa,s),(4,ari,s)]))
