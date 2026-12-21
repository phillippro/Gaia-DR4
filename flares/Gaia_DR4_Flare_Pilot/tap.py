import requests,concurrent.futures as cf
def run(p):
 name,u,q=p
 try:
  r=requests.get(u,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=95)
  print(name,r.status_code,len(r.content),r.content[:170],flush=True);open(name,'wb').write(r.content)
 except Exception as e:print(name,e,flush=True)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(5) as pool:
  list(pool.map(run,[(str(i)+'.csv',u,'SELECT TOP 100000 source_id,num_flares FROM gaiadr4.vari_flaring_star') for i,u in enumerate(['https://gea.esac.esa.int/tap-server/tap/sync','https://gaia.aip.de/tap/sync','https://gaia.ari.uni-heidelberg.de/tap/sync','https://gaia.esac.esa.int/tap-server/tap/sync'])]))
