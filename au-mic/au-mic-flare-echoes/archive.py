import requests,json,concurrent.futures as cf
def get(v):
 n,u,p=v
 try:
  r=requests.get(u,params=p,timeout=70);print(n,r.status_code,len(r.content),r.content[:120],flush=True);open(n,'wb').write(r.content)
 except Exception as e:print(e)
def run(l):
 with cf.ThreadPoolExecutor(6) as ex:list(ex.map(get,l))
def tap(n,u,q):return(n,u,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
pos="1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',311.2897,-31.3409,0.03))"
if __name__=='__main__':
 run([('mast.json','https://mast.stsci.edu/api/v0/invoke',{'request':json.dumps(dict(service='Mast.Caom.Cone',params=dict(ra=311.2897,dec=-31.3409,radius=.03),format='json',pagesize=10000,page=1))}),tap('eso.csv','https://archive.eso.org/tap_obs/sync','select target_name,obs_id,t_min,t_max,instrument_name,dataproduct_type from ivoa.obscore where '+pos),tap('hst.csv','https://hst.esac.esa.int/tap-server/tap/sync','select * from ivoa.obscore where '+pos),('asas.html','https://asas-sn.osu.edu/variables',{'ra':311.2897,'dec':-31.3409,'radius':.02}),tap('cadc.csv','https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync','select obs_collection,obs_id,t_min,t_max,instrument_name from ivoa.obscore where '+pos)])
