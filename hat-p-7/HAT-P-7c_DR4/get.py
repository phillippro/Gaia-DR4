import requests,concurrent.futures
def fetch(pair):
 name,q=pair
 r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=100)
 open(name+'.csv','wb').write(r.content);print(name,r.url,len(r.content),r.text[:300],flush=True)
if __name__=='__main__':
 list(concurrent.futures.ThreadPoolExecutor(4).map(fetch,dict(src="SELECT * FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',292.2471862,47.9695441,0.001))",tables="SELECT table_name FROM TAP_SCHEMA.tables WHERE table_name LIKE 'gaiadr4.%astro%'",nss="SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id=2129256395211984000",acc="SELECT * FROM gaiadr4.nss_acceleration_astro WHERE source_id=2129256395211984000").items()))
