import urllib.request,urllib.parse,concurrent.futures
ids='4270814637616488064,5571232118090082816,6608946489396474752,3228991219548947328,1132123559268892288,3619192060701871872,942146263731459456,3429163740953448704'
def get(z):
 name,q=z
 try:
  r=urllib.request.urlopen('https://gea.esac.esa.int/tap-server/tap/sync?'+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)),timeout=100)
  s=r.read();open(name+'.csv','wb').write(s);print(name,len(s),s[:180])
 except Exception as e:print(name,e)
Q={t:f"select source_id from gaiadr4.{t} where source_id in ({ids})" for t in ['gaia_exoplanet_candidates','nss_two_body_orbit','nss_acceleration_astro','nss_multiple_orbits']}
Q['allExo']='select e.source_id,e.gaia_candidate_id,g.parallax,g.pmra,g.pmdec,g.radial_velocity,g.ruwe from gaiadr4.gaia_exoplanet_candidates as e join gaiadr4.gaia_source as g on e.source_id=g.source_id where g.radial_velocity is not null and g.parallax>0'
with concurrent.futures.ThreadPoolExecutor(6) as p:list(p.map(get,Q.items()))
