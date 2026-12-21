from tap import *
def query(t):
 run(('s_'+t+'.csv','https://gea.esac.esa.int/tap-server/tap/sync','SELECT TOP 200000 f.source_id,n.solution_type FROM gaiadr4.vari_flaring_star AS f JOIN gaiadr4.nss_'+t+' AS n ON f.source_id=n.source_id'))
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(query,'acceleration_astro two_body_orbit acceleration_astro_supp two_body_orbit_supp'.split()))
