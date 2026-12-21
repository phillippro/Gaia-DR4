from tap import *
def get(x):
 name,q=x;run((name+'.csv','https://gea.esac.esa.int/tap-server/tap/sync',q))
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(get,[('all','SELECT TOP 100000 source_id,num_flares FROM gaiadr4.vari_flaring_star ORDER BY source_id DESC'),('high','SELECT TOP 100 source_id,num_flares,flares_time,relative_flux_g FROM gaiadr4.vari_flaring_star ORDER BY num_flares DESC'),('counts','SELECT COUNT(*) AS n,SUM(num_flares) AS events FROM gaiadr4.vari_flaring_star')]))
