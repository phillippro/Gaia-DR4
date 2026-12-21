from tap import *
def query(t):
 run(('sec_'+t+'.csv','https://gea.esac.esa.int/tap-server/tap/sync','SELECT TOP 200000 f.source_id,f.num_flares FROM gaiadr4.vari_flaring_star AS f JOIN gaiadr4.nss_'+t+' AS n ON f.source_id=n.source_id_secondary'))
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(query,'resolved_pair resolved_pair_supp'.split()))
