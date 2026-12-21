import requests,concurrent.futures as cf
sid='3446909137068558464'
q="select source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,ruwe,astrometric_n_good_obs_al from gaiadr4.gaia_source where source_id="+sid
def get(k):
 if k in ['esa','ari','aip']:
  u=dict(esa='https://gea.esac.esa.int/tap-server/tap/sync',ari='https://gaia.ari.uni-heidelberg.de/tap/sync',aip='https://gaia.aip.de/tap/sync')[k];p=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)
 else:
  u='https://gea.esac.esa.int/data-server/data';p=dict(ID=sid,RELEASE='Gaia DR4',RETRIEVAL_TYPE='EPOCH_ASTROMETRY',FORMAT=k,DATA_STRUCTURE='DATAMODEL_GAIA')
 try:
  r=requests.get(u,params=p,timeout=85);open(k,'wb').write(r.content);print(k,r.status_code,len(r.content),r.content[:75])
 except Exception as x:print(x)
list(cf.ThreadPoolExecutor().map(get,['esa','ari','aip','csv','votable','fits']))
