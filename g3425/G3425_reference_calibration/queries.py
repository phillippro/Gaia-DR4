import requests,pathlib,concurrent.futures
url='https://gea.esac.esa.int/tap-server/tap/sync'
base="1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',94.2787658,23.7302172,1.0))"
q="select source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,ruwe,tentative_parallax_bias from gaiadr4.gaia_source where "+base+" and phot_g_mean_mag between 11.85 and 12.68 and bp_rp between 1.43 and 1.85 and ruwe<1.2"
def run(k,q):
 try:
  r=requests.get(url,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=50);pathlib.Path(k).write_bytes(r.content);print(k,r.status_code,len(r.content),r.text[:350],flush=True)
 except Exception as e:print(e)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(lambda a:run(*a),[('refs',q),('qsos',"select table_name from tap_schema.tables where table_name like 'gaiadr4.%crf%'"),('quas', "select table_name from tap_schema.tables where table_name like 'gaiadr4.%qso%'")]))
