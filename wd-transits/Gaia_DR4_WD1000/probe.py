import requests,concurrent.futures as cf
def get(pair):
 n,url=pair
 try:
  r=requests.get(url,timeout=40);print(n,r.status_code,len(r.content),r.content[:55],flush=True);open(n,'wb').write(r.content)
 except Exception as e:print(n,e,flush=True)
if __name__=='__main__':
 q='?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT%20TOP%201%20source_id%20FROM%20gaiadr4.gaia_source'
 urls=dict(w='https://cygnus.astro.warwick.ac.uk/phrtxn/',gf='https://warwick.ac.uk/fac/sci/physics/research/astro/research/catalogues/gaiaedr3_wd_main.fits.gz',bulk='https://cdn.gea.esac.esa.int/Gaia/gdr4/',esa='https://gea.esac.esa.int/tap-server/tap/sync'+q,aip='https://gaia.aip.de/tap/sync'+q,ari='https://gaia.ari.uni-heidelberg.de/tap/sync'+q,meta='https://gaia.aip.de/metadata/gaiadr4/epoch_photometry/',viz='https://vizier.cds.unistra.fr/viz-bin/asu-tsv?-source=J/MNRAS/508/3877&-out.max=2',doc='https://www.cosmos.esa.int/web/gaia/dr4-data-access')
 list(cf.ThreadPoolExecutor(10).map(get,urls.items()))
