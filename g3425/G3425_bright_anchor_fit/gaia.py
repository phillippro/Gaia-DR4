import requests,pathlib,concurrent.futures
q="select source_id,ra,dec,parallax,parallax_error,phot_g_mean_mag,bp_rp,ruwe,tentative_parallax_bias from gaiadr4.gaia_source where 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',94.2787658,23.7302172,{r})) and phot_g_mean_mag between 11.85 and 12.68 and bp_rp between 1.43 and 1.85 and ruwe<1.2"
def f(r):
 try:
  z=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q.format(r=r)),timeout=100);print(r,z.status_code,len(z.content),z.text[:110],flush=True)
  if z.text.startswith('source_id'):pathlib.Path(f'g{r}.csv').write_bytes(z.content)
 except Exception as e:print(e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,[3,5]))
