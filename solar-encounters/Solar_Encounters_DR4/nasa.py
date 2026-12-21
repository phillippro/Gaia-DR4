import urllib.request,urllib.parse
q='select pl_name,hostname,ra,dec,sy_dist,sy_pmra,sy_pmdec,st_radv,pl_orbper,pl_bmassj,pl_bmassprov,gaia_dr3_id from pscomppars'
u='https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'+urllib.parse.urlencode(dict(query=q,format='csv'))
open('nasa.csv','wb').write(urllib.request.urlopen(u,timeout=70).read())
