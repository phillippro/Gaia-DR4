import requests
q="""SELECT TOP 150 source_id,ra,dec,phot_g_mean_mag,bp_rp,ruwe,astrometric_n_good_obs_al,parallax,pmra,pmdec,rv_used_in_astrometry FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',217.38889,-62.67575,0.55)) AND phot_g_mean_mag between 9 and 13 AND ruwe<1.18 AND astrometric_n_good_obs_al>450 ORDER BY phot_g_mean_mag"""
r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(QUERY=q,REQUEST='doQuery',LANG='ADQL',FORMAT='csv'),timeout=120)
open('refs.csv','wb').write(r.content);print(r.status_code,r.text[:300])
