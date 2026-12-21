import urllib.request,urllib.parse,concurrent.futures
ids='4270814637616488064,5571232118090082816,6608946489396474752,3228991219548947328,1132123559268892288,3619192060701871872,942146263731459456,3429163740953448704'
def get(z):
 name,q=z
 try:
  r=urllib.request.urlopen('https://gea.esac.esa.int/tap-server/tap/sync?'+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)),timeout=100)
  s=r.read();open(name+'.csv','wb').write(s);print(name,len(s),s[:180])
 except Exception as e:print(name,e)
cols='source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe,phot_g_mean_mag,radial_velocity,radial_velocity_error'
if __name__=='__main__':get(('core',f'select {cols} from gaiadr4.gaia_source where source_id in ({ids})'))
