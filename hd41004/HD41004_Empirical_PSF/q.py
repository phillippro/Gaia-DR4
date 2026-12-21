import requests,sys
q=sys.argv[1]
r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=240)
print(r.status_code,r.text[:150])
if len(sys.argv)>2:open(sys.argv[2],'wb').write(r.content)
