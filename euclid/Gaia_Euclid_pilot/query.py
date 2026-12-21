import requests,sys
def query(server,q,name):
 u='https://'+server+'.esac.esa.int/tap-server/tap/sync'
 r=requests.get(u,params=dict(MAXREC=100000,REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=100)
 print(name,r.status_code,len(r.content),r.text[:300],flush=True)
 open(name,'wb').write(r.content)
if __name__=='__main__':query(*sys.argv[1:])
