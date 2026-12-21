import requests,sys,time,os
def fetch(k,q,path,maxrec=500000):
 u='https://'+{'a':'gea.esac.esa.int/tap-server','m':'gea.esac.esa.int/tap-server','h':'hst.esac.esa.int/tap-server','j':'jwst.esac.esa.int/server'}[k]+'/tap/sync'
 t=time.time()
 r=requests.get(u,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=maxrec,QUERY=q),timeout=160)
 print(path,int(time.time()-t),r.status_code,len(r.content),r.content.count(b'\n'),r.content[:90],flush=True)
 if r.status_code!=200 or not r.content:open(path+'.err','wb').write(r.content);return False
 open(path,'wb').write(r.content);return True
if __name__=='__main__':fetch(*sys.argv[1:])
