import requests,pathlib,concurrent.futures as cf
def get(job):
 name,url=job
 try:
  r=requests.get(url,timeout=80);print(name,r.status_code,len(r.content),r.content[:90],flush=True)
  if r.ok:pathlib.Path(name).write_bytes(r.content)
 except Exception as e:print(name,str(e)[:120],flush=True)
pos='249.46639696%2028.53227704'
jobs=[('tic','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=IV/39/tic82&-c=249.46639696%20%2B28.53227704&-c.rs=12&-out.all=1'),('sec','https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=249.46639696&dec=28.53227704'),('mast','https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=249.46639696&dec=28.53227704&y=9&x=9&units=px'),('tic2','https://vizier.cds.unistra.fr/viz-bin/asu-tsv?-source=IV/39/tic82&-c=249.46639696%20%2B28.53227704&-c.rs=12&-out.all=1')]
if __name__=='__main__':
 with cf.ThreadPoolExecutor(8) as p:list(p.map(get,jobs))
