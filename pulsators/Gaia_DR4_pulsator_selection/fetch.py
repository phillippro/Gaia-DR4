import urllib.request,urllib.parse,concurrent.futures
cats={'rr':'J/ApJ/915/50','dsct':'J/MNRAS/474/4322','tess':'J/MNRAS/536/2313','dsct2020':'J/MNRAS/493/5382'}
def f(kv):
 k,v=kv
 try:
  s=urllib.request.urlopen('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode({'-source':v,'-out.all':'','-out.max':'10000'}),timeout=60).read().decode();open('pulsators/raw/'+k+'.tsv','w').write(s);print(k,len(s),flush=True)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(f,cats.items()))
