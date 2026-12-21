import urllib.request,concurrent.futures
urls={'rr.pdf':'https://arxiv.org/pdf/2105.03750','tess.html':'https://academic.oup.com/mnras/article/536/3/2313/7899974','dsct2020.pdf':'https://arxiv.org/pdf/2003.02282'}
def f(x):
 k,u=x
 try:
  b=urllib.request.urlopen(u,timeout=60).read();open('pulsators/raw/'+k,'wb').write(b);print(k,len(b),flush=True)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:list(ex.map(f,urls.items()))
