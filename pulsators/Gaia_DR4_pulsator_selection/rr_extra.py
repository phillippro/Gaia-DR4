from common import *
rows=json.load(open('pulsators/rr_parent.json'))
os.makedirs('pulsators/raw/rr_extra',exist_ok=True)
def f(r):
 p='pulsators/raw/rr_extra/'+r['name']+'.tsv'
 if os.path.exists(p):return
 u='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode({'-source':'I/352/gedr3dis,I/358/vrrlyr','-c':str(r['ra'])+' '+str(r['dec']),'-c.rs':'1','-out':'Source,rgeo,b_rgeo,B_rgeo,PF,P1O','-out.max':'20'})
 try:open(p,'wb').write(urllib.request.urlopen(u,timeout=90).read())
 except Exception as e:print(r['name'],e,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:list(ex.map(f,rows))
print('RR extra complete',flush=True)
