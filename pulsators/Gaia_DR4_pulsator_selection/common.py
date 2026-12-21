import json,urllib.request,urllib.parse,concurrent.futures,os

def tables(path):
 out={};key=None;lines=[]
 def save():
  if key and len(lines)>=3:
   h=lines[0].split('\t');out[key]=[dict(zip(h,[x.strip() for x in l.split('\t')])) for l in lines[3:] if len(l.split('\t'))==len(h)]
 for l in open(path):
  l=l.rstrip('\n')
  if l.startswith('#Name:'):
   save();key=l[7:].strip();lines=[]
  elif l and not l.startswith('#'):lines.append(l)
 save();return out

def fetch_gaia(rows):
 os.makedirs('pulsators/raw/gaia',exist_ok=True)
 fields='Source,RA_ICRS,DE_ICRS,Gmag,e_Plx,RUWE,Plx,pmRA,pmDE,IPDfmp,IPDgofha,Nper,Solved,NSS'
 def f(r):
  name=r['name'].replace(' ','_');p='pulsators/raw/gaia/'+name+'.tsv'
  if os.path.exists(p):return name,'cached'
  u='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode({'-source':'I/355/gaiadr3','-c':str(r['ra'])+' '+str(r['dec']),'-c.rs':'3','-out':fields,'-out.add':'_r','-out.max':'30'})
  try:
   b=urllib.request.urlopen(u,timeout=90).read();open(p,'wb').write(b);return name,len(b)
  except Exception as e:return name,str(e)
 with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
  for i,x in enumerate(ex.map(f,rows)):
   if i%30==0:print(i,x,flush=True)
if __name__=='__main__':
 rows=[]
 for key,rs in tables('pulsators/raw/dsct.tsv').items():
  if not key.endswith(('orbits1','orbits2')):continue
  for r in rs:
   rows.append(dict(name='KIC '+r['KIC'],star_class='delta_Scuti',sample='Murphy2018',ra=float(r['_RA']),dec=float(r['_DE']),period_d=float(r['P']),asini_au=float(r['a1'])/499.004783836,ecc=float(r['e']),omega_rad=float(r['w']),t0_bjd=float(r['tp']),mass_function_msun=float(r['fM']),timing_type='PB2' if key.endswith('orbits2') else 'PB1',orbit_component=r.get('m_KIC',''),timing_error_au=None,source_catalog=key))
 for key,rs in tables('pulsators/raw/dsct2020.tsv').items():
  for r in rs:rows.append(dict(name='KIC '+r['KIC'],star_class='delta_Scuti',sample='Murphy2020',ra=float(r['_RA']),dec=float(r['_DE']),period_d=float(r['P']),asini_au=float(r['a1sini/c'])/499.004783836,ecc=float(r['e']),omega_rad=float(r['varpi']),t0_bjd=float(r['tp']),mass_function_msun=float(r['fM']),timing_type='PB1',orbit_component='',timing_error_au=max(float(r['E_a1sini/c']),float(r['e_a1sini/c']))/499.004783836,source_catalog=key))
 json.dump(rows,open('pulsators/dsct_parent.json','w'),indent=2)
 unique={r['name']:r for r in rows};print('orbit rows',len(rows),'stars',len(unique),flush=True);fetch_gaia(list(unique.values()))
