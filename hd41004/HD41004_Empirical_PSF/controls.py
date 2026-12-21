from analysis import *
import zipfile,gzip,io
def read(typ):
 for f in sorted(Path('raw').glob('*'+typ)):
  if zipfile.is_zipfile(f):
   with zipfile.ZipFile(f) as z:
    for k in z.namelist():
     yield from csv.DictReader(io.StringIO(z.read(k).decode()))
  else:
   with (gzip.open(f,'rt') if f.read_bytes()[:2]==b'\x1f\x8b' else open(f)) as g:yield from csv.DictReader(g)
def getctrl():
 cat={a['source_id']:a for a in csv.DictReader(open('stars.csv'))}
 bad=set()
 for a in csv.DictReader(open('flags.csv')):
  if a['non_single_star']!='0' or a['sea_env_flag'] not in ['0',''] or a['phot_variable_flag']!='NON_VARIABLE':bad.add(a['source_id'])
 for a in csv.DictReader(open('near.csv')):
  for k,b in cat.items():
   if k!=a['source_id'] and np.hypot((float(a['ra'])-float(b['ra']))*np.cos(np.deg2rad(float(b['dec']))),float(a['dec'])-float(b['dec']))<10/3600:bad.add(k)
 D={(r['source_id'],r['transit_id']):r for r in read('ASTROMETRY')}
 print('excluded',bad,len(D))
 meta=[];counts=[];sn=[]
 seen=set()
 for r in read('IMAGE'):
  sid=r['source_id'];tid=r['transit_id'];a=D.get((sid,tid))
  if (sid,tid) in seen:continue
  seen.add((sid,tid))
  if sid in bad or not a or r['g_class']!='0' or a['blended']=='true' or a['multipeak']=='true':continue
  use=a['used_by_agis_al'].strip('()').split(', ')
  f=arr(r,'af19_samples')
  if len(f)!=1836:continue
  for k in range(1,10):
   if use[k]!='true' or arr(r,'n_samp_al')[k]!=18:continue
   m=6 if k==1 else 12;start=0 if k==1 else 108+216*(k-2)
   z=f[start:start+18*m].reshape(18,m)
   scale=arr(r,'sample_size_al')[k]
   base=arr(r,'sample_pos_al')[k]+(m-1)/2*arr(r,'shear_term_al')[k]
   cx=(arr(a,'centroid_pos_al')[k]-base)/scale
   if not (np.isfinite(z).all() and 4<cx<13 and 57<scale<61 and z.sum()>10000 and abs(z.sum(1).argmax()-cx)<1.5):continue
   meta.append([cx,int(r['ccd_row']),k,arr(r,'gates')[k],(int(tid)>>15)&3,arr(a,'obs_time_tcb')[k]/3.15576e16-7.5,scale])
   counts.append(np.pad(z/z.sum(),((0,0),(0,12-m))));sn.append(sid)
 print('n',len(meta),len(set(sn)))
 np.savez_compressed('controls.npz',meta=meta,counts=counts,sn=sn)
if __name__=='__main__':getctrl()
