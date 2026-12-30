from imaging import *
for p in sorted((P/'wfc').glob('*.fits')):
 k='scr83' if p.name.startswith('icp') else 'futau' if p.name.startswith('iec') else 'delorme'
 with fits.open(p) as f:
  h=f[0].header
  cat=next(r for r in csv.DictReader(open(P/'targets.csv')) if r['key']==k)
  g={r['source_id']:r for r in csv.DictReader(open(P/'data'/'gaia.csv'))}
  z=[]
  for b in ('a','b'):
   r=g[cat[b+'_id']];year=(h['EXPSTART']+2400000.5-JD)/365.25
   coord=[float(r['ra'])+year/3.6e6*float(r['pmra'])/np.cos(np.deg2rad(float(r['dec']))),float(r['dec'])+year*float(r['pmdec'])/3.6e6]
   d=2 if k=='scr83' else 1
   w=WCS(f['SCI',d].header,f)
   X,Y=w.all_world2pix([coord],0)[0];x,y=round(X),round(Y)
   t=f['SCI',d].data[y-6:y+7,x-6:x+7];dq=f['DQ',d].data[y-6:y+7,x-6:x+7]
   if t.size<100:z+=[('oob',x,y)];continue
   j,i=np.unravel_index(np.argmax(ndi.gaussian_filter(ndi.median_filter(t,3),.7)),t.shape)
   z+=[(x,y,i-6,j-6,round(t[j,i]),int(dq[j,i]),round(np.max(t)))]
  print(p.name[:9],z,flush=True)
