import csv,math
def near(d,b,c,rv):
 v=.00474047*math.hypot(b,c)*d
 return d*v/math.hypot(v,rv),-.977792*d*rv/(v*v+rv*rv)
for name in ['nasa','allExo']:
 r={}
 for z in csv.DictReader(open(name+'.csv')):
  try:
   if name=='nasa':k=z['hostname'];a=near(*[float(z[x]) for x in ['sy_dist','sy_pmra','sy_pmdec','st_radv']])
   else:k=z['source_id'];a=near(1000/float(z['parallax']),*[float(z[x]) for x in ['pmra','pmdec','radial_velocity']])
  except:continue
  r[k]=a
 print(name,len(r),sum(a[0]<5 for a in r.values()))
 print(sorted((a[0],k,a[1]) for k,a in r.items())[:16])
