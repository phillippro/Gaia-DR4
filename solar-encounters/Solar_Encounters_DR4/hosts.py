import glob,csv,math
from collections import defaultdict
exec(open('rank.py').read().split('for name in')[0])
d={z['source_id']:z for f in glob.glob('match*.csv') for z in csv.DictReader(open(f))}
hosts=defaultdict(list);sel=[];valid=[]
for z in csv.DictReader(open('nasa.csv')):hosts[z['hostname']].append(z)
for k,rows in hosts.items():
 z=rows[0]
 if not z['gaia_dr3_id']:continue
 id=z['gaia_dr3_id'].split()[-1]
 if id not in d:continue
 a=d[id]
 sep=3600*math.hypot((float(a['ra'])-float(z['ra']))*math.cos(math.radians(float(a['dec']))),float(a['dec'])-float(z['dec']))
 if sep>max(5,0.03*math.hypot(float(a['pmra'] or 0),float(a['pmdec'] or 0))):continue
 valid.append(k)
 if not a['radial_velocity'] or float(a['parallax'] or 0)<=0 or not a['pmra'] or not a['pmdec']:continue
 def fly(rv):return near(1000/float(a['parallax']),float(a['pmra']),float(a['pmdec']),float(rv))
 D,t=fly(a['radial_velocity'])
 if k=='Proxima Cen':print('Prox alternative',fly(-22.204))
 sel.append([D,t,k,id,a['radial_velocity'],round(sep,3),' / '.join(x['pl_name'] for x in rows)])
print(len(hosts),len(d),len(valid),len(sel),len(set(x[3] for x in sel)))
for i in [1,2,5]:print(i,sum(r[0]<i for r in sel))
for z in sorted(sel)[:10]:print(z)
with open('hosts5.csv','w') as h:
 w=csv.writer(h);w.writerow('d_pc,t_Myr,host,dr4_id,rv_kms,pos_diff_arcsec,planets'.split(','));w.writerows(z for z in sorted(sel) if z[0]<5)
