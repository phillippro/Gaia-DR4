"""Python 3, numpy, astropy, requests. Run without arguments for published
benchmarks or with --fetch for a DR4 screen. Alternatively supply two CSV
paths (Alpha, Proxima) with the columns in query(). Nominal geocentric
screen only. Verify conventions, IDs, close pairs and missing PM manually.
Akeson et al. 2021 Tables 8,9,11. Proxima b circular sensitivity scenarios,
not measured phase or orientation. No binary magnification solver.
"""
import numpy as np,sys,csv,requests,io
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
def orbit(t):
 M=2*np.pi*(t-1955.564)/79.762;e=.51947;E=M
 for j in range(40):E=M+e*np.sin(E)
 z=17493*(np.cos(E)-e+1j*np.sqrt(1-e**2)*np.sin(E))*np.exp(1j*np.radians(231.519))
 return (z.real+1j*z.imag*np.cos(np.radians(79.243)))*np.exp(1j*np.radians(205.073))
# complex coordinates north + i east
for name,t,m,b,f in [('A-S5',2028.301,1.0788,170,.45734),('B-S6',2031.389,.9092,294,.54266)]:
 a=8.144*m*750.81;u=b/np.sqrt(a)
 print(name,'centroid mas, source flux excess, tangent miss mas:',a*b/(b*b+2*a),(u*u+2)/u/np.sqrt(u*u+4)-1,f*abs(orbit(t)-orbit(2017)-(t-2017)*(orbit(2017.001)-orbit(2016.999))/.002))
def query(ra,dec):
 return f"""SELECT source_id,ra,dec,ref_epoch,parallax,pmra,pmdec,phot_g_mean_mag
 FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),
 CIRCLE('ICRS',{ra},{dec},0.04))"""
def fetch(ra,dec):
 for host in ['https://gaia.aip.de/tap','https://gea.esac.esa.int/tap-server/tap']:
  try:
   x=requests.get(host+'/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query(ra,dec)),timeout=90)
   x.raise_for_status()
   if 'source_id' in x.text[:160].lower():return x.text
  except requests.RequestException as err:print(err,file=sys.stderr)
 raise RuntimeError('No DR4 CSV returned')
def grid():
 t=Time(np.arange(Time('2027-01-01').jd,Time('2036-01-01').jd,.25),format='jd',scale='tdb')
 return t.jyear,get_body_barycentric('earth',t).xyz.to_value('au')
def run(k,data,t,R):
 rows=[{a.lower():b for a,b in r.items()} for r in csv.DictReader(io.StringIO(data))]
 def good(r):
  try:return np.isfinite([float(r[a]) for a in 'ra dec ref_epoch parallax pmra pmdec'.split()]).all()
  except ValueError:return False
 stars=list(filter(good,rows))
 print('field',k,'rows',len(rows),'usable',len(stars))
 if k:
  match=[r for r in stars if float(r['parallax'])>700 and float(r['pmra'])< -3000]
  assert len(match)==1,'Proxima match ambiguous or missing'
  l=match[0];print('Proxima ID',l['source_id'])
 else:l=dict(ra=219.85892215,dec=-60.83163195,pmra=-3639.95,pmdec=700.4,ref_epoch=2019.5,parallax=750.81)
 ra,dec=np.radians([float(l['ra']),float(l['dec'])])
 X,Y,Z=R
 fac=(X*np.cos(ra)+Y*np.sin(ra))*np.sin(dec)-Z*np.cos(dec)+1j*(X*np.sin(ra)-Y*np.cos(ra))
 def track(r,rv=0):
  dt=t-float(r['ref_epoch']);pi=float(r['parallax'])
  offset=3.6e6*((float(r['dec'])-float(l['dec']))+1j*np.cos(dec)*(float(r['ra'])-float(l['ra'])))
  return offset+((float(r['pmdec'])+1j*float(r['pmra']))*dt+pi*fac)/(1+rv*1.022712e-9*pi*dt)
 base=track(l,-22.2 if k else -22.3796)
 if not k:models=[('A',1.0788,-.45734*orbit(t)),('B',.9092,.54266*orbit(t))]
 else:
  models=[];mp=1.1*3.003e-6
  for j in range(4):
   r=.0485*float(l['parallax'])*np.cos(2*np.pi*(t-2027)*365.25/11.186+j*np.pi/2)
   models.extend([(f'host{j}',.122,-r*mp/(.122+mp)),(f'b{j}',mp,r*.122/(.122+mp))])
 for s in stars:
  dp=float(l['parallax'])-float(s['parallax'])
  if dp<=0 or float(s['parallax'])<0:continue
  d=track(s)-base
  for name,m,r in models:
   b=abs(d-r);a=8.144*m*dp
   for i in np.flatnonzero((b[1:-1]<b[:-2])&(b[1:-1]<=b[2:])&(b[1:-1]<max(100,a/.1)))+1:
    print(name,s['source_id'],round(t[i],6),round(b[i],3),round(a*b[i]/(b[i]**2+2*a),4))
if __name__=='__main__' and len(sys.argv)>1:
 t,R=grid()
 print('component source_id year sep_mas isolated_centroid_mas')
 for k,center in enumerate([(219.84,-60.83),(217.35,-62.676)]):
  if sys.argv[1]=='--fetch':
   data=fetch(*center);open(f'field{k}.csv','w').write(data)
  else:data=open(sys.argv[k+1]).read()
  run(k,data,t,R)
