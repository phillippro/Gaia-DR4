"""Build additional Kepler list from Kawahara & Masuda Table 3, arXiv:1904.04980. 
Requires PyMuPDF plus the source PDF at https://arxiv.org/pdf/1904.04980.
If the PDF is omitted, the included numeric extract is sufficient.
"""
from pathlib import Path
import re,csv
from decimal import Decimal as D
root=Path(__file__).resolve().parent
def read(path):
 with Path(path).open() as f:return list(csv.DictReader(f))
def write(path,rows):
 with (root/path).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys())
  w.writeheader();w.writerows(rows)
def table(path):
 import fitz
 doc=fitz.open(path)
 out=[]
 for i in [19,20,21]:
  lines=doc[i].get_text().split('t0 (BKJD)\nP (days)\nb\ne\n')[1].split('Table 3 continued')[0].split('∗These')[0]
  for rr in re.split(r'\n(?=\d{7,8})',lines):
   vals=rr.splitlines()
   kic=re.match('^[0-9]+',vals[0])[0]
   assert len(vals)==17 or '(triple)' in vals
   fields=[v.split('+')[0] for v in vals[2:] if not v.startswith('−')]
   kp,m,r,rp,t0,p,b,e=fields[:8]
   triple=(kic in ('8012732','9413313') or '(triple)' in rr)
   kind='triple' if triple else ('mono' if p[0]=='(' else 'duo')
   ncycles='' if kind!='duo' else (2 if kic in ('8681125','10525077','12356617') else 1)
   flags=('photometric_binary' if vals[0].endswith('†b') else 'AO_binary' if vals[0].endswith('†ab') else 'short_ingress_egress' if '□' in vals[0] else '')
   out.append(dict(kic=kic,kind=kind,kp=kp,Rsun=r,Rearth=rp,t0_BKJD=t0,t0_lo_d=vals[10][1:],t0_hi_d=vals[9].split('+')[1],P_duo_d=p if kind=='duo' else '',ncycles=ncycles,flags=flags))
 assert len(out)==67
 return out
path=root/'1904.04980.pdf'
if path.exists(): write('km19.csv',table(path))
km=read(root/'km19.csv')
prev=root.parent/'Gaia_DR4_Transit_Recovery'
if (prev/'kepler.csv').exists():
 known={r['kic'] for name in ('kepler.csv','additional/input.csv','literature_kepler.csv') for r in read(prev/name)}
 (root/'overlap.txt').write_text('\n'.join(sorted(known & {r['kic'] for r in km}))+'\n')
known=set((root/'overlap.txt').read_text().split())
extra=[r for r in km if r['kind']!='triple' and r['kic'] not in known]
print(len(extra),'additional KICs:',','.join(r['kic'] for r in extra))
print('duos:',[r['kic'] for r in extra if r['kind']=='duo'])
# fig_readings.csv: approximate contact and baseline-to-minimum depth readings by eye
# from first event in each panel. Raster images at width 1200 px, preserved aspect.
# A panel number scans left to right, then down (4 columns), counting from 1.
fig={r['kic']:r for r in read(root/'fig_readings.csv')}
assert len(extra)==len(fig)==len(set(r['kic'] for r in extra))==50
planets={r['kic']:r for r in read(root/'nea_checks.csv')}
ao={'8510748':'0.17','8636333':'0.32','10255705':'1.06'}
rows=[]
for r in extra:
 k=r['kic']
 f=fig[k]
 duration=round(24*(int(f['right_px'])-int(f['left_px']))/float(f['px_per_day']))
 t1=D('2454833')+D(r['t0_BKJD'])
 n=int(r['ncycles'] or 0)
 t2=t1+n*D(r['P_duo_d']) if n else ''
 assert 2454960<t1<2456435 and (not n or t1<t2<2456435)
 assert 4<=duration<=48 and 0<float(f['depth_ppt'])<25
 notes=['Approximate first-event duration and depth read from model plot, for screening only.']
 if n: notes.append('T2 reconstructed as T1 + '+str(n)+' x '+r['P_duo_d']+' d.'+(' Intervening gap.' if n>1 else ''))
 if r['flags']:notes.append('Table flag: '+r['flags']+'.')
 if k in planets:
  planet=planets[k]
  notes.append('Previously catalogued by NASA Exoplanet Archive as '+planet['pl_name']+'.')
  if k=='3558849':notes.append('Mono period is model dependent.')
  if k=='10525077':notes.append('Alternate published alias 854.083 d (Wang et al. 2015).')
 if k in ao:notes.append('AO neighbour at '+ao[k]+' arcsec (Wang et al. 2015, Table 6).')
 if k=='8636333':notes.append('KM19 mono. Wang et al. 2015 Table 2 report a pair at BKJD 271.889 and 1076.6032 (804.7142 d). Check both.')
 if k=='10460629':notes.append('Check separate ~525 d eclipses (Wang et al. 2015, Sec. 5.2).')
 if k in ('6804821','10284575'):notes.append('Stellar pulsations removed in source analysis (KM19 Appendix D).')
 if k=='10024862':notes.append('Separate inner triple signal excluded.')
 rows.append(dict(kic=k,t1_bjd=t1,t2_bjd=t2,duration_h=duration,depth_ppt=f['depth_ppt'],source='Kawahara & Masuda 2019, Table 3 + Fig. '+f['figure']+' (arXiv:1904.04980)',notes=' '.join(notes)))
write('candidates.csv',rows)
# Independent sanity checks for a subset only. Fits and plotted model widths differ.
if (root/'crosscheck.csv').exists():
 import statistics
 drv={r['kic']:r for r in rows}
 cks=read(root/'crosscheck.csv')
 for variable,other,scale in [('duration_h','FM16_Table2_duration_h',1), ('depth_ppt','W15_Table7_depth_ppm',1000)]:
  offsets=[abs(float(drv[c['kic']][variable])*scale/float(c[other])-1) for c in cks if c[other]]
  print(variable,len(offsets),'median |relative difference|',round(statistics.median(offsets),3),'max',round(max(offsets),3))
