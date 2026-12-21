from common import *
import re,math
ident={s[0]:s for l in open('pulsators/raw/rr_ident.dat') if (s:=l.split())}
def angle(s):
 a,b,c=map(float,s.lstrip('+-').split(':'));return (a+b/60+c/3600)*(-1 if s.startswith('-') else 1)
rows=[]
for l in open('pulsators/raw/rr.txt'):
 if not re.match(r'^\s*\d{5}\s+0\.\d+\s+\d+\s+±',l):continue
 s=l.replace('±','').split();assert len(s)==20,(len(s),s)
 name='OGLE-BLG-RRLYR-'+s[0];v=ident[name]
 rows.append(dict(name=name,star_class='RR_Lyrae',sample='Hajdu2021',ra=15*angle(v[2]),dec=angle(v[3]),period_d=float(s[2]),period_error_d=float(s[3]),asini_au=float(s[4]),timing_error_au=float(s[5]),ecc=float(s[6]),omega_rad=math.radians(float(s[8])),t0_hjd=float(s[10])+2450000,mass_function_msun=float(s[16]),timing_type=s[19],pulsation_period_d=float(s[1]),source_catalog='https://arxiv.org/abs/2105.03750 Table 1'))
assert len(rows)==87
json.dump(rows,open('pulsators/rr_parent.json','w'),indent=2)
tess=[];txt=open('pulsators/raw/tess.txt').read().split('Table 2. Orbital and stellar parameters')[1].split('Figure 11.')[0]
for l in txt.splitlines():
 if not re.match(r'^\s*\d{8,9}\s',l):continue
 s=l.replace('±','').split(); # one missing RUWE
 if len(s)==13:s.insert(2,'')
 assert len(s)==14,s
 tess.append(dict(name='TIC '+s[0],star_class='delta_Scuti',sample='Dholakia2025',ra=float(s[4]),dec=float(s[5]),period_d=float(s[6]),period_error_d=float(s[7]),asini_au=float(s[12])/499.004783836,timing_error_au=float(s[13])/499.004783836,ecc=float(s[8]),mass_function_msun=float(s[10]),timing_type='PB2' if s[0]=='233051005' else 'PB1',source_catalog='https://doi.org/10.1093/mnras/stae2551 Table 2'))
assert len(tess)==24
json.dump(tess,open('pulsators/tess_parent.json','w'),indent=2)
print('RR',len(rows),'TESS',len(tess),flush=True);fetch_gaia(rows+tess)
