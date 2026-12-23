"""Look up published catalogue identifiers, without positional or component inference."""
from pathlib import Path
import hashlib,re,requests
import numpy as np,pandas as pd
INPUTS={
 'vizcfa.tsv':'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/239/hip_main&-out=HIP,HD,BD,CoD,CPD,MultFlag,Proxy,CCDM,Nsys,Ncomp&-out.max=unlimited',
 'sb9.tsv':'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/sb9&-out.all&-out.max=unlimited',
 'orb6.txt':'https://crf.usno.navy.mil/data_products/WDS/orb6/orb6orbits.txt',
}
def download():
 # VizieR includes the access time in comment lines. Check normalized table contents.
 expected={name:digest for digest,name in (x.split() for x in Path('tables.sha256').read_text().splitlines())}
 for f,url in INPUTS.items():
  path=Path(f)
  if not path.exists():
   response=requests.get(url,timeout=120)
   response.raise_for_status()
   buf=response.content
  else:buf=path.read_bytes()
  data=b'\n'.join(row for row in buf.splitlines() if row.strip() and not row.startswith(b'#'))
  if len(data)<500000:raise ValueError(f'Unexpected table size for {f}')
  if hashlib.sha256(data).hexdigest()!=expected[f]:print('WARNING: catalogue data have changed since the report:',f)
  if not path.exists():path.write_bytes(buf)
def tab(s):
 lines=[l for l in s.splitlines() if l.strip() and not l.startswith('#')]
 fields=lines[0].split('\t')
 rows=[[t.strip() for t in l.split('\t')] for l in lines[next(i for i,s in enumerate(lines) if s.startswith('---'))+1:]]
 assert all(len(r)==len(fields) for r in rows), (fields,rows[:3])
 return pd.DataFrame(rows,columns=fields)
def hips():
 d=pd.read_csv('../parent.csv',usecols=['source_id','hip'],dtype='int64')
 h=tab(Path('vizcfa.tsv').read_text()).rename(columns={'HIP':'hip','HD':'hd','MultFlag':'hip_mult','Proxy':'hip_proxy','CCDM':'ccdm','Nsys':'ccdm_nsys','Ncomp':'hip_ncomp','BD':'bd','CoD':'cod','CPD':'cpd'})
 h.hip=h.hip.astype(int)
 for k in ['hd','ccdm_nsys','hip_ncomp']:h[k]=pd.to_numeric(h[k],errors='coerce').astype('Int64')
 h['hd_nonunique']=h.hd.duplicated(False)&h.hd.notna()
 d=d.merge(h,on='hip',how='left',validate='one_to_one',indicator=True)
 assert len(d)==10307 and d['_merge'].eq('both').all()
 print('missing Hip',d.loc[d['_merge']!='both','hip'].tolist())
 d=d.drop(columns='_merge')
 d.to_csv('hip_hd.csv',index=False)
 print('hd',d.hd.notna().sum(),'nonunique',d.hd_nonunique.sum(),'Hip mult',d.hip_mult.value_counts().to_dict(),'CCDM',d.ccdm.ne('').sum())
 return d
def sex(a,b,c):
 return abs(float(a))+float(b)/60+float(c)/3600
def xyz(ra,dec):
 a,b=np.deg2rad([ra,dec]);x=np.cos(b)
 return np.c_[np.cos(a)*x,np.sin(a)*x,np.sin(b)]
def matches(parent):
 from scipy.spatial import cKDTree
 p=pd.read_csv('../parent.csv',usecols=['hip','source_id','ra','dec','pmra','pmdec'])
 d=parent.merge(p,on=['source_id','hip'],validate='one_to_one')
 R=206264.806247
 a,b=np.deg2rad([d.ra,d.dec]);z=np.zeros(len(d))
 base=xyz(d.ra,d.dec)
 east=np.c_[-np.sin(a),np.cos(a),z]
 north=np.c_[-np.cos(a)*np.sin(b),-np.sin(a)*np.sin(b),np.cos(b)]
 r=base-17.5*(d.pmra.to_numpy()[:,None]*east+d.pmdec.to_numpy()[:,None]*north)/(1000*R)
 r=r/np.linalg.norm(r,axis=1)[:,None]
 tree=cKDTree(r)
 idx_hip={int(t):i for i,t in enumerate(d.hip)}
 idx_hd={int(t):g.index.to_list() for t,g in d.groupby('hd')}
 def match(hips,hds,ra,dec):
  q=xyz(ra,dec)[0]
  close=tree.query_ball_point(q,10/R)
  direct={idx_hip[h] for h in hips if h in idx_hip}
  broad={i for h in hds for i in idx_hd.get(h,[])}
  for i in sorted(direct|broad|set(close)):
   row=d.iloc[i]
   sep=2*R*np.arcsin(min(1.,np.linalg.norm(r[i]-q)/2))
   if i in direct:how='HIP'
   elif i in broad:how='HD'
   else:how='sky'
   yield dict(hip=int(d.hip[i]),source_id=int(d.source_id[i]),hd=d.hd[i],match=how,sep_as=round(sep,3),
     id_conflict=bool(hips and i not in direct),cat_hips=' '.join(map(str,sorted(hips))),cat_hds=' '.join(map(str,sorted(hds))),
     secure_id=bool(sep<5 and (i in direct or (i in broad and not hips and not row.hd_nonunique))))
 return match
def orb(match):
 data=[]
 raw=Path('orb6.txt').read_text().splitlines()[7:]
 for n,s in enumerate(raw,8):
  hip=s[58:64].strip();hd=s[51:57].strip()
  ra=15*sex(s[:2],s[2:4],s[4:9]);dec=sex(s[10:12],s[12:14],s[14:18])*(-1 if s[9]=='-' else 1)
  for rec in match({int(hip)} if hip.isdigit() else set(),{int(hd)} if hd.isdigit() else set(),ra,dec):
   code=s[92].strip()
   p=float(s[80:92])*dict(m=1/1440,h=1/24,d=1,y=365.25,c=36525)[code] if code else np.nan
   data.append(dict(**rec,cat='ORB6',pair=s[30:44].strip(),catalog_id=s[19:29],record=n,period_d=p,
      ecc=s[187:195].strip(),grade=s[233],ref=s[237:245].strip(),mag1_code=s[66:72].strip(),mag2_code=s[73:79].strip(),
      incl=s[125:133].strip(),a_val=s[105:114].strip(),a_unit=s[114]))
 print('orb6',len(raw))
 return pd.DataFrame(data)
def sb9(match):
 s=Path('sb9.tsv').read_text(encoding='latin1').split('#Table')[1:]
 main,alias,orb=[tab(x.split('\n',1)[1]) for x in s]
 print('sb9',len(main),len(alias),len(orb))
 lookup=alias.groupby('Seq').Name.agg(list).to_dict();data=[]
 for row in main.itertuples():
  names=[row.Name]+lookup.get(row.Seq,[])
  ids=lambda tag:{int(v.split()[-1]) for v in names if re.fullmatch(tag+r'\s+[0-9]+',v)}
  ra=15*sex(*row.RAJ2000.split());dec=sex(*row.DEJ2000.split())*(-1 if row.DEJ2000.startswith('-') else 1)
  dr3=ids("GAIADR3")
  for rec in match(ids('HIP'),ids('HDE?'),ra,dec):
   data.append(dict(**rec,cat='SB9',pair=row.Comp,catalog_id=row.Seq,sb9_name=row.Name,dr3_ids=" ".join(map(str,sorted(dr3))),same_dr3_number=(rec["source_id"] in dr3)))
 sub=orb[['Seq','recno','Per','e_Per','K1','K2','e','Grade','Ref','f_Per','f_K2','o_K2']].copy()
 sub.columns=['catalog_id','record','period_d','e_period_d','K1','K2','ecc','grade','ref','f_period','f_K2','o_K2']
 return pd.DataFrame(data).merge(sub,on='catalog_id',how='left')
def run():
 download()
 d=hips();m=matches(d)
 h=pd.concat([orb(m),sb9(m)],ignore_index=True)
 h.period_d=pd.to_numeric(h.period_d);h['period_yr']=h.period_d/365.25
 h['period_5_50']=h.period_yr.between(5,50)
 h['two_K']=pd.to_numeric(h.K2,errors='coerce')>0
 h['hd_mismatch']=[bool(pd.notna(a) and b and str(int(a)) not in b.split()) for a,b in zip(h.hd,h.cat_hds)]
 h.to_csv('hits.csv',index=False)
 g=h.groupby(['cat','match','secure_id']).agg(n=('hip','nunique'),nOrb=('record','size'),minsep=('sep_as','min'),maxsep=('sep_as','max'))
 print(g.to_string())
 for k in ['SB9','ORB6']:
  f=h.loc[h.cat==k];q=f.loc[f.secure_id];key=k.lower()
  d[key]=d.hip.isin(q.hip);d[key+'_5_50']=d.hip.isin(q.loc[q.period_5_50,'hip']);d[key+'_check']=d.hip.isin(f.loc[~f.secure_id,'hip'])
 d['sb9_two_K']=d.hip.isin(h.loc[h.secure_id & h.two_K,'hip'])
 d['known_any']=d.sb9|d.orb6;d['known_5_50']=d.sb9_5_50|d.orb6_5_50;d['check_any']=d.sb9_check|d.orb6_check
 d['hd_mismatch']=d.hip.isin(h.loc[h.hd_mismatch,'hip'])
 d['dr3_number_close']=d.hip.isin(h.loc[h.same_dr3_number.eq(True) & h.sep_as.lt(.25),'hip'])
 d.to_csv('known.csv',index=False)
 print('known or check',int((d.known_any|d.check_any).sum()),'both',int((d.known_any&d.check_any).sum()))
 print('alias corroboration',d.loc[d.dr3_number_close & ~d.known_any,'hip'].tolist())
 print(d.iloc[:,-12:].sum().to_string())
 print(h.loc[~h.secure_id,['hip','cat','match','cat_hips','sep_as','pair']].drop_duplicates().to_string(index=False)[:700])
if __name__=='__main__':run()
