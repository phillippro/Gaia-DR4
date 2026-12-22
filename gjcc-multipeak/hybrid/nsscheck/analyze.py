"""Offline: cross-check real observed sky only with NSS source IDs and period bands."""
from get import *
import collections,math
def read(p):return list(csv.DictReader(p.open()))
def write(p,data):
 with p.open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def val(v):
 try:return float(v)
 except (TypeError,ValueError):return float('nan')
def category(tab,t):
 if 'acceleration' in tab:return 'acceleration'
 if t in ('Orbital','VIMO'):return 'astrometric'
 if t.startswith('AstroSpectro'):return 'joint'
 if t.startswith('Orbital'):return 'ast_aux'
 if t in ('SB1','SB2'):return 'spectro'
 if t.startswith('Eclipsing'):return 'eclipse'
 return 'other'
def positive(x):return math.isfinite(val(x)) and val(x)>0
def match(v,w,tol=.05):
 return bool(positive(v) and positive(w) and abs(float(v)/float(w)-1.)<tol)
def main():
 obs=read(D.parent/'observed.csv')
 ids={r['source_id']:r for r in obs}
 assert len(ids)==len(obs)==2869 and all(s.isdigit() and str(int(s))==s for s in ids)
 good={r['source_id'] for r in read(D.parent/'external'/'field'/'status.csv') if int(r['n_usable'])>=30 and float(r['span_yr'])>=1}
 assert ids.keys()==good
 data=[];log=[]
 for tab in TABLES:
  f=RAW/(tab+'.csv')
  assert f.with_suffix('.adql').read_text().strip()==query(tab)
  rows=valid(tab,f.read_bytes())
  z=[r for r in rows if r['source_id'] in ids]
  log.append(dict(table=tab,returned=len(rows),matched_rows=len(z),matched_sources=len(set(r['source_id'] for r in z)),
      sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
  for r in z:
   t=r['solution_type'];sid=r['source_id']
   data.append(dict(source_id=sid,review=ids[sid]['review'],table=tab,supp=tab.endswith('_supp'),solution_type=t,family=category(tab,t),
    period=r.get('period',''),period_error=r.get('period_error',''),period2=r.get('period2',''),period2_error=r.get('period2_error',''),
    eccentricity=r.get('eccentricity',''),significance=r.get('significance',''),gof=r.get('gof','')))
 supp={r['source_id'] for r in data if r['supp']}
 rows=collections.defaultdict(list)
 for r in data:
  r['active']=r['supp'] or r['source_id'] not in supp or r['family'] not in ('astrometric','joint','ast_aux','acceleration')
  if r['active']:rows[r['source_id']].append(r)
 write(D/'manifest.csv',log);write(D/'solutions.csv',data)
 output=[]
 for sid,r in ids.items():
  hy=r['hy_deploy']=='True';oo=r['oo']=='1'
  rr=rows[sid];families={e['family'] for e in rr}
  a=dict(source_id=sid,region=r['region'],G=r['G'],review=r['review'],hy=hy,oo=oo,hy_period=r['hy_period'] if hy else '',oo_period=r['oo_period'] if oo else '',
   any_nss=bool(rr),nss_rows=len(rr),nss_types='|'.join(x['solution_type'] for x in rr),nss_periods='|'.join(x['period'] or '-' for x in rr))
  fsets={'astrometric':{'astrometric'},'joint':{'joint'},'core':{'astrometric','joint'},'ast_aux':{'ast_aux'},
   'ast_any':{'astrometric','joint','ast_aux'},'acceleration':{'acceleration'},'spectro':{'spectro'},'eclipse':{'eclipse'},'independent':{'spectro','eclipse'},'other':{'other'}}
  for name,fams in fsets.items():
   a[name]=bool(families&fams)
   if name in ('acceleration','other'):continue
   pp=[x[k] for x in rr if x['family'] in fams for k in ['period','period2'] if positive(x[k])]
   for m in ['hy','oo']:
    for tol in [5,1]:
     a[m+'_'+name+'_'+str(tol)]=any(match(a[m+'_period'],p,tol*.01) for p in pp)
    if name=='independent':a[m+'_independent_half_or_double']=any(match(a[m+'_period'],float(p)*f) for p in pp for f in [.5,2.])
  independent=[float(x['period']) for x in rr if x['family'] in ('spectro','eclipse') and positive(x['period']) and 10<=float(x['period'])<=4000]
  a['independent_in_10_4000']=bool(independent)
  for m in ['hy','oo']:
   a[m+'_inrange_5']=any(match(a[m+'_period'],p) for p in independent)
  output.append(a)
 write(D/'per_source.csv',output)
 stats=[]
 for group in ['all','hy','oo','hy_only','both','both_agree','both_disagree','none']:
  if group=='all':t=output
  elif group in ('hy','oo'):t=[x for x in output if x[group]]
  elif group=='both':t=[x for x in output if x['hy'] and x['oo']]
  else:t=[x for x in output if x['review']==group]
  stats.append(dict(group=group,n=len(t),**{k:sum(x[k] for x in t) for k,v in output[0].items() if isinstance(v,bool)}))
 write(D/'summary.csv',stats)
 print('Original rows, matched rows and unique active NSS sources',sum(r['returned'] for r in log),len(data),sum(x['any_nss'] for x in output))
 for x in stats:
  print(*[x[k] for k in ['group','n','any_nss','ast_any','acceleration','core','hy_core_5','oo_core_5','spectro','eclipse','hy_independent_5','oo_independent_5']])
 print('Types',collections.Counter(x['solution_type'] for x in data if x['active']))
if __name__=='__main__':main()
