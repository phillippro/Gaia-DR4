"""Cross-check real, unmodified observations with ESA NSS. Reads no injection labels or predictions."""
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
def flags(r):return dict(v5=r['v5_deploy']=='True',v4=r['v4_deploy']=='True',oo=r['oo']=='1')
def review(r):
 s=flags(r)
 ok=s['v5'] and s['v4'] and match(r['v5_period'],r['v4_period'])
 assert ok==(r['v4_vs_v5_agree']=='True')
 if s['v4'] and s['v5']:return 'both_agree' if ok else 'both_changed'
 if s['v5']:return 'v5_only'
 if s['v4']:return 'v4_only'
 return 'none'
def main():
 obs=read(D.parent/'observed.csv')
 ids={r['source_id']:r for r in obs}
 assert len(ids)==len(obs)==3489 and all(s.isdigit() and str(int(s))==s for s in ids)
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
   data.append(dict(source_id=sid,review=review(ids[sid]),table=tab,supp=tab.endswith('_supp'),solution_type=t,family=category(tab,t),
    period=r.get('period',''),period_error=r.get('period_error',''),period2=r.get('period2',''),period2_error=r.get('period2_error',''),
    eccentricity=r.get('eccentricity',''),significance=r.get('significance',''),gof=r.get('gof','')))
 supp={r['source_id'] for r in data if r['supp']}
 rows=collections.defaultdict(list)
 for r in data:
  r['active']=r['supp'] or r['source_id'] not in supp or r['family'] not in ('astrometric','joint','ast_aux','acceleration')
  if r['active']:rows[r['source_id']].append(r)
 write(D/'manifest.csv',log);write(D/'solutions.csv',data)
 output=[]
 methods=['v5','v4','oo']
 fsets={'astrometric':{'astrometric'},'joint':{'joint'},'core':{'astrometric','joint'},'ast_aux':{'ast_aux'},
   'ast_any':{'astrometric','joint','ast_aux'},'acceleration':{'acceleration'},'spectro':{'spectro'},'eclipse':{'eclipse'},'independent':{'spectro','eclipse'},'other':{'other'}}
 for sid,r in ids.items():
  sel=flags(r)
  rr=rows[sid];families={e['family'] for e in rr}
  a=dict(source_id=sid,region=r['region'],G=r['G'],review=review(r),**sel,
   **{m+'_period':r[m+'_period'] if sel[m] else '' for m in methods},primary_origin=r['primary_origin'] if sel['v5'] else '',
   any_nss=bool(rr),nss_rows=len(rr),nss_types='|'.join(x['solution_type'] for x in rr),
   nss_periods='|'.join('/'.join(k for k in (x['period'],x['period2']) if k) or '-' for x in rr))
  for m in methods:assert positive(a[m+'_period'])==sel[m]
  for name,fams in fsets.items():
   a[name]=bool(families&fams)
   if name in ('acceleration','other'):continue
   pp=[x[k] for x in rr if x['family'] in fams for k in ['period','period2'] if positive(x[k])]
   a[name+'_known']=bool(pp)
   pp_in_band=[v for v in pp if 10<=float(v)<=4000]
   a[name+'_in_band']=bool(pp_in_band)
   for m in methods:
    a[m+'_'+name+'_eligible']=sel[m] and bool(pp)
    a[m+'_'+name+'_eligible_in_band']=sel[m] and bool(pp_in_band)
    a[m+'_'+name+'_in_band_5']=any(match(a[m+'_period'],p) for p in pp_in_band)
    for tol in [5,1]:
     a[m+'_'+name+'_'+str(tol)]=any(match(a[m+'_period'],p,tol*.01) for p in pp)
    if name=='independent':a[m+'_independent_half_or_double']=any(match(a[m+'_period'],float(p)*f) for p in pp for f in [.5,2.])
   if name in ['core','ast_any','spectro','independent']:
    for k,which in [('gained',(True,False)),('lost',(False,True)),('same_hit',(True,True)),('both_miss',(False,False))]:
     a[name+'_'+k]=sel['v5'] and sel['v4'] and bool(pp) and (a['v5_'+name+'_5'],a['v4_'+name+'_5'])==which
  independent=[float(x['period']) for x in rr if x['family'] in ('spectro','eclipse') and positive(x['period']) and 10<=float(x['period'])<=4000]
  a['independent_in_10_4000']=bool(independent)
  for m in methods:
   a[m+'_inrange_5']=any(match(a[m+'_period'],p) for p in independent)
  output.append(a)
 write(D/'per_source.csv',output)
 stats=[]
 for group in ['all','v5','v4','oo','both','both_agree','both_changed','v5_only','v4_only','none','both_oo','both_non_oo','changed_oo','changed_non_oo']:
  if group=='all':t=output
  elif group in methods:t=[x for x in output if x[group]]
  elif group=='both':t=[x for x in output if x['v5'] and x['v4']]
  elif group.endswith('_oo'):
   t=[x for x in output if x['v5'] and x['v4'] and x['oo']==('non' not in group) and ('changed' not in group or x['review']=='both_changed')]
  else:t=[x for x in output if x['review']==group]
  if group=='both_changed':write(D/'changed110.csv',t)
  stats.append(dict(group=group,n=len(t),**{k:sum(x[k] for x in t) for k,v in output[0].items() if isinstance(v,bool)}))
 s={v['group']:v for v in stats}
 assert [s[x]['n'] for x in ['both','both_agree','both_changed','v5_only','v4_only','none']]==[417,307,110,10,1,3061]
 for k,v in s['all'].items():
  if k=='group':continue
  assert v==sum(s[x][k] for x in ('both_agree','both_changed','v5_only','v4_only','none'))
  assert s['both_changed'][k]==s['changed_oo'][k]+s['changed_non_oo'][k]
  assert s['both'][k]==s['both_oo'][k]+s['both_non_oo'][k]
 write(D/'summary.csv',stats)
 brief=[]
 for a in stats:
  z={k:a[k] for k in ('group','n','any_nss','acceleration','core','ast_any','spectro','eclipse','oo')}
  for family in ['core','ast_any','spectro']:
   for m in methods:
    n=a[m+'_'+family+'_eligible']; k=a[m+'_'+family+'_5']
    z[family+'_'+m]=f'{k}/{n}' if n else '-'
  brief.append(z)
 write(D/'brief.csv',brief)
 ranged=[]
 for a in stats:
  z={k:a[k] for k in ('group','n','any_nss','acceleration','core_in_band','ast_any_in_band','spectro_in_band','eclipse_in_band','oo')}
  for family in ['core','ast_any','spectro']:
   for m in methods:
    n=a[m+'_'+family+'_eligible_in_band']; k=a[m+'_'+family+'_in_band_5']
    z[family+'_'+m]=f'{k}/{n}' if n else '-'
  ranged.append(z)
 write(D/'brief_10_4000.csv',ranged)
 print('Original rows, matched rows, superseded rows and active sources',sum(r['returned'] for r in log),len(data),sum(not x['active'] for x in data),sum(x['any_nss'] for x in output))
 print('Types',collections.Counter(x['solution_type'] for x in data if x['active']))
 print((D/'brief.csv').read_text())
if __name__=='__main__':main()
