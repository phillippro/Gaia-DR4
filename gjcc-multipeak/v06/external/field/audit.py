"""Recheck the delivered field data without Gaia archive access using Python standard library."""
from pathlib import Path
import csv,collections,hashlib,math,gzip,statistics,json,sys
from areas import drawcheck
D=Path(__file__).resolve().parent
def load_catalogue():
 raw=D/'SB.json'
 if raw.exists():return json.loads(raw.read_text())
 with gzip.open(D/'SB.json.gz','rt') as h:return json.load(h)
def sha(f):
 with f.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def write(path,rows):
 with path.open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def fingerprint():
 rows=[]
 for item in drawcheck():
  f=D/'raw'/Path(item['relative_path']).name
  with f.open('rb') as h: md=hashlib.file_digest(h,'md5').hexdigest()
  assert md==item['expected_md5']
  rows.append(dict(**item,actual_md5=md,nbytes=f.stat().st_size))
 write(D/'verified.csv',rows)
 return rows
def validate():
 files=drawcheck();checked=list(csv.DictReader((D/'verified.csv').open()))
 assert len(files)==len(checked)
 for r,s in zip(files,checked):
  assert r.items()<=s.items() and r['expected_md5']==s['actual_md5']
 d=load_catalogue();meta=list(csv.DictReader((D/'selection.csv').open()));status=list(csv.DictReader((D/'status.csv').open()));zones=json.loads((D/'regions.json').read_text())
 assert len(d)==len(meta)==len(status)==sum(z['parent_n'] for z in zones.values())
 assert len(zones)==12
 assert list(d)==[r['source_id'] for r in meta]==[r['source_id'] for r in status]
 assert len(set(r['random_index'] for r in meta))==len(d)
 groups=collections.defaultdict(list); reasons=collections.Counter()
 for idx,(sid,u) in enumerate(d.items()):
  m,a,e=u['metadata'],u['summary'],u['epochs']
  assert str(m['source_id'])==str(a['source_id'])==sid
  assert a['region']==m['region']==meta[idx]['region']
  assert zones[a['region']]['id_start']<=int(sid)<zones[a['region']]['id_end_exclusive']
  assert a['G']==m['phot_g_mean_mag']==float(meta[idx]['phot_g_mean_mag']) and math.isfinite(a['G']) and a['G']<16
  assert a['bin']==sum(a['G']>=k for k in [10,12,14])
  assert a['n_raw']==int(meta[idx]['n_raw'])==int(status[idx]['n_raw'])
  assert int(status[idx]['n_usable'])==a['n_usable']==e['reasons'].get('accepted',0)
  assert a['n_raw']>=a['n_transits']==sum(e['reasons'].values())
  assert len(e['transit_id'])==len(set(e['transit_id']))==a['n_usable']
  assert e['recipe'].endswith('+gate4')==(a['G']<6)
  assert a['k']>0 and math.isfinite(a['k'])
  assert all(x>0 for x in e['ast_err'])
  for key in ['t_ast_yr','psi','plx_factor','ast_err','ast_obs']:
   assert len(e[key])==a['n_usable'] and all(map(math.isfinite,e[key]))
  assert e['t_ast_yr']==sorted(e['t_ast_yr'])
  if a['n_usable']>1:assert e['t_ast_yr'][-1]-e['t_ast_yr'][0]==a['span_yr']
  reasons.update(e['reasons'])
  for region in (a['region'],'all'):
   for b in (str(a['bin']),'all'):groups[(region,b)].append((m,a,e))
 rows=[]
 for (reg,b),v in sorted(groups.items()):
  precise=lambda m:bool(m['parallax'] and m['parallax_error'] and m['parallax']/m['parallax_error']>=5)
  good=lambda a:a['n_usable']>=30 and a['span_yr']>=1
  rows.append(dict(region=reg,bin=b,n_parent=len(v),n_Glt6=sum(a['G']<6 for m,a,e in v),
   n_no_epoch=sum(a['n_raw']==0 for m,a,e in v),n_no_usable=sum(a['n_usable']==0 for m,a,e in v),
   n_cadence=sum(good(a) for m,a,e in v),n_pi5=sum(precise(m) for m,a,e in v),
   n_good_pi5=sum(good(a) and precise(m) for m,a,e in v),n_missing_bp_rp=sum(m['bp_rp'] is None for m,a,e in v),
   n_raw=sum(a['n_raw'] for m,a,e in v),n_unique=sum(a['n_transits'] for m,a,e in v),
   n_usable=sum(a['n_usable'] for m,a,e in v),n_median=statistics.median(a['n_usable'] for m,a,e in v),
   b_deg_med=round(statistics.median(m['b'] for m,a,e in v),3),l_deg_med=round(statistics.median(m['l'] for m,a,e in v),3)))
 assert sum(r['n_parent'] for r in rows if r['region']=='all' and r['bin']!='all')==len(d)
 overall=next(r for r in rows if r['region']=='all' and r['bin']=='all')
 out=dict(**overall,n_regions=len(zones),nbytes=sum(int(r['nbytes']) for r in checked),
  unique_transit_outcomes=dict(reasons),k_origins=dict(collections.Counter(str(t['summary']['k_origin']) for t in d.values())),
  n_min=min(t['summary']['n_usable'] for t in d.values()),n_max=max(t['summary']['n_usable'] for t in d.values()))
 for field,reg in zones.items():
  x=next(v for v in rows if v['region']==field and v['bin']=='all')
  assert x['n_parent']==reg['parent_n'] and x['n_pi5']==reg['n_precise']
  assert x['n_parent']-x['n_no_epoch']==reg['n_with_epochs']
 return out,rows
if __name__=='__main__':
 if '--recheck-raw' in sys.argv:fingerprint()
 out,rows=validate();print(json.dumps(out,indent=2))
 if '--write' in sys.argv:
  (D/'quality.json').write_text(json.dumps(out,indent=2)+'\n')
  write(D/'group_counts.csv',rows)
 else:assert out==json.loads((D/'quality.json').read_text())
