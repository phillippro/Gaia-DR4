"""Verify source selection and apply the public OpenOrbit transit recipe without source prefiltering."""
from roster import *
import pyarrow as pa
from gaiamock.dr4.epochs import reduce_epoch_astrometry
from gaiamock.dr4.uncertainties import k_for_fit
import collections,gc
cols='source_id transit_id obs_time_tcb obs_time_bary_corr scan_pos_angle parallax_factor_al centroid_pos_al centroid_pos_error_al used_by_agis_al ccd_proc_flags multipeak blended gates'.split()
def reduce(i,select):
 path=local(data(i)[1])
 ids={s for s,r in select.items() if r['region']==i}
 assert ids
 key=pa.array([int(s) for s in ids],type=pa.int64())
 observed=collections.defaultdict(list)
 for batch in pq.ParquetFile(path).iter_batches(batch_size=32768,columns=cols,use_threads=False):
  sel=pc.is_in(batch['source_id'],value_set=key)
  for t in batch.filter(sel).to_pylist():
   observed[str(t['source_id'])].append(t)
 out={}
 for sid,r in select.items():
  if sid not in ids:continue
  v=observed[sid]
  assert len(v)==r['n_raw']
  G=r['phot_g_mean_mag']
  ep=reduce_epoch_astrometry(v,gate4=G<6.)
  k,o=k_for_fit(G,r['bp_rp'] if r['bp_rp'] is not None else np.nan)
  n=len(ep['transit_id'])
  nt=sum(ep['reasons'].values())
  assert n==ep['reasons']['accepted']
  span=float(np.ptp(ep['t_ast_yr'])) if n>1 else 0.
  rec=dict(source_id=int(sid),G=G,k=k,k_origin=o,n_transits=nt,n_usable=n,n_blended=ep['reasons']['blended'],n_multipeak=ep['reasons']['multipeak'],region=i,bin=r['bin'],n_raw=len(v),span_yr=span)
  out[sid]=clean(dict(summary=rec,epochs=ep,metadata=r))
 return out
def main():
 recs={};done=set()
 while len(done)<len(regions):
  if (D/'selection.json').exists():
   select=json.loads((D/'selection.json').read_text())
   for i in dict.fromkeys(r['region'] for r in select.values()):
    if i in done:continue
    p=D/'parts'/f'{i}.json';p.parent.mkdir(exist_ok=True)
    if p.exists():r=json.loads(p.read_text())
    else:
     r=reduce(i,select)
     dump(p,r)
    recs.update(r);done.add(i);gc.collect()
    a={s:recs[s] for s in select if s in recs}
    rows=[z['summary'] for z in a.values()]
    write(D/'status.csv',rows)
    print(i,len(r),'total',len(a),sum(x['n_usable'] for x in rows),'n>=30 + span>=1',sum(x['n_usable']>=30 and x['span_yr']>=1 for x in rows),flush=True)
    dump(D/'SB.json',a)
  if len(done)<len(regions):raise FileNotFoundError('Run roster.py on the full manifest before reducing.')
if __name__=='__main__':main()
