"""Leave one complete time group out. Retrain both the CCD and visit fits."""
from reduce import *
from fields import RANGES,stats,interval
def forecast(e,b):
 errors=[]
 for k in np.unique(e.groups):
  test=e.groups==k
  keep=~test
  x=e.h
  X=np.c_[x,np.ones(len(x))]
  if np.linalg.matrix_rank(X[keep])<6:return {}
  try:y=e.reduce(train=keep)[-1]['median']*1000
  except ValueError:return {}
  # The fixed field intercept is supplied from an earlier disjoint population.
  t=np.c_[y,y-b]
  u=t[test]-x[test]@np.linalg.lstsq(x[keep],t[keep],rcond=None)[0]
  w=y[test]-X[test]@np.linalg.lstsq(X[keep],y[keep],rcond=None)[0]
  errors.append(np.c_[u,w])
 errors=np.vstack(errors)
 assert len(errors)==len(e.h)
 a,c,f=np.sqrt(np.mean(errors**2,axis=0))
 return dict(raw=a,fixed=c,free=f,gain=a-c,own_gain=a-f)
def run(partial=False):
 old=read('inputs/earlier_fields.tsv')
 out=[]
 for name in ['bright','faint']:
  cat=tab(name).set_index('source_id')
  for job,url in json.loads(Path('inputs/'+name+'.json').read_text()).items():
   f=Path('raw')/job
   if partial and not Path(str(f)+'.gz').exists():continue
   ids=parse_qs(urlsplit(url).query)['ID'][0].split(',')
   data,info=packet(f,ids)
   stamp=Path('tmp/chunks')/(job[:-4]+'_'+info['sha256'][:14]+'.json')
   if partial and not stamp.exists():continue
   cache=stamp.with_suffix('.cv.json')
   if cache.exists() and '--fresh' not in sys.argv:
    out.extend(json.loads(cache.read_text()))
    continue
   first=len(out)
   table=json.loads(stamp.read_text())
   for r in table:
    if r['status']!='ok':continue
    i=r['source_id'];g=r['G']
    b=next(interval(old,l,h).offset.median() for l,h in RANGES if l<=g<h)
    row=cat.loc[i]
    p=float(row.parallax);rv=float(row.radial_velocity)
    e=Epochs(io.BytesIO(data[i]),i,plx=p if np.isfinite(p) else 0.,rv=rv if np.isfinite(rv) else 0.)
    out.append(dict(source_id=i,G=g,prediction=b,**forecast(e,b)))
   cache.write_text(json.dumps(out[first:]))
   print(job,len(out),flush=True)
 summarize(pd.DataFrame(out),partial)

def summarize(d,partial=False):
 s=[]
 for j,(l,h) in enumerate(RANGES+[(4,5),(5,6),(6,9),(6,25),(9,15),(15,25)]):
  v=interval(d,l,h).dropna()
  if not len(v):continue
  s.append(dict(lo=l,hi=h,raw=v.raw.median(),fixed=v.fixed.median(),free=v.free.median(),**stats(v.gain,777+j),
       **{'own_'+k:z for k,z in stats(v.own_gain,723+j).items()}))
 if not partial:
  assert set(d.source_id)==set(read('results/new_field.tsv').query('status=="ok"').source_id)
  if '--tables' not in sys.argv:save(d,'forecast')
  save(s,'forecast_summary')
 print(pd.DataFrame(s).round(4).to_string(index=False))
if __name__=='__main__':
 if '--tables' in sys.argv:
  d=read('results/forecast.tsv')
  assert d.source_id.is_unique
  for k,fit in [('gain','fixed'),('own_gain','free')]:
   np.testing.assert_allclose(d[k],d.raw-d[fit],rtol=1e-8,atol=1e-7)
  summarize(d)
 else:run('--partial' in sys.argv)
