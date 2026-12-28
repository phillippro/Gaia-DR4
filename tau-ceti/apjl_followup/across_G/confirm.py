"""Second-stage test. No selection or tuning on these AL offsets."""
from fields import *
from quality import tab
from forecast import forecast,packet,parse_qs,urlsplit,Epochs,io,json
from reduce import sha
def main():
 for line in Path('Confirmation.sha256').read_text().splitlines():
  digest,p=line.split()
  assert sha(Path(p).read_bytes())==digest
 new=tab('check')
 ids=set(new.source_id)
 taken=set(Path('inputs/previous_ids.txt').read_text().split())
 for k in ['bright','faint','focus','orbit']:taken.update(tab(k).source_id)
 assert not ids&taken and len(ids)==96
 z=read('results/check_fits.tsv')
 q=pd.concat([pd.read_csv('raw/checksingle%d.csv'%k,dtype={'source_id':str}) for k in range(2)])
 z=z.merge(q[['source_id','ruwe','astrometric_n_good_obs_al']].rename(columns={'ruwe':'single_ruwe'}),validate='1:1')
 assert (z.ngood==z.astrometric_n_good_obs_al).all() and set(z.source_id)==ids
 x=read('results/faint_fits.tsv').query('G<7 and status=="ok"')
 pred=x.offset.median()
 print('training median',pred)
 t=predict(z,pd.concat([x,read("inputs/earlier_fields.tsv").query("G<6 or G>=7")]))
 # predict assigns the first bin only for this second-stage sample
 a=t[t.status=='ok'].copy()
 assert np.allclose(a.prediction,pred)
 a['f1']=a.common-a.delta*.5
 a['f2']=a.common+a.delta*.5
 result=[]
 for j,(label,u) in enumerate([('primary',a.offset),('weighted',a.weighted),('chromatic',a.offset_col),('mean',a.common),('difference',a.delta),
    ('field1',a.f1),('field2',a.f2),('RUWE',a[a.single_ruwe<1.4].offset),('sat_below5pct',a[a.saturation<.05].offset),
    ('gate4_above95pct',a[a.gate4>=.95].offset),('early',a.early),('late',a.late),('gain',a.change),('combined',pd.concat([a.offset,x.offset]))]):
  b=u.dropna();r=stats(b,490+j)
  if not len(b):continue
  neg=sum(b<0)
  result.append(dict(test=label,**r,neg=neg,negative_p=binomtest(neg,sum(b!=0),alternative='greater').pvalue,q25=b.quantile(.25),q75=b.quantile(.75)))
 if '--tables' in sys.argv:
  w=read('results/check_forecast.tsv')
  assert w.source_id.is_unique and set(w.source_id)==set(a.source_id)
  for k,fit in [('gain','fixed'),('own_gain','free')]:
   np.testing.assert_allclose(w[k],w.raw-w[fit],rtol=1e-8,atol=1e-7)
 else:
  tab2=new.set_index('source_id')
  times=[]
  for job,url in json.loads(Path('inputs/check.json').read_text()).items():
   ids=parse_qs(urlsplit(url).query)['ID'][0].split(',')
   data,_=packet(Path('raw')/job,ids)
   for sid in ids:
    if sid not in set(a.source_id):continue
    row=tab2.loc[sid]
    p=float(row.parallax);rv=float(row.radial_velocity)
    e=Epochs(io.BytesIO(data[sid]),sid,plx=p if np.isfinite(p) else 0.,rv=rv if np.isfinite(rv) else 0.)
    times.append(dict(source_id=sid,**forecast(e,pred)))
  w=pd.DataFrame(times)
  save(w,'check_forecast')
 for j,key in enumerate(['gain','own_gain']):
  result.append(dict(test='CV_'+key,**stats(w[key],950+j)))
 save(a,'check_stars');save(result,'confirmation')
 save([dict(octant=k,n=len(g),med=g.offset.median(),jack=a[a.octant!=k].offset.median(),neg=(g.offset<0).sum()) for k,g in a.groupby('octant')],'check_octants')
 print(pd.DataFrame(result).round(6).to_string(index=False))
 print('absolute error before and after',a.raw_abs.median(),a.corr_abs.median(),'median saturation',a.saturation.median())
if __name__=='__main__':main()
