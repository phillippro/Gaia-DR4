"""Offline checks. All ID joins are on the original decimal strings."""
from reduce import *
from scipy.stats import binomtest
from fields import interval,RANGES
def membership():
 for doc in ['Focus','Interpretation','Design','Confirmation']:
  for line in Path(doc+'.sha256').read_text().splitlines():
   digest,p=line.split()
   assert sha(Path(p).read_bytes())==digest
 previous=set(Path('inputs/previous_ids.txt').read_text().split())
 new=set()
 for name,n in zip(['bright','faint','orbit','focus','check'],[384,576,360,216,96]):
  d=tab(name)
  assert len(d)==d.source_id.nunique()==n
  assert not (new|previous)&set(d.source_id)
  new.update(d.source_id)
 assert set(tab('earlier_fields').source_id)<=previous
 assert set(tab('published').source_id)<=previous
 b=tab('bright_frame')
 for l,offset in [(4,144),(4.5,144),(5,40),(5.5,40)]:
  ranked=b[b.frame&(b.band==str(float(l)))].sort_values('rank_hash').iloc[offset:]
  s=ranked[~ranked.source_id.isin(previous)].head(96)
  t=tab('bright')
  assert list(t[t.band==l].source_id)==list(s.source_id)
 with gzip.open('inputs/census.txt.gz','rt') as fp:census=set(fp.read().split())
 assert len(census)==529726 and not census & set(pd.concat([tab(k) for k in ['bright','faint','check']]).source_id)
 e=tab('eligibility')
 assert (e.excluded==e.source_id.isin(census)).all()
 for l,r in e.groupby('band'):
  a=pd.read_csv('raw/catalog_%02d.csv'%l,dtype={'source_id':str})
  assert list(a.source_id)==list(r.source_id) and a.random_index.is_monotonic_increasing
  d=tab('faint')
  assert list(d[d.band==l].source_id)==list(r[~r.excluded].source_id[:96])
 cat=read('inputs/parent_catalog.tsv.gz')
 assert not set(cat.source_id)&set(pd.concat([tab('bright'),tab('faint')]).source_id)
 for name,groupby,prefix in [('orbit',['band','center'],'orbit28:'),('focus',['near'],'focus28:')]:
  a=cat[(cat.run=='main')&(cat.G>=6)].copy()
  if name=='focus':
   a=interval(a[a.center],9,12)
   a=a[~a.source_id.isin(pd.concat([tab('published'),tab('orbit')]).source_id)]
   a['near']=a.period.between(350,380,inclusive='left')
   groupby='near'
  else:a['band']=np.minimum(18,np.floor(a.G/3)*3)
  for k,x in tab(name).groupby(groupby):
   y=a.groupby(groupby).get_group(k)
   ids=sorted(y.source_id,key=lambda i:sha((prefix+i).encode()))
   start=int(x.order.min())-1
   assert list(x.source_id)==ids[start:start+len(x)]
 print('Verified selection and membership',len(new),len(previous),'excluded within faint frame',e.excluded.sum())
def measured(tables=False):
 from quality import single
 check=pd.concat([pd.read_csv('raw/checksingle%d.csv'%j,dtype=dict(source_id=str)) for j in range(2)])
 counts1=pd.concat([single().set_index("source_id").single_count,check.set_index("source_id").astrometric_n_good_obs_al])
 assert counts1.index.is_unique
 q=read('inputs/parallax_full.tsv.gz').set_index('source_id')
 counts=[]
 for name in ['bright','faint','orbit','focus','check']:
  t=read('results/'+name+'_fits.tsv')
  v=read('results/'+name+'_visits.tsv.gz')
  logs=json.loads(Path('results/'+name+'_packets.json').read_text())
  requests=json.loads(Path('inputs/'+name+'.json').read_text())
  assert requests=={k:x['url'] for k,x in logs.items()}
  for job,u in logs.items():
   ids=parse_qs(urlsplit(u['url']).query)['ID'][0].split(',')
   chunk=t[t.packet==job]
   assert len(ids)==u['sources']==len(chunk) and set(ids)==set(chunk.source_id)
   assert chunk.nraw.sum()==u['transits']
   if tables:continue
   _,info=packet(Path('raw')/job,ids)
   assert info=={k:u[k] for k in info}
  assert t.nraw.sum()==sum(x['transits'] for x in logs.values())
  assert set(t.source_id)==set(tab(name).source_id)
  t=t.set_index('source_id')
  ref=q.loc[t.index,'astrometric_n_good_obs_al_single'] if name in ('orbit','focus') else counts1.loc[t.index]
  assert (ref==t.ngood).all(),(name,(ref!=t.ngood).sum())
  a=t[t.status=='ok']
  assert set(v.source_id)==set(a.index)
  assert not v.duplicated(['source_id','transit_id']).any()
  diff=[]
  for sid,x in v.groupby('source_id'):
   assert x.ccd.sum()==a.loc[sid,'nccd'] and x.ccd.min()>=5 and len(x)==a.loc[sid,'visits']
   H=x[sky].values
   Q=np.linalg.qr(H)[0]
   d=np.ones(len(x))-Q@Q.sum(axis=0)
   diff.append(abs((d@x['median'].values)/(d@d)-a.loc[sid,'offset']))
  assert max(diff)<1e-4
  counts.append(dict(label=name,packets=len(logs),requested=len(t),used=len(a),transits=int(t.nraw.sum()),accepted=int(t.ngood.sum()),retained=len(v),ccd=int(v.ccd.sum()),max_offset_error=max(diff),catalog_mismatch=int((ref!=t.ngood).sum())))
 if tables:
  print('Checked visit tables and packet metadata. No raw CCD files were read.')
  expected=read('results/audit.tsv')
  for col in expected.columns:
   if col!='max_offset_error':assert list(expected[col])==[row[col] for row in counts]
 else:
  save(counts,'audit')
 print(pd.DataFrame(counts).to_string(index=False))
 s=read('results/field_stats.tsv')
 a=read('results/new_field.tsv').query('status=="ok"')
 for r in s.itertuples():
  z=interval(a,r.lo,r.hi)
  assert len(z)==r.n and (z.offset>0).sum()==r.pos
  np.testing.assert_allclose([r.med,r.p],[z.offset.median(),binomtest(int(r.pos),int(r.n)).pvalue],atol=1e-8)
 for label in ['earlier','new','focus']:
  t=read('results/'+label+'_orbits.tsv')
  d=read('results/noise_sources_'+label+'.tsv')
  np.testing.assert_allclose(t.set_index('source_id').sort_index().C,d.set_index('source_id').sort_index().C,atol=1e-7)
  np.testing.assert_allclose(t.C,t.vx/np.sqrt(t.vv),atol=1e-9)
  assert (t.absC<=1).all() and (t.C*t.equivalent<=0).all()
 print('All checks passed')
if __name__=='__main__':
 membership()
 if '--selection' not in sys.argv:measured('--tables' in sys.argv)
