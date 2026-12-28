from queries import *
import sys
P=Path('..')
def read(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t' if p.suffix=='.tsv' else ','))
def write(p,rows):
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def lookup(p):return {x['source_id']:x for x in read(p)}
def req(name,rows):
 assert len(set(x['source_id'] for x in rows))==len(rows)
 write(Path('inputs/'+name+'.tsv'),rows)
 ids=[x['source_id'] for x in rows]
 jobs={name+'_%03d.csv'%(j//12):epochs(ids[j:j+12]) for j in range(0,len(ids),12)}
 Path('inputs/'+name+'.json').write_text(json.dumps(jobs,indent=2)+'\n')
 print(name,len(ids),len(jobs),flush=True)
def bright():
 b=lookup(P/'raw/bright6.csv');v=lookup(P/'raw/rvflags.csv');frame=read(P/'out/field_frame.tsv')
 seen=set()
 for p in ('stars','fresh_fits','reserve_fits','previous_fits'):seen.update(lookup(P/('mechanism/data/'+p+'.tsv')))
 seen.update(lookup(P/'out/epoch_provenance.tsv'))
 out=[]
 for g,j in [('4.0',144),('4.5',144),('5.0',40),('5.5',40)]:
  d=sorted([x for x in frame if x['frame']=='True' and x['band']==g],key=lambda x:x['rank_hash'])
  for k,x in enumerate(d[j:],j+1):
   i=x['source_id']
   if i in seen:continue
   assert x['selected']=='False' and x['census']=='False' and x['previous']=='False'
   out.append(dict(b[i],radial_velocity=v[i]['radial_velocity'],band=g,order=k))
   if len(out)%96==0:break
 assert len(out)==384
 req('bright',out)
def orbits():
 d=read(P/'magnitude_extension/data/sky_directions.tsv')
 seen=set(lookup(P/'magnitude_extension/data/sample.tsv'))
 out=[]
 for lo in (6,9,12,15,18):
  for c,n in [('True',48),('False',24)]:
   a=[x for x in d if x['run']=='main' and x['center']==c and x['G'] and lo<=float(x['G'])<lo+3+(6 if lo==18 else 0)]
   a.sort(key=lambda x:hashlib.sha256(('orbit28:'+x['source_id']).encode('ascii')).hexdigest())
   k=64 if n==48 else 32
   assert all(x['source_id'] in seen for x in a[:k])
   for j,x in enumerate(a[k:k+n],k+1):
    assert x['source_id'] not in seen
    out.append(dict(x,order=j,band=lo))
 assert len(out)==360
 req('orbit',out)
def exclusion():
 w=set()
 for tag in ['orb_ids','win_other','oa_m','two_s','multi_m','multi_s']:
  with (P/('raw/'+tag+'.csv')).open() as f:
   for x in csv.DictReader(f):
    if any(x.get(k) and 210<=float(x[k])<510 for k in ('period','period2')):w.add(x['source_id'])
 assert len(w)==529726
 return w
def faint():
 w=exclusion()
 old=set(lookup(P/'magnitude_extension/data/field_roster.tsv'))|set(lookup(P/'magnitude_extension/data/sample.tsv'))
 out=[];allrows=[]
 for lo,hi,r,c in bins:
  d=read(Path('raw/catalog_%02d.csv'%lo))
  assert len(d)==120 and all(lo<=float(x['phot_g_mean_mag'])<hi and r<int(x['random_index'])<c for x in d)
  assert [int(x['random_index']) for x in d]==sorted(set(int(x['random_index']) for x in d))
  n=0
  for j,x in enumerate(d,1):
   sid=x['source_id'];assert sid not in old
   use=sid not in w and n<96
   allrows.append(dict(source_id=sid,band=lo,order=j,excluded=sid in w,use=use))
   if use:out.append(dict(x,band=lo,order=j));n+=1
  print(lo,n)
 write(Path('inputs/eligibility.tsv'),allrows)
 req('faint',out)
if __name__=='__main__':
 for k in sys.argv[1:]:dict(bright=bright,orbit=orbits,faint=faint)[k]()
