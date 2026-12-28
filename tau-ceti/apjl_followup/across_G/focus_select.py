from select_new import *
def make():
 z=set(lookup(Path('inputs/published.tsv')))|set(lookup(Path('inputs/orbit.tsv')))
 import gzip
 with gzip.open('inputs/parent_catalog.tsv.gz','rt') as f:
  a=[x for x in csv.DictReader(f,delimiter='\t') if x['source_id'] not in z and x['run']=='main' and x['center']=='True' and x['G'] and 9<=float(x['G'])<12]
 out=[]
 for near,n in [(True,144),(False,72)]:
  q=[x for x in a if (350<=float(x['period'])<380)==near]
  assert len(q)==(469 if near else 887)
  q.sort(key=lambda x:hashlib.sha256(('focus28:'+x['source_id']).encode('ascii')).hexdigest())
  for j,x in enumerate(q[:n],1):out.append(dict(x,order=j,band=9,near=near))
 for file in ['faint','bright']:
  assert not set(x['source_id'] for x in out)&set(lookup(Path('inputs/'+file+'.tsv')))
 assert not set(x['source_id'] for x in out)&set(Path('inputs/previous_ids.txt').read_text().split())
 req('focus',out)
if __name__=='__main__':make()
