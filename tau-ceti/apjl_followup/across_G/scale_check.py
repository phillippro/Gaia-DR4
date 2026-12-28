"""Verify amplitude sensitivity and subgroup counts directly from orbit projections."""
import csv,statistics
from pathlib import Path
def read(name):
 with Path('results/'+name+'.tsv').open() as f:return list(csv.DictReader(f,delimiter='\t'))
s=read('sensitivity')
out=[]
for label,sel in [('targeted',lambda x:x['setname']=='focus'),('broad',lambda x:x['setname']!='focus')]:
 for lt in (True,False):
  t=[x for x in s if sel(x) and x['run']=='main' and 9<=float(x['G'])<12 and 350<=float(x['period'])<380 and (float(x['axis'])<5*float(x['axis_error']))==lt]
  for r in t:
   value=-float(r['field'])*float(r['C'])**2/float(r['equivalent'])
   assert abs(value-float(r['delta_scale']))<1e-9
  out.append(dict(sample=label,below5=lt,n=len(t),pos=sum(float(x['C'])>0 for x in t),
   stable_pos=sum(float(x['C'])>0 and int(x['n_flip'])==0 for x in t),stable=sum(int(x['n_flip'])==0 for x in t),
   median_abs_scale=statistics.median(abs(float(x['delta_scale'])) for x in t),
   median_abs_equivalent=statistics.median(abs(float(x['equivalent'])) for x in t)))
with Path('results/scale_check.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=out[0],delimiter='\t',lineterminator='\n')
 w.writeheader();w.writerows(out)
