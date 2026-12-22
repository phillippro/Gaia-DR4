"""Angles in degrees between all actual parents, including those without stellar masses."""
from pathlib import Path
import csv,json,sys
import numpy as np
from scipy.spatial import cKDTree
D=Path(__file__).resolve().parent;R=D.parent.parent
def read(p):return list(csv.DictReader(p.open()))
def coordinates(rows):
 ra,dec=np.deg2rad([[float(r[col]) for r in rows] for col in ('ra','dec')])
 return np.array([np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)]).T
def degrees(q,s):
 return float(np.degrees(2*np.arcsin(np.clip(cKDTree(s).query(q)[0].min()/2,0,1))))
def main():
 extra={a['source_id'] for a in read(D/'field/extra.csv')}
 assert extra=={a['source_id'] for j in ('epoch/split.csv','newtest/selection.csv','rv/sample.csv') for a in read(R/j)}
 lock=json.loads((R/'multi/design.json').read_text())
 a=read(R/'field/selection.csv')
 groups={k:coordinates([r for r in a if r['region'] in lock[k+'_regions']]) for k in ('train','cal')}
 assert len(groups['train'])+len(groups['cal'])==len(a)
 groups['test04']=coordinates(read(R/'hybrid/external/field/selection.csv'))
 groups['test05']=coordinates(read(R/'multi/external/field/selection.csv'))
 rows=read(D/'field/selection.csv')
 z=coordinates(rows)
 reg=list(json.loads((D/'field/regions.json').read_text()).keys())
 region=np.array([r['region'] for r in rows])
 assert len(set(region))==len(reg)==12 and set(reg)==set(region)
 summary={k:{g+'_deg':degrees(sub,v) for g,v in groups.items()} for k,sub in [('all',z)]+[(j,z[region==j]) for j in reg]}
 for j in reg:summary[j]['other_new_deg']=degrees(z[region==j],z[region!=j])
 summary['all']['other_new_deg']=min(summary[j]['other_new_deg'] for j in reg)
 print(summary)
 if '--write' in sys.argv:(D/'separation.json').write_text(json.dumps(summary,indent=2)+'\n')
 else:
  ref=json.loads((D/'separation.json').read_text())
  assert all(abs(ref[k][j]-v)<1e-8 for k,t in summary.items() for j,v in t.items())
if __name__=='__main__':main()
