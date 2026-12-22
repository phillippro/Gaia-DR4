"""Cross-verify separation for all parent stars and coordinates before search."""
from pathlib import Path
import csv,json,sys
import numpy as np
from scipy.spatial import cKDTree
D=Path(__file__).resolve().parent;R=D.parent.parent
def coordinates(path):
 rows=list(csv.DictReader(path.open()))
 ra,dec=np.deg2rad([[float(r[col]) for r in rows] for col in ('ra','dec')])
 return np.array([np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)]).T
def degrees(q,s):
 return float(np.degrees(2*np.arcsin(cKDTree(s).query(q)[0].min()/2)))
def main():
 extra=[a['source_id'] for a in csv.DictReader((D/'field/extra.csv').open())]
 assert extra==[a['source_id'] for j in ('epoch/split.csv','newtest/selection.csv') for a in csv.DictReader((R/j).open())]
 old=coordinates(R/'field/selection.csv')
 ext=coordinates(R/'hybrid/external/field/selection.csv')
 z=coordinates(D/'field/selection.csv')
 reg=list(json.loads((D/'field/regions.json').read_text()).keys())
 rows=list(csv.DictReader((D/'field/selection.csv').open()))
 region=np.array([r['region'] for r in rows])
 assert len(set(region))==len(reg)==5 and set(reg)==set(region)
 summary={k:dict(legacy_deg=degrees(sub,old),test04_deg=degrees(sub,ext)) for k,sub in [('all',z)]+[(j,z[region==j]) for j in reg]}
 print(summary)
 if '--write' in sys.argv:(D/'separation.json').write_text(json.dumps(summary,indent=2)+'\n')
 else:
  ref=json.loads((D/'separation.json').read_text())
  assert all(abs(ref[k][j]-v)<1e-8 for k in summary for j,v in summary[k].items())
if __name__=='__main__':main()
