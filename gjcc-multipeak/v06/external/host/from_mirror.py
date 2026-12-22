"""Rebuild catalog host parameters from the checked mirror without new network access."""
import csv,argparse,math
from pathlib import Path
import numpy as np
import hosts
from fetch import KEYS,D
def cell(k,v):
 if v is None:return ''
 if k in ('source_id','flags_flame'):return str(v)
 return str(np.float32(v)) if math.isfinite(v) else ''
def cached():
 return {r['source_id']:r for r in csv.DictReader((D/'mirror.csv').open())}
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--field',type=Path,default=D.parent/'field')
 p.add_argument('--out',type=Path,default=D/'hosts_check.csv')
 a=p.parse_args()
 hosts.load_tap=cached
 hosts.report(a.field,a.out)
