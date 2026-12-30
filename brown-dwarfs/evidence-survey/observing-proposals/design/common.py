"""Proposal reproducibility helpers. No downloads or service requests."""
import csv,math,json,hashlib
from datetime import date,timedelta
from pathlib import Path
D=Path(__file__).resolve().parents[1]
I,O,S=D/'input',D/'results',D/'science'
for f in (I,O,S): f.mkdir(exist_ok=True)
def read(path):
    with Path(path).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def save(path,rows):
    rows=list(rows)
    with Path(path).open('w',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def keep(r,keys):return {k:r[k]for k in keys.split()}
def sig(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def only(rows,**fields):
    a,=[r for r in rows if all(r[k]==str(v)for k,v in fields.items())]
    return a
def fmt(x,k=2):return format(x,'.%df'%k)
def dates(start,end):
    a=date.fromisoformat(start);b=date.fromisoformat(end)
    return [(a+timedelta(days=i)).isoformat()for i in range((b-a).days+1)]
