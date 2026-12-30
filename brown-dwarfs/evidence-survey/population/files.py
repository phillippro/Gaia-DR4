"""CSV helpers used only by the follow-up population checks."""
from pathlib import Path
import csv,math
D=Path(__file__).resolve().parent
I=D/'input'
O=D/'results'
for p in [I,O]:p.mkdir(exist_ok=True)
def read(f):
    with open(f,encoding='utf-8',newline='')as fp:return list(csv.DictReader(fp))
def save(f,rows):
    rows=list(rows)
    assert rows
    with open(f,'w',encoding='utf-8',newline='')as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def number(row,*args):return [float(row[k])for k in args]
def keep(row,fields):return {k:row[k]for k in fields.split()}
def one(table,**where):
    hit,=[v for v in table if all(v[k]==str(x)for k,x in where.items())]
    return hit

