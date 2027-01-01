"""Definitions shared between the satellite calculations and the independent checks."""
from pathlib import Path
import csv,math,sys,itertools
from freeze import ROOT,digest,FULL
sys.path.insert(0,str(ROOT/"src"))
if not __debug__:raise RuntimeError("Enable assertions")
REF=ROOT/"reference"
TABLE=ROOT/"tables"
RES=ROOT/"results"
MJ=1047.35
LAWS=("U","S")
BANDS=("short","long")
SITES=(1,2)
TEST=(3,10)
PERIODS=TEST+(30,100,300)
FRAC={"short":math.log(4.)/math.log(14.),"long":math.log(3.5)/math.log(14.)}
N=32
def read(f):
    with f.open(newline="")as s:return list(csv.DictReader(s))

def rows(k):
    return read(TABLE/(k+".csv"))

def save(k,records):
    records=list(records)
    assert records and all(list(v)==list(records[0])for v in records)
    TABLE.mkdir(exist_ok=True)
    file=TABLE/(k+".csv")
    tmp=file.with_suffix(".part")
    with tmp.open("w",newline="")as s:
        w=csv.DictWriter(s,fieldnames=list(records[0]),lineterminator="\n")
        w.writeheader();w.writerows(records)
    tmp.replace(file)

def store(path,**kw):
    import numpy as np
    temp=path.with_suffix(".partial.npz")
    path.parent.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(temp,**kw)
    temp.replace(path)

def check():
    ledger=REF/"inputs.csv"
    assert digest(ledger.read_bytes())=="d367ddce8a37a620e28a75af80e5a42752836f9e78b8717754bb7f4c31df1380"
    entries=read(ledger)
    assert len(entries)==58
    for r in entries:assert digest((ROOT/r["path"]).read_bytes())==r["sha256"],r["path"]

def jobs():
    data=[]
    for r in read(REF/"runs.csv"):
        if r["name"]not in FULL:continue
        law,band=FULL[r["name"]]
        data.append(dict(law=law,band=band,name=r["name"],seed=int(r["seed"]),count=int(r["n"]),logW=float(r["logW"])))
    assert len(data)==16 and len({v["seed"]for v in data})==16
    assert sum(r["count"]for r in data)==96202
    for i in range(4):
        for lab in FULL:
            yield [v for v in data if v["name"]==lab][i]

def file_for(job,key):
    return RES/(key+"_"+str(job["seed"])+".npz")

def logsum(vals):
    top=max(vals)
    return top+math.log(math.fsum(math.exp(v-top)for v in vals))

