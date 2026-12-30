"""Table I/O shared by individual CRIRES nod checks."""
from pathlib import Path
import csv
D=Path(__file__).resolve().parent
O=D/'nods'
def read(p):return list(csv.DictReader(open(p)))
def save(path,rows):
    with open(path,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
