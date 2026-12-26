"""Compare NADC Parquet values with ESA DataLink using the published physical types."""
from pathlib import Path
import tempfile,csv,json,hashlib,sys,struct
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'epoch'))
from data import Epochs,TAU
M=HERE/'mirror'

def typed(s,kind):
    if kind.startswith('list'):
        vals=s.strip('()[]').split(',')
        return tuple(typed(z.strip(),kind.split(': ')[1].split('>')[0].split()[0]) for z in vals)
    if s.lower() in ('','nan','null'):return None
    if kind in ['int32','int64']:return int(s)
    if kind=='bool':
        assert s.lower() in ['true','false','0','1']
        return s.lower() in ['true','1']
    if kind=='float':return struct.pack('>f',float(s))
    if kind=='double':return struct.pack('>d',float(s))
    raise ValueError(kind)
def check():
    meta=json.loads((M/'archive.json').read_text())
    types=meta['types']
    def frame(p):
        with p.open() as f:
            table=list(csv.DictReader(f))
        out={r['transit_id']:r for r in table}
        assert len(out)==len(table)==meta['n_transits'] and set(types)==set(table[0])
        assert all(r['source_id']==TAU for r in table)
        return out
    assert hashlib.sha256((M/'nadc_tau.csv').read_bytes()).hexdigest()==meta['csv_sha256']
    t,u=[frame(M/n) for n in ['esa_tau.csv','nadc_tau.csv']]
    assert set(t)==set(u)
    diff={}
    for k,typ in types.items():
        z=[j for j in t if typed(t[j][k],typ)!=typed(u[j][k],typ)]
        if z:diff[k]=len(z)
    print('Column mismatch counts:',diff)
    a,b=[Epochs(M/n) for n in ['esa_tau.csv','nadc_tau.csv']]
    assert np.array_equal(a.ids,b.ids) and np.array_equal(a.mask,b.mask)
    assert np.array_equal(a.groups,b.groups)
    r,s=[x.reduce()[-1] for x in [a,b]]
    change={k:float(1e3*max(abs(r[k]-s[k]))) for k in r}
    print('Largest visit changes in microarcseconds:',change)
    # CSV decimal spelling differs. Cast both files back to the native schema.
    def canonical(v,typ):
        if typ.startswith('list'):
            return '('+', '.join(canonical(z.strip(),typ.split(': ')[1].split('>')[0].split()[0]) for z in v.strip('()[]').split(','))+')'
        if typ=='float' and v.lower() not in ('','nan','null'):return str(float(np.float32(v)))
        return v
    with tempfile.TemporaryDirectory() as td:
        rows=[]
        for d in (t,u):
            path=Path(td)/'typed.csv'
            with path.open('w',newline='') as stream:
                w=csv.writer(stream)
                w.writerow(types)
                for i in sorted(d):
                    w.writerow([canonical(d[i][k],typ) for k,typ in types.items()])
            rows.append(Epochs(path).reduce()[-1])
        canon={k:float(1e3*max(abs(rows[0][k]-rows[1][k]))) for k in r}
    print('After restoration of archive types:',canon)
    assert not diff and max(canon.values())<.001
    return dict(transits=len(t),columns=len(types),typed_cells=len(types)*len(t),disagreements=diff,
       usable_visits=len(a.ids),ccd=int(a.mask.sum()),csv_decimal_change_uas=change,typed_change_uas=canon,groups=len(np.unique(a.groups)),
       esa_sha256=hashlib.sha256((M/'esa_tau.csv').read_bytes()).hexdigest(),nadc_sha256=meta['csv_sha256'])
if __name__=='__main__':
    result=check()
    (HERE/'checks/mirror.json').write_text(json.dumps(result,indent=2)+'\n')
