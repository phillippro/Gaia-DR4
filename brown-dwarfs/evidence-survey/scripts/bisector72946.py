"""Audit velocities and match tabulated line asymmetries before any period test.

VizieR J/A+A/585/A46/table8. Its numeric BJD is relative to 2450000.
The printed long-form table shows BJD minus 2400000. In both cases
MJD is BJD minus 2400000.5 in the input barycentric time system.
"""
from pathlib import Path
import csv,numpy as np,hashlib
D=Path(__file__).resolve().parents[1]
def make():
    p=D.parent/'multi-host/input/source/72946_table8.tsv'
    z=hashlib.sha256(p.read_bytes()).hexdigest()
    data=[line for line in p.read_text().splitlines() if line.startswith(('SOPHIE','ELODIE'))]
    x=np.load(D/'inputs/72946.npz',allow_pickle=False)
    ins=x['ins'][x['ii']];s=[]
    for line in data:
        name,t,v,e,b=line.split('\t')
        t=float(t)+49999.5;v,e=float(v)*1000.,float(e)*1000.
        k,=np.where((ins==name)&(abs(x['tr']-t)<1.e-7))[0]
        assert abs(v-x['yr'][k])<.00001 and abs(e-x['er'][k])<.00001
        assert bool(b.strip())==(name=='SOPHIE')
        s.append(dict(inst=name,t=t,rv=v,sigma=e,index=k,BIS=float(b)*1000 if b.strip() else '',
                      before_fibre=int(t<55729.5) if b.strip() else '',sha256=z))
    assert len(s)==65 and len({r['index'] for r in s})==len(s)
    q=[r for r in s if r['inst']=='SOPHIE'];assert len(q)==20 and sum(r['before_fibre'] for r in q)==4
    with (D/'inputs/activity72946.csv').open('w') as f:
        w=csv.DictWriter(f,list(s[0]));w.writeheader();w.writerows(s)
    print(z,len(s),len(q))
if __name__=='__main__':make()
