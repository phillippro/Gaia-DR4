"""Independent velocity normalizers for the no-orbit control.
Re-evaluate boundary-dominated velocity-jitter integrals.
"""
from rvfield import *
def main():
    rows=[]
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    data=sorted(set((r['key'],r['model'])for f in (OUT/'orbit').glob('w*_*.csv')for r in rd(f) if r['key']!='w14'))
    if idx>=len(data):return
    key,name=data[idx]
    d=dataset(key,name)
    for b in d.groups:
        r=d.v[None,b.sl]
        vals={str(n):float(b.reference(r,n)[0])for n in [96,192,384,512,640]}
        rows.append(dict(key=key,model=name,site=b.name,n=b.n,**vals))
    path=OUT/'zeros';path.mkdir(exist_ok=True)
    save(path/(key+'_'+name+'.csv'),rows)
    print(key,name,[(r['site'],r['96']-r['640'],r['384']-r['640'],r['512']-r['640'])for r in rows])
if __name__=='__main__':main()

