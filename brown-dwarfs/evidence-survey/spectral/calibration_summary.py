"""Compare preregistered mock campaigns. Calibrate each statistic one way,
evaluate on the other integration, exchange, and retain every cell.
"""
from calibrators import *
def held(z,rep):
    d,masks={},{}
    for k in cases:
        d[k]=np.load(where(z,k,rep),allow_pickle=False,mmap_mode='r')
        assert d[k].shape==(len(worlds),len(SCENS),24576,len(LABELS))
        assert np.isfinite(d[k]).all()
        with np.load(P/f'{k}_{rep}.npz',allow_pickle=False) as f:
            masks[k]=(f['model'].astype(int)&1).astype(bool)
        assert min(masks[k].sum(),(~masks[k]).sum())>1750
    return d,masks
def calibrate(banks):
    d,masks=banks
    edges=[]
    for k in ['response','steady']:
        for g,w in enumerate(worlds):
            for a,flag in enumerate((~masks[k],masks[k])):
                for j,params in enumerate(SCENS):
                    if spec(params) not in ('single','grid'):continue
                    q=d[k][g,j,flag]
                    cut=np.quantile(q,[.99,.995],axis=0,method='higher')
                    edges.append((cut,k,w,a,j,len(q)))
    out=[]
    for scope in ['single','grid']:
        r=[x for x in edges if scope=='grid' or spec(SCENS[x[4]])=='single']
        assert len(r)==(60 if scope=='single' else 132)
        for j,name in enumerate(LABELS):
            for l,e in enumerate((.01,.005)):
                cut,k,w,a,b,n=max(r,key=lambda x:x[0][l,j])
                out.append(dict(scope=scope,stat=name,alpha=e,cut=float(cut[l,j]),limiting=k,
                                law=w,planet=a,scenario=b,m=n))
    return out
def cross(z):
    banks={j:held(z,j) for j in (3,4)}
    records=[];runs=[]
    for j,h in [(3,4),(4,3)]:
        sets=calibrate(banks[j])
        for i,r in enumerate(sets):runs.append(dict(design=z,cal=j,test=h,rule=i,**r))
        d,masks=banks[h]
        for k in cases:
            mask=masks[k]
            for g,w in enumerate(worlds):
                for l,(f,e,t) in enumerate(SCENS):
                    x=d[k][g,l]
                    # Sort within the two host states once for all rules.
                    q0=np.sort(x[~mask],axis=0)
                    q1=np.sort(x[mask],axis=0)
                    for i,r in enumerate(sets):
                        c=LABELS.index(r['stat'])
                        y0=len(q0)-np.searchsorted(q0[:,c],np.float32(r['cut']),side='right')
                        y1=len(q1)-np.searchsorted(q1[:,c],np.float32(r['cut']),side='right')
                        records.append(dict(design=z,cal=j,rule=i,truth=k,world=w,error=l,
                                            n0=len(q0),n1=len(q1),y0=int(y0),y1=int(y1)))
    savep('rules_'+str(z),runs)
    savep('rates_'+str(z),records)
    if not z:
        savep('conditions',[dict(error=i,floor=f,glitch=e,type=t,group=spec(q)) for i,q in enumerate(SCENS) for f,e,t in [q]])
        verify()
    print(len(runs),len(records),flush=True)
if __name__=='__main__' and sys.argv[1]=='cross':
    cross(int(os.environ['SLURM_ARRAY_TASK_ID']))
