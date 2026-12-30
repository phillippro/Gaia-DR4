"""Choose 16-visit campaigns from visibility and template geometry only.
No access to injected amplitudes, period labels or simulated detections.
"""
import csv,math,os,sys,collections
import numpy as np
from scipy.linalg import null_space
from pathlib import Path
D=Path(__file__).resolve().parents[1]
S=D/'tables'/'sum'
def read(p):
    with p.open()as h:return list(csv.DictReader(h))
def save(p,g):
    with p.open('w',newline='')as h:
        w=csv.DictWriter(h,list(g[0]))
        w.writeheader();w.writerows(g)
def candidates():
    base=read(D/'inputs'/'sum_dates.csv')
    return base,list(dict.fromkeys(r['hd']for r in base)),read(D/'inputs'/'sum_windows.csv')
def score(rows):
    # Protect the frequency in a sky fit at 31 generic design periods.
    t=np.array([float(r['bmjd'])for r in rows]);T=np.ptp(t)
    assert min(np.diff(t))>=10 and len(t)==16
    p=np.array([[float(r['zero_'+c])for c in 'en']for r in rows])
    x=t-t.mean();d=x/365.25
    H=np.column_stack([np.kron(np.column_stack([d**j for j in range(3)]),np.eye(2)),p.ravel()])
    R=null_space(H.T).T
    def space(f):
        a=f[:,None]*(2*np.pi*x[None,:])
        X=np.stack([np.cos(a),np.sin(a)],axis=2)
        Z=np.einsum('fti,ab->ftaib',X,np.eye(2)).reshape(len(f),32,4)
        return R@Z
    design=1./np.geomspace(48.,680.,31)
    grid=np.linspace(.001,.1,math.ceil(4*T*.099)+1)
    extra=[abs(design+j/365.25)for j in (-2,-1,1,2)]+[design/2,design*2,design/1.1001,design/.8999]
    freq=np.unique(np.concatenate([grid,*extra]))
    freq=freq[(freq>=.001)&(freq<=.1)]
    # 31 x 25 x 4 at assumed periods. At every alternative fit all four
    # sky coefficients. Ignore rivals inside the period tolerance.
    Z=space(design)
    X=space(freq)
    U=np.linalg.qr(X,mode='reduced')[0]
    E=np.einsum('fki,fki->f',Z,Z)
    Y=U.transpose(0,2,1).reshape(-1,len(R))@Z.transpose(1,0,2).reshape(len(R),-1)
    Y=Y.reshape(len(freq),4,len(design),4)
    power=np.einsum('fiax,fiax->fa',Y,Y)
    e=abs(design[None,:]/freq[:,None]-1.)>.10
    best=np.where(e,power,-1.).max(axis=0)
    gap=(E-best)/32.
    assert min(gap)>-1.e-10
    # Average orientation over unit-norm projected circular orbits, with
    # a small floor in the geometric mean to limit influence of near-ties.
    return dict(score=np.exp(np.mean(np.log(.01+gap)))-.01,weak=gap.min(),typical=np.median(gap),
                unprojected=np.mean(E)/32.,span_days=T)
def draw(w,season,mode,rng,slots):
    q=[[r for r in w if int(r['season'])==j+1]for j in range(len(slots))]
    chosen=[]
    for j,(a,n)in enumerate(zip(q,slots)):
        if mode==0:sel=np.linspace(0,len(a)-1,n).round().astype(int)
        else:
            for _ in range(5000):
                if mode==1:
                    sel=np.sort(rng.choice(len(a),n,replace=False))
                elif mode==2:
                    sel=np.array([rng.choice(k)for k in np.array_split(np.arange(len(a)),n)])
                else:
                    # Sample edges and interiors with more time on the shoulders.
                    sel=np.sort(np.append([rng.integers(0,4),len(a)-1-rng.integers(0,4)],
                                      rng.choice(np.arange(4,len(a)-4),n-2,replace=False)))
                if min(np.diff(sel))>=3:break
            else:raise ValueError('spacing could not be met')
        chosen.extend(a[i]for i in sel)
    assert len(chosen)==16 and len(slots)==season
    return chosen
def run(index):
    base,keys,windows=candidates();k=keys[index]
    seed=8930273+int(k)
    rng=np.random.default_rng(seed)
    w=[r for r in windows if r['hd']==k]
    original=[r for r in base if r['hd']==k and r['program']=='three']
    assert original and w and len(original)==16
    rank=[];choices=[]
    for tag,slots in [('mix3',[6,5,5]),('mix4',[4,4,4,4])]:
        subset=[]
        for j in range(193):
            method=0 if j==0 else 1+(j-1)%3
            q=draw(w,len(slots),method,rng,slots)
            subset.append((q,dict(hd=k,plan=tag,trial=j,scheme=method,seed=seed,**score(q))))
        if tag=='mix3':
            subset.append((original,dict(hd=k,plan=tag,trial=-1,scheme=-1,seed=seed,**score(original))))
        best=max(subset,key=lambda p:p[1]['score'])
        for _,d in subset:rank.append(dict(**d,selected=int(d is best[1])))
        # Retain both the evenly spaced control and the best calendar.
        for name,a in [(tag,best),('span'+tag[-1],subset[0])]:
            for r in a[0]:
                choices.append(dict({c:r[c]for c in w[0]},program=name,trial=a[1]['trial']))
        print(k,tag,best[1],flush=True)
    assert len(choices)==64 and len(rank)==387
    save(S/f'choose_{k}_grid.csv',rank)
    save(S/f'choose_{k}_epochs.csv',choices)
def finish(write=False):
    base,keys,windows=candidates()
    grid=[];dates=[]
    for k in keys:
        g=read(S/f'choose_{k}_grid.csv');u=read(S/f'choose_{k}_epochs.csv')
        assert len(g)==387 and len(u)==64
        for j in ('3','4'):
            w=[r for r in g if r['plan']=='mix'+j]
            assert len(w)==(194 if j=='3'else 193)
            best,=[r for r in w if r['selected']=='1']
            assert float(best['score'])==max(float(q['score'])for q in w)
            for tag,i in [('mix'+j,best['trial']),('span'+j,'0')]:
                sub=[v for v in u if v['program']==tag]
                assert len(sub)==16 and all(r['trial']==i and float(r['max_sun'])<-18. for r in sub)
                assert all(float(r['min_alt'])>= (30 if k=='206505'else 40)for r in sub)
                old,=[r for r in w if r['trial']==i]
                for p,y in score(sub).items():assert abs(float(old[p])-y)<1.e-9,(k,tag,p,old[p],y)
        grid.extend(g);dates.extend(u)
    if write:
        save(D/'results'/'sum14_dates_rank.csv',grid)
        save(D/'inputs'/'sum_extended.csv',dates)
    else:
        assert read(D/'inputs'/'sum_extended.csv')==dates and read(D/'results'/'sum14_dates_rank.csv')==grid
    print(len(grid),'calendars',len(dates),'entries')
if __name__=='__main__':
    if sys.argv[1]=='run':run(int(os.environ['SLURM_ARRAY_TASK_ID']))
    else:finish(sys.argv[1]=='write')
