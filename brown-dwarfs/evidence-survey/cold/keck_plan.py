"""Single-site window optimization independent of the measured shifts.

Search schedules per exposure budget. Use the spectral window, not an
individual fitted alias or the subsequently simulated noise realizations.
"""
from select_list import *
from collections import defaultdict
import numpy as np
import sys,os,zlib
PL=P/'keck_joint'/'design'
def data():
    r=rd(PL/'windows.csv')
    assert len(r)==1555
    d=defaultdict(list)
    for j,t in enumerate(r):
        assert int(t['i'])==j and float(t['min_alt'])>=40. and float(t['max_sun'])<=-18. and float(t['min_moon'])>=25.
        if int(t['day'])<=76:d[int(t['day'])].append(j)
    return r,d
def response(arr,f):
    return np.abs(np.exp((2j*np.pi)*arr[:,None]*f).mean(axis=0))
def score(times):
    # Emphasize the band just around the sidereal day. The full
    # difference+sum band extends to 4 cycles per day at P_min=0.5 d.
    f=np.r_[np.arange(.025,4.0001,.004),np.arange(.98,1.025,.0005)]
    v=response(times,f)
    days=v[f>.978]
    alias=max(v[(f>.978)&(f<1.026)])
    tight=max(v[(f>1.979)&(f<2.026)])
    return alias,tight,max(v),np.quantile(v,.995),np.mean(v**6)
def choose(budget,mode,r,d,rng,tests=4096):
    t=np.array([float(a['bjd']) for a in r]);t-=t[0]
    alt=np.array([float(a['alt'])for a in r])
    if mode=='pair':q=budget//2
    else:q=budget
    # Pair mode uses a single approximately uniform time split within the
    # allowed window. The two blocks are separated by at least 3 h.
    days=sorted(k for k,v in d.items()if mode!='pair'or t[v[-1]]-t[v[0]]>=2.99/24.)
    bins=np.array_split(days,q)
    assert min(map(len,bins))>=1
    selections=[]
    for j in range(tests):
        ix=[]
        for p in bins:
            if mode=='regular':
                day=p[len(p)//2];ids=d[day];ix.append(ids[np.argmax(alt[ids])])
            else:
                day=rng.choice(p);ids=d[day]
                if mode=='pair':
                    u=ids[-1];able=[i for i in ids if t[u]-t[i]>=2.99/24.]
                    first=rng.choice(able);ix.extend([first,rng.choice([i for i in ids if t[i]-t[first]>=2.99/24.])])
                else:
                    k=rng.random()
                    if k<.32:y=ids[0]
                    elif k<.64:y=ids[-1]
                    else:y=rng.choice(ids)
                    ix.append(y)
        selections.append(ix)
        if mode=='regular':break
    # Evaluate each trial's window with re-used phasors.
    candidates=np.array(selections)
    f=np.r_[np.arange(.025,4.0001,.004),np.arange(.98,1.025,.0005)]
    U=np.exp((2j*np.pi)*t[:,None]*f).astype(np.complex64)
    keep=[]
    for j in range(0,len(candidates),64):
        p=candidates[j:j+64]
        window=abs(U[p].mean(axis=1))
        m=window.max(axis=1)
        first=window[:,(f>.978)&(f<1.026)].max(axis=1)
        # Penalize a strongly aliased daily peak as well as less
        # conspicuous competitors and strongly bunched nights.
        merits=.62*m+.28*first+.10*np.mean(window**6,axis=1)**(1./6.)+.02*np.std(np.diff(t[p],axis=1),axis=1)/(76./budget)
        keep.append(merits)
    merit=np.concatenate(keep)
    return candidates[np.argmin(merit)],float(merit.min()),float(np.median(merit))
def run(budget,tests):
    r,d=data()
    out=[];diagnostics=[]
    for mode in ('regular','spread','pair'):
        seed=zlib.crc32(f'campaign_{mode}_{budget}'.encode())
        best,val,mid=choose(budget,mode,r,d,np.random.default_rng(seed),tests)
        choices={mode:(best,val,mid)}
        if mode=='spread':
            # Same calendar dates as spread, put the visits as close
            # to transit as possible instead. Isolate hour-angle effects.
            b=[]
            for i in best:
                ids=d[int(r[i]['day'])]
                b.append(max(ids,key=lambda j:float(r[j]['alt'])))
            choices['transit']=(b,np.nan,np.nan)
        for case,(seq,low,median)in choices.items():
            u=[r[j]for j in seq]
            days=sorted(set(x['day']for x in u))
            assert len(seq)==budget
            t=np.array([float(y['bjd'])for y in u])
            assert min(np.diff(t))>2.9/24.
            k=case+str(budget)
            a,b,peak,tail,p6=score(t-t[0])
            row=dict(plan=k,style=case,n=budget,nights=len(days),seed=seed,
                trials=tests if case in ('spread','pair')else 1,start=u[0]['date'],end=u[-1]['date'],span=np.ptp(t),
                minGap=min(np.diff(t)),maxGap=max(np.diff(t)),daily=a,half_day=b,peak=peak,p995=tail,p6=p6,
                min_alt=min(float(q['min_alt'])for q in u),max_sun=max(float(q['max_sun'])for q in u),
                min_moon=min(float(q['min_moon'])for q in u),bervSpan=np.ptp([float(q['berv'])for q in u]),low=low,median=median)
            diagnostics.append(row)
            out.extend([dict(plan=k,style=case,n=budget,seq=j+1,**v)for j,v in enumerate(u)])
            print(k,len(days),row['daily'],row['peak'],row['span'],flush=True)
    save(PL/f'slots_{budget}.csv',out);save(PL/f'patterns_{budget}.csv',diagnostics)
if __name__=='__main__':
    budgets=list(map(int,sys.argv[1].split(',')))
    run(budgets[int(os.getenv('SLURM_ARRAY_TASK_ID',0))],int(sys.argv[2]))
