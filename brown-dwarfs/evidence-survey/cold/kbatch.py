"""CO-window robustness, recovery and shape tests on compact working arrays."""
import os
os.environ['BD_COMPACT']='1'
from ksolve import *
import time
methods='main cool same dry loose clip aperture left right constant equal free fixed slow fast rotate3 rotate7 rotate10 rotate12 rotate15 rotate18 rotate22 rotate27 rotate33 rotate40 rotate50'.split()
def sources(target):
    occ=[]
    for nm in (['co_pair','co_sept'] if target=='science' else ['co_control']):
        with np.load(N/(nm+'.npz'))as f:
            x=f['data']
            for i,v in zip(f['keys'],x):
                assert sample(int(i));occ.append((int(i),v.astype(float)))
    if target=='science':assert len(occ)==49
    return occ
def one(i,raw,sl,st,j,r,sim=None):
    t,v,c=tempstar(name(i))
    if r=='cool':t=1800 if t<3000 else 3500
    if r=='same':t=2200
    if r=='slow':v=4. if t>3000 else 9.
    if r=='fast':v=12. if t>3000 else 25.
    if r.startswith('rotate'):v=float(r[6:])
    f,w,alt=raw[:,j-6,:]
    b=basis(i,j,sl,st,alt if r=='aperture'else f,w,c,t,r)
    if b is None:return
    simarg=None
    if sim:
        v0,t0,vr,rand=sim
        simarg=(v0,t0,vr,rand.standard_normal(b['n']))
    return single(b,v,r,simarg)
def combine(z):
    if not z:return
    vals=np.array([[a['rv'],a['err'],a['quality']]for a in z])
    good=vals[:,2]>=2.5
    if good.sum()<1:return
    y=vals[good,0];w=1./(vals[good,1]**2+.25**2)
    return np.dot(w,y)/w.sum(),1./np.sqrt(w.sum()),int(good.sum())
def simrun(pool,sl,st,seed,n,what,rep):
    rng=np.random.default_rng(seed)
    rows=[]
    # Keep the exact exposure sequence, velocity errors, spectral distortion and
    # wavelength sampling. Vary the true broadening as well as injected motion.
    vals={'zero':(0.,15.,15.,2200),'broad':(0.,12.,24.,1800),'shift':(-5.5,12.,21.,1900),'clear':(-5.5,15.,15.,2200)}
    dv,s0,s1,temp=vals[what]
    for draw in range(n):
        epoch=defaultdict(list)
        for i,data in pool:
            if name(i) not in ['w12A','w12B']:continue
            label=name(i);m=setting(i)[0]
            T,v,c=tempstar(label);T0=3500 if T==3300 else temp
            if label=='w12B':
                if m=='M':c+=dv
                v=s1 if m=='M'else s0
            z=[a for a in (one(i,data,sl,st,j,'main',(c,T0,v,rng))for j in [6,7,8])if a is not None]
            mid=combine(z)
            if mid is None:continue
            epoch[label,m].append(mid)
        stats=dict(injection=what,dv=dv,rot0=s0,rot1=s1,teff=temp,draw=draw,seed=seed,rep=rep)
        for label in ('w12A','w12B'):
            for m in ('N','M'):
                j=epoch[label,m];assert len(j)>0
                x,err,k=np.array(j).T
                w=1./(err**2+.15**2);a=np.dot(w,x)/w.sum()
                suf=label[-1]+m
                stats.update({'RV'+suf:a,'S'+suf:1./np.sqrt(w.sum()),'N'+suf:len(j)})
            stats['d'+label[-1]]=stats['RV'+label[-1]+'M']-stats['RV'+label[-1]+'N']
        stats['measured']=stats['dB']-stats['dA']
        print(draw,what,dv,stats['measured'],flush=True)
        rows.append(stats)
    return rows
def main():
    idx=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    task,target=sys.argv[1:3]
    before=time.time()
    pref='com_'if target=='teststar'else ''
    sl,st=calibration(pref)
    data=sources(target)
    RES.mkdir(exist_ok=True)
    if task in ('recover','pilot'):
        opts=['zero','broad','clear','shift']
        r,j=divmod(idx,len(opts));tag=opts[j]
        rows=simrun(data,sl,st,271182+idx,int(sys.argv[3]),tag,r)
        save(RES/f'{task}_{tag}_{r}.csv',rows)
        print('sim',len(rows),time.time()-before)
        return
    if task=='compare':
        ref0={(int(g['i']),int(g['j'])):g for g in rd(RES/'base.csv')}
    op='main' if task=='compare'else methods[idx]
    rows=[];diff=[]
    for i,datum in data:
        z=[]
        for j in [6,7,8]:
            a=one(i,datum,sl,st,j,op)
            if a is None:
                if task=='compare':assert (i,j)not in ref0
                continue
            if task=='compare':
                b=ref0[i,j]
                diff.append(max(abs(float(b[k])-a[k])for k in ('rv','err','quality','rms','d0','d1','d2')))
            rows.append(a)
            z.append(a)
        print(i,op,len(z),combine(z),max(diff)if diff else '-',flush=True)
    print(op,len(rows),'seconds',time.time()-before)
    if task=='compare':
        print('max',max(diff),'p95',np.percentile(diff,95))
        assert max(diff)<.02
    save(RES/f'{target}_{task}_{op}.csv',rows)
if __name__=='__main__':main()
