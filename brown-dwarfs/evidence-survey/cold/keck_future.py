"""Test LP 312-49 campaign power with genuine three-body velocities.

Start at the first measured Keck visit using the same convention as
keck_three. Use exact finite-exposure differences at the proposed dates.
Run the Keplerian control on the identical orbit draws and noise.
"""
from keck_three import *
from keck_revisit import PL,Search,decision,RV,calendar,Model as KeckModel
from klike import tcb
PLANS=('spread','pair','transit')
SIZES=(12,16,20,24)
FUTURE=PL/'physical'
FRAW=PICK.parent/'truevel'
def dates():
    ids=sorted({int(r['i'])for k in SIZES for r in vl.read(PL/f'slots_{k}.csv')if r['style']in PLANS})
    rows=vl.read(PL/'windows.csv')
    dt=np.full(len(ids),90./1440./(1.-LB))
    t=tcb(np.array([float(rows[i]['bjd'])for i in ids]))
    endpoints=np.c_[t-dt/2.,t+dt/2.].ravel()
    return np.array(ids),dt,t,endpoints
def calculate(tag,law,r,n):
    start=time.time()
    ids,dt,t,all_times=dates()
    site=1
    model=Model(site)
    t0=model.t0
    x=np.arange(n*r,n*(r+1))
    with np.load(PICK/f'final_planet_{law}.npz')as z:
        values={k:z[k][x]for k in ('m1','m2','fraction','Bmass','B','L','sign','bK','BP','row','rep')}
    N=len(t);n=len(x)
    velocity=np.empty((n,N));lt=np.empty_like(velocity);baseline=np.empty_like(velocity)
    old=values['sign'][:,None]*(values['fraction']-values['bK'])[:,None]*RV(t,values['L'],'B')+(1.-values['bK'])[:,None]*RV(t,values['B'],'B')
    rows=[]
    for i in range(n):
        p={k:v[i]for k,v in values.items()}
        state,info=integrate(p,site,t0,all_times,1.e-8)
        assert info['status']=='ok',info
        ref=jacobi(p,site,[t0])[1][0,:2,2]
        vr=rv_diff(state,dt,p['bK'])
        vr2=rv_diff(state,dt,p['bK'],ref)
        velocity[i]=vr;lt[i]=vr2
        z=vr-old[i];dr=z-z.mean()
        baseline[i]=z
        rows.append(dict(tag=tag,law=law,block=r,i=x[i],parent=p['rep'],row=p['row'],P=p['BP'],n=N,
                 amp=max(abs(z)),rms=np.sqrt(np.mean(dr**2)),ret=max(abs(vr-vr2)),**info))
    stem=f'{tag}_{law}_{r}'
    FUTURE.mkdir(exist_ok=True);FRAW.mkdir(exist_ok=True)
    np.savez_compressed(FRAW/f'{stem}.npz',velocity=velocity,retarded=lt,kepler=old,p=values['BP'],ids=ids,ix=x)
    write(FUTURE/f'dynamics_{stem}.csv',rows)
    print(stem,'dates',N,'seconds',time.time()-start,'rms',np.median(np.std(baseline,axis=1)),flush=True)
def compare(tag,law,blocks,nrep,n,style,noise):
    v=[]
    for r in range(blocks):
        with np.load(FRAW/f'{tag}_{law}_{r}.npz')as z:
            v.append({k:z[k]for k in z.files if k!='ids'})
            if r==0:ids=z['ids']
            else:assert np.array_equal(z['ids'],ids)
    v={k:np.concatenate([u[k]for u in v],axis=0)for k in v[0]}
    assert np.array_equal(v['ix'],np.arange(len(v['ix'])))
    t,k=calendar(style,n)
    s=Search(t,k,noise)
    plan=style+str(n)
    index={j:i for i,j in enumerate(ids)}
    cols=[index[int(z['i'])]for z in vl.read(PL/f'slots_{n}.csv')if z['style']==style]
    assert max(abs(t-dates()[2][cols]))<1.e-7
    model=KeckModel(t,k,len(v['ix']),0)
    rng=np.random.default_rng(nam(f'future_{plan}_{law}_{noise}'))
    x,p,_,_=model.signal('planet',law,rng)
    assert np.max(abs(v['kepler'][:,cols]-x[:,n:]))<1.e-6
    path='rvMain'if noise=='main'else 'rvNoise'
    files=sorted((PL/'trials').glob(f'{path}_{plan}_{noise}_*.csv'))
    assert len(files)==(4 if noise=='main'else 3)
    valid=[r for f in files for r in vl.read(f)if r['signal']=='validation']
    g={}
    for code in ('fixed','free'):
        g[code]=np.median([float(z['threshold'])for z in valid if z['method']==code])
    out=[]
    for i in range(nrep):
        E=rng.normal(size=x.shape)@s.L.T
        ref={}
        for label in ('kepler','velocity','retarded'):
            signal=x.copy();signal[:,n:]=v[label][:,cols]
            z=s.scan(signal+E)
            for method,d in z.items():
                y=decision(d,g[method],p,s.D)
                if label=='kepler':ref[method]=y
                q=dict(tag=tag,plan=plan,n=n,nights=len(set(k)),law=law,noise=noise,trial=i,method=method,
                       truth=label,N=len(x),threshold=g[method])
                q.update({k:sum(t)for k,t in y.items()})
                a,b=ref[method]['exact'],y['exact']
                q.update(lost=(a&~b).sum(),gained=(b&~a).sum())
                assert q['exact']==int(a.sum())-q['lost']+q['gained']
                out.append(q)
    write(FUTURE/f'compare_{tag}_{plan}_{law}_{noise}.csv',out)
if __name__=='__main__':
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    op,tag,laws,a=sys.argv[1:5]
    if op=='integrate':
        x=laws.split(',');r,j=divmod(idx,len(x));calculate(tag,x[j],r,int(a))
    else:
        nrep,noises=sys.argv[5:7]
        law,n,style,noise=list(product(laws.split(','),SIZES,PLANS,noises.split(',')))[idx]
        compare(tag,law,int(a),int(nrep),n,style,noise)
