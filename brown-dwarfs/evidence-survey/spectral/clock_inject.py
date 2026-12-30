"""Instrumental response to the archived CD−35 2722 B clock.
Move the fitted photospheric component only. Keep the residuals and
masks. Separately give the lines zero-first-moment deformations at the
same dates. Compress each altered observation set from pixels again.
"""
import profile_merge as pm
from profile_segments import moments,directions
import clock_fit as cl
import numpy as np,os,sys,hashlib,time
D=cl.D
C=cl.S/'pixels'
def timebank():
    ep=pm.bg.read(D/'epochs.csv')
    t=pm.bg.col(ep,'bjd')
    M=cl.template(t);o=cl.ref1[2].copy()
    o[0,2]+=np.pi/2.
    v=cl.orb(t-cl.T0,o)[:,0]
    return t,np.c_[M,v]
components={'V':(0,318.47871344493217,0,0,0,0),
            'small':(0,100.,0,0,0,0),
            'quad':(3,318.47871344493217,0,0,0,0),
            'short':(2,94.97020744486152,0,0,0,0),
            'pair':(-1,0.,0,0,0,0),
            'odd50':(0,0.,0.,650.,5.,0),
            'odd35':(0,0.,0.,650.,3.5,0),
            'odd20':(0,0.,0.,650.,2.,0),
            'even50':(0,0.,250.,0.,5.,0),
            'mixed':(0,318.47871344493217,0.,650.,5.,0),
            'opposed':(0,318.47871344493217,0.,-650.,5.,0),
            'scomp':(2,0.,0.,300.,5.,0)}
names=['zero']+[p+k for k in components for p in ['p','n']]
def wave(tag):
    t,H=timebank();b=np.zeros((len(t),7))
    if tag=='zero':return b
    c,K,even,odd,d,_=components[tag[1:]]
    if c==-1:b[:,0]=H[:,1:3]@cl.amps[1:]
    else:
        b[:,0]=H[:,c]*K
        if d>0:
            u=pm.SCALES.index(d)
            b[:,1+2*u:3+2*u]=H[:,c,None]*[even,odd]
    if tag.startswith('n'):b*=-1.
    # Common line centroid is a nuisance. Center the injected
    # components over all retained dates in the original model.
    with np.load(cl.H/'fit_standard.npz')as f:b-=b[f['T']].mean(0)
    return b
def alter(g,alt,b):
    from spline_fit import move
    a=alt[1];ix,se,data=move(g,a,b[:,0]*.001)
    j=data[:,0].astype(int)
    if np.any(b[:,1:]):
        u=data[:,1]+a['shiftgrid']-a['v'][j]-b[ix[j],0]*.001
        z=directions(a,u,j)
        change=(z[:,1:]*b[ix[j],1:]).sum(1)*.001
        data[:,2]+=change
    return ix,se,data
def one(h,labels,trial):
    C.mkdir(exist_ok=True,parents=True)
    tic=time.time();moments()
    t=next(r for r in pm.bg.read(D/'basis_manifest.csv') if int(r['h'])==h)
    assert hashlib.sha256((pm.F/f'pixels_{h:02d}.npz').read_bytes()).hexdigest()==t['sha']
    g=pm.pixels(h,.90)
    with np.load(cl.H/f'block_{h:02d}.npz') as base:
        np.testing.assert_array_equal(base['ix'],g[0])
    alt=pm.solve(g,1.45,.013,True,training='profiles')
    out=[]
    for tag in labels:
        b=wave(tag)
        q=alter(g,alt,b)
        if tag=='zero':np.testing.assert_array_equal(q[-1],g[-1])
        meta,y=pm.solve(q,iterations=54,training='profiles')
        assert meta['max_dv']<.00015 and meta['max_sd']<2.3
        vals,row=pm.profile_block(h,q,meta,y,False,finer=alt)
        d=q[-1][:,2]-g[-1][:,2]
        row.update(tag=tag,delta_max=abs(d).max(),delta_rms=np.std(d),
             max_dv=meta['max_dv'],max_sd=meta['max_sd'],seconds=time.time()-tic)
        if tag=='zero':
            with np.load(cl.H/f'block_{h:02d}.npz') as base:
                for k in ['info','rhs','v']:np.testing.assert_allclose(vals[k],base[k],rtol=1.e-7,atol=1.e-7)
        if not trial:np.savez_compressed(C/f'pixels_{tag}_{h:02d}.npz',**vals)
        print(h,tag,row['max_dv'],row['delta_rms'],row['seconds'],flush=True)
        out.append(row)
    label=('test' if trial else 'seg')
    pm.bg.save(C/f'{label}_{labels[0]}_{h:02d}.csv',out)
def fit(tag):
    b=[]
    for h in pm.eligible():
        with np.load(C/f'pixels_{tag}_{h:02d}.npz')as t:b.append((h,dict(t)))
    T,Q,X,y,R=pm.combine_segments(b)
    t,_=timebank()
    truth=wave(tag)[T]
    u=len(Q)
    # Use precisely the same basis and prior as the empirical profile fit.
    rows=[];curves=[]
    for k,cols,sd in pm.models():
        if k not in ('standard','d20_s075','d35_s075','d50_s075'):continue
        with np.load(cl.H/f'fit_{k}.npz')as f:
            np.testing.assert_array_equal(T,f['T'])
            orig=f['v'].reshape(-1,u)@Q*1000.
            lin=f['C']@(f['mismatch']@(truth.T@Q.T).ravel())
        pick=np.concatenate([np.arange(j*u,(j+1)*u)for j in [0]+cols])
        P=X[np.ix_(pick,pick)].copy()
        if cols:P[u:,u:]+=np.eye(len(cols)*u)/sd**2
        V=pm.inverse(P);v=V@y[pick];vel=v.reshape(-1,u)@Q*1000.
        diff=vel-orig
        if tag=='zero':assert np.max(abs(diff))<.0001
        base=dict(tag=tag,extraction=k)
        cov=np.kron(np.eye(len(vel)),Q)
        O=cov.T@V@cov*1.e6
        model=lin.reshape(-1,u)@Q
        store=C/f'shift_{tag}_{k}.npz'
        np.savez_compressed(store,vel=vel,time=t[T],O=O,truth=truth,T=T)
        z=dict(**base,n=len(T),rms_K=np.std(truth[:,0]),rms_shift=np.std(diff[0]),
            rms_error=np.std(diff[0]-truth[:,0]),max_error=np.max(abs(diff[0]-truth[:,0])),
            lin_rms=np.std(diff[0]-model[0]),lin_max=abs(diff[0]-model[0]).max())
        if len(cols):z.update(odd_change=np.std(diff[2]),even_change=np.std(diff[1]),
                    odd_lin=np.std(diff[2]-model[2]),even_lin=np.std(diff[1]-model[1]))
        rows.append(z)
        for j,i in enumerate(T):
            d=dict(**base,date=i,bjd=t[i],velocity=vel[0,j],change=diff[0,j],injected=truth[j,0],lin=model[0,j])
            if len(cols):d.update(even=vel[1,j],odd=vel[2,j],delta_odd=diff[2,j],delta_even=diff[1,j])
            curves.append(d)
    pm.bg.save(C/f'check_{tag}.csv',rows);pm.bg.save(C/f'curve_{tag}.csv',curves)
def spec(path,keep):
    with np.load(path) as f:
        vel,t,O=[f[k] for k in ('vel','time','O')]
    y=abs(t[:,None]-cl.Y[:,0])
    ok={'all':np.ones(len(t),bool),'same':y.min(1)<.1,'no_low':y[:,[1,2,11,12]].min(1)>=.1}[keep]
    Q=cl.helmert(ok.sum())@np.eye(len(t))[ok]
    H=np.kron(np.eye(len(vel)),Q)
    return vel@Q.T,H@O@H.T,Q@cl.template(t)
def readout(tag,mode):
    old=cl.spec;out=[]
    def ingest(k,keep):
        return spec(C/f'shift_{tag}_{k}.npz',keep)
    cl.spec=ingest
    try:
        for k,hold in mode:
            slopes=int(k!='standard')
            for high in [0,1]:
                a=cl.one(k,hold,([12,20][high] if slopes else 0),[36,60][high])
                if tag=='zero':
                    checks=cl.load(cl.S/('compare_%02d.csv'%cl.design.index((k,hold))))
                    for r in a:
                        y,=[v for v in checks if (int(v['jitter_order']),int(v['slopes']),v['label'])==(r['jitter_order'],slopes,r['label'])]
                        assert abs(float(y['ln'])-r['ln'])<.00001
                out.extend([dict(tag=tag,**v) for v in a])
                print(k,tag,hold,r['ln'] if tag=='zero' else a[1]['ln'],flush=True)
    finally:cl.spec=old
    key=mode[0][0]+mode[0][1]
    cl.put(C/f'amplitude_{tag}_{key}.csv',out)
if __name__=='__main__':
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    mode=sys.argv[1]
    allkeys=pm.eligible();assert len(allkeys)==15
    if mode=='test':one(allkeys[i],['zero','pV','podd50','nmixed','popposed','neven50','nodd20'],True)
    if mode=='make':
        j,h=divmod(i,15);one(allkeys[h],names[j::3],False)
    if mode=='fit':fit(names[i])
    if mode=='amplitude':
        g,k=divmod(i,len(names))
        bands=[[(name,'all') for name in ('standard','d20_s075','d35_s075','d50_s075')],
              [(name,held)for name in ('standard','d50_s075')for held in ('same','no_low')]]
        readout(names[k],bands[g])
