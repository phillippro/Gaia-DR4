"""Check the changing orientation of the AL width and second moment.

For every eligible source preserve the same directions, observing times
and errors. Compare a smooth width, a fixed two-angle term and a changing
two-angle term. Allow row/field/phase response. Calibrate gains under
grouped residual signs, with a leverage adjustment. Independent sources
and test visits provide the stronger controls on a discovery screen.
"""
from pair_shape import *
from collections import defaultdict

def sample(source):
    if source=='width':
        for folder in ('widthMain','widthHost','widthSplit','hostCompare'):
            for f in sorted((WIN/folder).glob('width_*.csv')):
                g=rd(f)
                key=g[0]['key']
                a=lambda k:np.array([float(t[k])for t in g])
                y=a('width');s=np.hypot(a('err'),.025)
                u=a('u');v=a('v')
                info=dict(code=key,case=folder,method=g[0]['method'],fold=-1,star=-1,side='all')
                terms=(a('FOV'),a('row'),None)
                yield info,y,s,a('t'),np.arctan2(u,v),terms
    else:
        for folder in ('epMain','epAlt'):
            for f in sorted((WIN/folder).glob('moment_*.csv')):
                txt=defaultdict(list)
                for r in rd(f):txt[int(r['star'])].append(r)
                for j,q in sorted(txt.items()):
                    for side in (['all','low','high']if j<0 else ['all']):
                        g=[r for r in q if r[side+'_value']]
                        if len(g)<12:continue
                        a=lambda k:np.array([float(t[k])for t in g])
                        y=a(side+'_value');s=np.hypot(a(side+'_error'),.035)
                        info=dict(code=g[0]['code'],case=folder,method=g[0]['method'],fold=int(g[0]['fold']),star=j,side=side)
                        terms=(a('fov'),a('row'),a('phase'))
                        yield info,y,s,a('time'),np.radians(a('angle')),terms
def ortho(X):
    h,v,u=np.linalg.svd(X,full_matrices=False)
    return h[:,v>1.e-7*v[0]]
def statistic(q,x,y):
    h=x-q@(q.T@x)
    g=ortho(h)
    u=y-q@(q.T@y)
    v=g.T@u
    base=u@u
    return g,u,v@v,base
def nulls(Q,G,u,stat,ng,idx,rng,power):
    # HC2 wild bootstrap, one sign per time group. Enumerate if
    # possible eliminating the overall sign flip.
    lev=np.sum(Q*Q,axis=1)
    z=u/np.sqrt(np.maximum(.02,1.-lev))
    panel=np.eye(ng)[idx]*z[:,None]
    W=G.T@panel;L=Q.T@panel
    norm=np.sum(panel**2,axis=0)
    K=np.diag(norm)-L.T@L
    base=u@u
    count=1<<min(power,ng-1)
    full=ng-1<=power
    hit=hits=0
    for j in range(0,count,2048):
        n=min(count-j,2048)
        if full:
            traces=1.-2.*((np.arange(j,j+n)[:,None]>>np.arange(ng))&1)
        else:traces=(rng.integers(0,2,(n,ng),dtype=np.int8)*2-1).astype(float)
        gain=np.sum((traces@W.T)**2,1)
        energy=np.sum((traces@K)*traces,1)
        hit+=np.count_nonzero(gain>=stat-1.e-10)
        hits+=np.count_nonzero(gain*base>=energy*stat-1.e-10)
    return count,(hit+int(not full))/(count+int(not full)),(hits+int(not full))/(count+int(not full)),max(lev)
def row(info,y,s,t,ang,terms,kind,power):
    opt=kind.split('_')
    o=np.argsort(t);t=t[o];ang=ang[o];s=s[o];y=y[o]
    f,r,phase=[a[o]if a is not None else a for a in terms]
    cl=np.cos(2.*ang);sn=np.sin(2.*ang)
    tt=t/3.
    X=np.c_[np.ones_like(t),tt,tt**2]
    if 'camera'in opt:
        X=np.c_[X,f-1.5]
        for k in np.unique(r)[1:]:X=np.c_[X,(r==k).astype(float)]
        if phase is not None:X=np.c_[X,phase]
    c=np.c_[cl,sn]
    B=np.c_[c,c*tt[:,None],c*tt[:,None]**2]
    M=np.c_[X,B]
    wh=lambda A:A/s[:,None]
    E=wh(M);Y=y/s
    q=ortho(E)
    co=np.linalg.lstsq(E,Y,rcond=1.e-7)[0]
    out=dict(**info,setup=kind,n=len(y),ndesign=M.shape[1],rank=q.shape[1],gap=np.ptp(t),
             good=0,med=np.median(y),sigma=np.median(s))
    if len(t)<max(16,M.shape[1]+5)or q.shape[1]!=M.shape[1]:return out
    residual=Y-E@co
    out.update(good=1,chi=residual@residual,maxlev=max(np.sum(q*q,axis=1)))
    for tv,tag in ((-2.,'early'),(0.,'ref'),(2.,'late')):
        a,b=np.array([1.,tv/3.,(tv/3.)**2])@co[-6:].reshape(3,2)
        out[tag+'_amp']=np.hypot(a,b);out[tag+'_pa']=.5*np.degrees(np.arctan2(b,a))
        out[tag+'_C']=a;out[tag+'_S']=b
    for base,lab,j0 in [(X,'angle',0),(np.c_[X,c],'drift',2)]:
        Q=ortho(wh(base))
        g,u,val,noise=statistic(Q,wh(B[:,j0:]),Y)
        assert len(u)==len(y)and abs(val-(noise-out['chi']))<1.e-5
        out[lab]=val;out[lab+'_fraction']=val/noise
        out[lab+'_df']=g.shape[1]
        out[lab+'_rms']=np.sqrt(noise/(len(t)-Q.shape[1]))
        if power==0:continue
        for cut,stem in ((.125,'night'),(3.,'block')):
            idx=np.cumsum(np.r_[0,np.diff(t)*365.25>cut]).astype(int)
            ng=1+max(idx);out['n_'+stem]=ng
            if ng<6:continue
            k=lab+'_'+stem
            seed=zlib.crc32(f'{info}_{kind}_{k}'.encode())
            n,p,v,l=nulls(Q,g,u,val,ng,idx,np.random.default_rng(seed),power)
            out[k+'_n']=n;out[k]=p;out[k+'_unit']=v;out[k+'_lev']=l
    return out
def run(tag,source,count,power,i):
    out=[]
    for j,x in enumerate(sample(source)):
        if j%count!=i:continue
        for kind in ('trend','camera'):
            info=x[0]
            sig=(info['case'] in ('epMain','widthMain','widthHost','hostCompare')and info['side']=='all')
            out.append(row(*x,kind,power if sig else 0))
    path=WIN/tag;path.mkdir(exist_ok=True)
    save(path/f'roll_{source}_{i:02d}.csv',out,list(dict.fromkeys(k for r in out for k in r)))
    print(source,len(out),sum(t['good']for t in out))
if __name__=='__main__':
    tag,src,count,power=sys.argv[1:5]
    a=src.split(',');i,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(a))
    run(tag,a[j],int(count),int(power),i)

