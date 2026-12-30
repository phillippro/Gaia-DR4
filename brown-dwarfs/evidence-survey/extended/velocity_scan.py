"""Independent stellar radial-velocity diagnostics for three pairs.
This dense circular period scan is an activity and sampling check, not
the physical joint model. Calibrate best-period statistics over 10-300 d
at the observed times. Keep common Keck extractions mutually exclusive.
"""
from pathlib import Path
import sys,os,math,csv,zlib
from scipy import optimize
from scipy.linalg import null_space
import numpy as np
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'paired'))
from likelihood import T,Y,read,write
F=D/'rvscan_v2'
table=read(D/'input'/'optical.csv')
pairs=read(D/'ancillary/hires_matches.csv')
bands={'g239':[(120.4,122.8),(29.84,30.34),(40.25,40.95),(235.,247.)],
       'hd107692':[(10.855,10.94),(53.7,55.1),(142.,145.)],
       'hd37216':[(45.,47.),(39.,40.3),(19.7,20.3),(264.,282.)]}
cases={'g239':['HIRES','CLS','HIRES-common','CLS-common','HIRES-quadratic','CLS-quadratic',
               'HIRES-activity','HIRES-S','HIRES-H','delta','SOPHIE','SOPHIE-all','HIRES-soph','CLS-soph','HIRES-modern','HIRES-modern-activity','HIRES-year','HIRES-equal'],
       'hd107692':['AAT','AAT-quadratic','AAT-year','AAT-equal','AAT-raw'],
       'hd37216':['HIRES','HIRES-equal','HIRES-activity','HIRES-quadratic','HIRES-S']}
cases=[(k,q) for k,l in cases.items() for q in l]+[('g239',q) for q in [
    'delta-raw','delta-quadratic','delta-uncorrected','delta-modern','delta-season',
    'HIRES-uncorrected','HIRES-uncorrected-common','HIRES-NZP','CLS-modern',
    'HIRES-season','CLS-season','SOPHIE-late','HIRES-soph-late','HIRES-quadS','HIRES-early']]
def series(key,law):
    origin,*options=law.split('-')
    cols=[];rows=[]
    for x in table:
        if x['key']!=key:continue
        site=x['site']
        if 'modern' in options and site!='K2':continue
        if origin=='delta':
            if x['origin']!='HIRES' or x['common']!='1':continue
            a,=[v for v in pairs if v['i']==x['obs'] and v['paired']=='1']
            value=float(a['delta_ms'])
            if 'uncorrected' in options:value=float(x['uncorrected'])-float(a['cls_rv'])
        else:
            if x['origin']!=origin and not('soph' in options and x['origin']=='SOPHIE'):continue
            if 'common' in options and x['common']!='1':continue
            if x['obs']=='1345530' and 'all' not in options:continue
            value=float(x['v'])
            if origin=='HIRES' and 'uncorrected' in options:
                value=float(x['uncorrected'])
                x=dict(x,s=float(x['uncerr']))
            if 'NZP' in options:value=float(x['corr'])
            if 'S' in options or 'H' in options:
                value=float(x['index'] if 'S' in options else x['ha'] or -1.)
                if value<=0.:continue
        if 'late' in options and x['origin']=='SOPHIE':x=dict(x,t=float(x['t'])+.5)
        if 'early' in options and site!='K1':continue
        if site not in cols:cols.append(site)
        rows.append([float(x['t']),value,float(x['s']),cols.index(site),float(x['index'] or -1.),float(x['ha'] or -1.)])
    z=np.array(rows)
    # Fit an offset per instrument including the two activity indices.
    # Nightly averaging follows the physical model.
    d=[];N=[]
    for i in range(len(cols)):
        sel=z[:,3]==i
        for night in np.unique(np.floor(z[sel,0])):
            v=z[sel&(np.floor(z[:,0])==night)]
            w=v[:,2]**-2
            y=np.average(v,weights=w,axis=0)
            y[2]=1./np.sqrt(w.sum())
            for j in (4,5):
                ok=v[:,j]>0.
                y[j]=np.average(v[ok,j],weights=w[ok]) if np.any(ok) else np.nan
            d.append(y);N.append(len(v))
    t,y,e,c,s,h=np.array(d).T;c=np.rint(c).astype(int)
    assert len(t)>7
    p=np.eye(len(cols))[c]
    for j in range(len(cols)):
        sel=c==j;y[sel]-=np.median(y[sel])
        for q in (s,h):
            v=sel&np.isfinite(q)
            if sum(v)>1:q[v]-=q[v].mean()
            else:q[v]=0.
    V=np.nan_to_num(np.c_[s,h])
    Y0=(t-2455300.)/Y
    equal='equal' in options or 'S' in options or 'H' in options or origin=='delta' or 'NZP' in options
    if 'raw' not in options:p=np.c_[p,Y0]
    if 'quadratic' in options or 'quadS' in options:p=np.c_[p,Y0**2]
    if 'season' in options:
        p=np.column_stack([p]+[v for l in [1,2,3] for v in (np.cos(l*T*Y0),np.sin(l*T*Y0))])
    if 'year' in options:p=np.c_[p,np.sin(T*Y0),np.cos(T*Y0)]
    if 'activity' in options or 'quadS' in options:p=np.c_[p,V[:,np.ptp(V,axis=0)>1.e-5]]
    assert np.linalg.matrix_rank(p)==p.shape[1] and len(t)>=p.shape[1]+5
    return t,y,e,c,p,cols,equal
def weights(y,e,c,p,equal,cols):
    # Optimize the restricted null likelihood of independent jitters.
    if equal:return np.ones_like(e),np.zeros(c.max()+1)
    groups=np.arange(c.max()+1)
    # Pool the small pre-upgrade SOPHIE subsets under one jitter if any.
    few=[k for k in groups if np.sum(c==k)<5]
    for k in few:
        same=[i for i,x in enumerate(cols) if x[0]==cols[k][0]]
        groups[k]=max(same,key=lambda i:int(np.sum(c==i)))
    used,ids=np.unique(groups[c],return_inverse=True)
    def objective(logj):
        w=1./np.hypot(e,np.exp(logj[ids]))
        m=p*w[:,None];a=np.linalg.lstsq(m,y*w,rcond=None)[0]
        return .5*np.sum(((p@a-y)*w)**2)-np.log(w).sum()+.5*np.linalg.slogdet(m.T@m)[1]
    opts=[optimize.minimize(objective,np.full(len(used),np.log(s)),method='L-BFGS-B',bounds=[(-4.,6.)]*len(used))
             for s in [1.,5.,20.]]
    f=min(opts,key=lambda q:q.fun)
    js=np.exp(f.x[np.searchsorted(used,groups)])
    return 1./np.hypot(e,js[c]),js
def circular(t,H,f):
    x=T*f[:,None]*(t[None,:]-2455300.)
    B=np.stack((np.cos(x)@H.T,np.sin(x)@H.T),axis=1)
    E=np.linalg.cholesky(B@B.transpose(0,2,1))
    Q=np.linalg.solve(E,B)
    assert np.max(abs(Q@Q.transpose(0,2,1)-np.eye(2)))<1.e-7
    return Q
def score(Q,d):
    z=Q.reshape(-1,Q.shape[2])@d.T
    return (z[::2]**2+z[1::2]**2)/(d*d).sum(-1)
def single(t,y,w,p,f):
    b=T*(t-2455300.)*f
    m=np.c_[p,np.cos(b),np.sin(b)]
    def ls(a):
        r=np.linalg.lstsq(a*w[:,None],y*w,rcond=None)[0]
        return r,((y-a@r)*w)@((y-a@r)*w)
    q=ls(p)[1];z,r=ls(m)
    assert np.max(abs(m[:,-2:]@z[-2:]-np.hypot(*z[-2:])*np.cos(b-np.arctan2(z[-1],z[-2]))))<1.e-7
    return dict(frac=1-r/q,K=np.hypot(*z[-2:]),phase=np.arctan2(z[-1],z[-2])/T,gain=q-r)
def run(key,law,n):
    t,y,e,c,p,cols,eq=series(key,law)
    w,j=weights(y,e,c,p,eq,cols)
    H=null_space((p*w[:,None]).T).T*w
    d=H@y
    seed=zlib.crc32((key+'_'+law).encode())%2**32
    rng=np.random.default_rng(seed)
    nf=math.ceil(11*np.ptp(t)*(.1-1./300.))+1
    f=np.linspace(1./300.,.1,nf)
    # Add exact annual harmonics to the grid before simulating.
    f=np.unique(np.r_[f,np.arange(2.,37.)/Y])
    # These exact columns have already been fitted under the seasonal
    # nuisance model. Remove only the rank-deficient grid points.
    if 'season' in law.split('-'):
        for l in (2.,3.):f=f[np.abs(f-l/Y)>1.e-11]
    assert len(f)>100
    Q=circular(t,H,f)
    v=score(Q,d);x=int(v.argmax())
    yres=H.T@d/w**2
    assert abs(np.sum((yres*w)**2)-d@d)<1.e-6
    assert abs(single(t,y,w,p,f[x])['frac']-v[x])<1.e-7
    season=np.floor((t-2451545.)/Y).astype(int)
    binn=np.floor((t-t.min())/30.).astype(int)
    groups,ii=np.unique(binn,return_inverse=True)
    trials=[]
    for k in range(0,n,96):
        z=min(96,n-k)
        dg=rng.normal(size=(z,len(d)))
        signs=2*rng.integers(0,2,size=(z,len(groups)))-1
        eb=(signs[:,ii]*yres)@H.T
        trials.append(score(Q,np.r_[dg,eb]).max(0).reshape(2,z))
    tail=np.concatenate(trials,axis=1)
    base=dict(key=key,case=law,seed=seed,epochs=len(t),columns=p.shape[1],groups=len(groups),span=np.ptp(t),nf=len(f),trials=n,
        eps=1/(n+1),chi=d@d,ndof=len(d),jitter=' '.join('%s=%.6g'%(k,s)for k,s in zip(cols,j)))
    phase=np.exp(1j*T*(t-2455300.)/Y)
    for l in (1,2,3,9,12):base['year'+str(l)]=abs(np.average(phase**l,weights=w*w))
    picks=[];drops=[]
    for name,lo,hi in [('best',10.,300.)]+[('b'+str(i),*p0)for i,p0 in enumerate(bands[key])]:
        ix=np.flatnonzero((f>=1./hi)&(f<=1./lo))
        if not len(ix):continue
        k=ix[v[ix].argmax()]
        pt=1./f[k]
        u=single(t,y,w,p,f[k])
        assert abs(u['frac']-v[k])<1.e-7,(law,k,pt,u['frac'],v[k])
        point=dict(**base,band=name,p0=lo,p1=hi,P=pt,grid_rank=1+int(np.sum(v>v[k])),
          **u,window=abs(np.average(np.exp(1j*T*(t-2455300.)/pt),weights=w*w)))
        for i,s in enumerate(['normal','sign30']):
            point[s]=(1.+np.sum(tail[i]>=v[k]))/(1.+n)
            point[s+'_99']=np.quantile(tail[i],.99)
        picks.append(point)
        for nm,group in [('night',np.arange(len(t))),('year',season),('site',c)]:
            for g in np.unique(group):
                ok=group!=g
                if np.sum(ok)<p.shape[1]+4:continue
                a=p[ok];a=a[:,np.any(a!=0,axis=0)]
                if np.linalg.matrix_rank(a)!=a.shape[1]:continue
                r=single(t[ok],y[ok],w[ok],a,f[k])
                drops.append(dict(key=key,case=law,band=name,P=pt,mode=nm,dropped=cols[g] if nm=='site' else g,
                     day=t[~ok].mean(),n=int((~ok).sum()),**r))
    return picks,drops
if __name__=='__main__':
    F.mkdir(exist_ok=True)
    if sys.argv[1]=='check':
        for i,k in enumerate(cases):
            a,b=run(*k,3);print(k,len(b),a[0]['P'],a[0]['K'],flush=True)
    else:
        ix=int(os.getenv('SLURM_ARRAY_TASK_ID','0'));k=cases[ix];a,b=run(*k,int(sys.argv[1]))
        for f,r in [('peak',a),('drop',b)]:write(F/(f+'_'+str(ix)+'.csv'),r)
        print(k,len(b),a[0]['P'],a[0]['K'],flush=True)
