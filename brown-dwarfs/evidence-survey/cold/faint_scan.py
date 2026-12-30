"""An independent period search on each faint Gaia source alone.

The DR4 spurious_signal periodogram grid and angle harmonics are
reproduced for comparison. Use the actual remaining scans, never replace
their selection by a count from the catalog. Fixed-noise Gaussian, norm
conditional and grouped wild resampling illustrate different assumptions.
"""
from limit_b import *
from collections import Counter
from scipy.special import logsumexp
from functools import lru_cache
from pathlib import Path
CAT={r['source_id']:r for r in vf.rd(HERE/'data/spurious.csv')}
def groups(t,size):
    return np.cumsum(np.r_[0,np.diff(t)>size])
def epochs(key,mode):
    rows=vf.rd(HERE/'input'/f'{key}.csv')
    rule={'core':'standard','strict':'strict','agis':'agis','fifth':'agis','median':'median',
          'late':'standard','first':'standard','plain':'standard','cluster':'standard','slope':'standard','all':'all'}
    d=sorted([r for r in rows if r['body']=='B'and r['mode']==rule[mode] and (mode!='fifth'or int(r['n'])>=5)],key=lambda r:float(r['t']))
    i=np.flatnonzero(np.diff([float(q['t'])for q in d])*86400.<120.)
    skip=set()
    for j in i:
        r,s=d[j:j+2]
        order=lambda x:(-int(x['n']),float(x['formal']),x['transit_id'])
        skip.add(int(j)+(order(r)<order(s)))
    if skip:d=[z for j,z in enumerate(d)if j not in skip]
    return d,len(skip)
def readout(d,mode,harm):
    val=lambda k:np.array([float(r[k])for r in d])
    t,u,v,pf,c,y=map(val,['t','u','v','pf','colour','y'])
    t=t*(1.-vf.LB)
    un='formal' if mode in ('agis','fifth','plain')else ('sigma' if mode=='median'else 'scaled')
    s=np.hypot(.025,val(un))
    if mode!='median':s=np.hypot(s,0.)
    J=np.c_[u,v,u*t/Y,v*t/Y,pf]
    if mode not in ('agis','fifth','plain'):
        J=np.c_[J,c]
    if mode=='slope':J=np.c_[J,u*(t/Y)**2,v*(t/Y)**2]
    direction=np.arctan2(u,v)
    for k in range(3,harm+1,2):
        J=np.c_[J,np.sin(k*direction),np.cos(k*direction)]
    M=np.linalg.lstsq(J,y,rcond=None)[0];y=y-J@M
    assert len(y)>J.shape[1]+5 and np.all(np.diff(t)>0.)
    return t,u,v,y,s,J,M
def projector(J,y,s,j):
    w=1./np.hypot(s,j);V=J*w[:,None]
    Q,R=np.linalg.qr(V,mode='complete')
    p=J.shape[1];X=Q[:,p:].T
    d=X*w
    ll=-.5*np.sum((d@y)**2)+np.log(w).sum()-np.log(abs(np.diag(R[:p]))).sum()-.5*len(X)*np.log(T)
    return ll,d,X
def jitter(J,y,s,ml=False):
    def objective(a):
        l,q,_=projector(J,y,s,a)
        if not ml:return -l
        return .5*np.sum((q@y)**2)+.5*np.log(s*s+a*a).sum()
    z=minimize_scalar(objective,bounds=(0.,35.),method='bounded',options={'xatol':.0000005})
    return 0. if objective(0.)<=z.fun else z.x
def geometry(d,mode,harm,fixed=None):
    t,u,v,y,s,J,b=readout(d,mode,harm)
    # For the Gaia-like alternatives use an ML dispersion from the 5p
    # model, then hold it fixed while adding K35, as in the catalog.
    if fixed is not None:j=fixed
    elif mode in ('agis','fifth','plain'):j=jitter(J[:,:5],y+J@b,s,True)
    else:j=jitter(J,y,s)
    l,Z,X=projector(J,y,s,j)
    return t,u,v,y,s,J,j,l,Z,X
def freqset():
    return 2.e-5+2.5e-5*np.arange(4000)
def orth(H):
    # QR rather than normal equations close to the longest periods
    # and the one-year parallax singularity.
    u,v=np.linalg.qr(H)
    return u
def trial(t,u,v,Z,y,F):
    ds=[]
    for i in range(0,len(F),192):
        G=Z@plane(F[i:i+192],t,u,v)
        ds.append(orth(G).transpose(0,2,1))
    M=np.concatenate(ds)
    err=abs(M@M.transpose(0,2,1)-np.eye(4)).max()
    assert err<1.e-7
    chi=((M@(Z@y))**2).sum(1)
    return M,chi
def optimize(t,u,v,Z,y,F,chi,lo,hi):
    take=np.flatnonzero((F>=1./hi-1.e-10)&(F<=1./lo+1.e-10))
    assert len(take)
    i=take[np.argmax(chi[take])]
    df=F[1]-F[0]
    if i==take[0]or i==take[-1]:f=F[i]
    else:
        z0,z1,z2=chi[i-1:i+2]
        f=F[i]+df*.5*(z0-z2)/(z2-2.*z1+z0)
        assert abs(f-F[i])<df
    def change(nu):
        H=Z@plane(np.array([nu]),t,u,v)[0]
        V=orth(H);return np.linalg.norm(V.T@(Z@y))**2
    sol=minimize_scalar(lambda v:-change(v),bounds=(max(F[i]-df,1./hi),min(F[i]+df,1./lo)),method='bounded',
                      options={'xatol':2.e-13})
    nu=sol.x if -sol.fun>=chi[i]else F[i]
    U=Z@plane(np.array([nu]),t,u,v)[0];b=U.T@(Z@y)
    a=np.linalg.lstsq(U,Z@y,rcond=None)[0]
    gain=a@b;axis=spectral(a)
    assert abs(gain-change(nu))<2.e-6
    return dict(lo=lo,hi=hi,nfreq=len(take),grid=F[i],grid_peak=chi[i],quadratic=f,period=1./nu,peak=gain,axis=axis),take
def maxima(M,H,S):
    a=np.ascontiguousarray(M.reshape(-1,M.shape[-1]).T,dtype='float32')
    v=[]
    for i in range(0,len(H),144):
        z=(H[i:i+144].astype('float32')@a).reshape(-1,len(M),4)
        w=np.sum(z*z,2)
        v.append(np.stack([w[:,sel[0]:sel[-1]+1].max(axis=1)for sel in S]))
    return np.concatenate(v,axis=1)
def run(key,mode,harm,rep,n,folder):
    d,drop=epochs(key,mode)
    sid=systems[key]['b_id']
    s0=CAT[sid]
    assert all(r['source_id']==sid for r in d)
    seed=vf.nums('free_B_astro_'+folder+key+mode+str(harm)+'_'+str(rep))
    rg=np.random.default_rng(seed)
    t,u,v,y,s,J,j,l,Z,X=geometry(d,mode,harm)
    F=freqset();V,chi=trial(t,u,v,Z,y,F)
    g=groups(t,1.);n0=1<<n
    info=dict(key=key,mode=mode,harm=harm,rep=rep,seed=seed,n=len(t),drop=drop,rank=len(Z),days=int(max(g))+1,
              N=n0,span=np.ptp(t),s=np.median(s),jitter=j,noise=np.sum((Z@y)**2)/len(Z),catalog_n=s0['astro_n_obs'])
    for col in ('astro_circ_freq','astro_circ_freq_fap','astro_circ_scanangle_freq_offset','astro_circ_scanangle_freq_fap'):
        info[col]=s0[col]
    free=info['astro_circ_freq'];delt=info['astro_circ_scanangle_freq_offset']
    if free and (not harm or delt):
        fref=float(free)+(float(delt)if harm else 0.)
        val=info['astro_circ_scanangle_freq_fap'if harm else 'astro_circ_freq_fap']
        info.update(catalog_p=1./fref,catalog_tail=10.**float(val))
    rows=[];bands=[];sims={}
    for lo,hi in [(10.,50000.),(10.,300.)]:
        point,idx=optimize(t,u,v,Z,y,F,chi,lo,hi)
        bands.append(idx);p=dict(**info,**point)
        if 'catalog_p' in p:p['offset']=(1./p['period']-1./p['catalog_p'])*np.ptp(t)
        rows.append(p)
    # Unit-norm conditioning removes an uncertain common scale.
    gauss=rg.normal(size=(n0,len(Z)))
    # Sign flips preserve the measured residuals within each observing
    # cluster. Correct for the marginal post-fit leverage of each datum.
    raw=(Z@y)@X/np.sqrt((X**2).sum(0))
    wild=(raw*rg.choice([-1.,1.],size=(n0,max(g)+1))[:,g])@X.T
    W=np.vstack([gauss,wild]);values=maxima(V,W,bands)
    reduced=np.sum(W*W,1)/len(Z)
    for k,row in enumerate(rows):
        a=values[k,:n0];b=a/reduced[:n0];c=values[k,n0:];h=c/np.maximum(reduced[n0:],1.e-10)
        for label,q,obs in [('fixed',a,row['grid_peak']),('unit',b,row['grid_peak']/row['noise']),
                            ('wild',c,row['grid_peak']),('wild_unit',h,row['grid_peak']/row['noise'])]:
            row[label]=int(np.sum(q>=obs))
            row[label+'_01']=np.quantile(q,.99)
        print(key,mode,harm,j,row['period'],row.get('catalog_p'),row['axis'],row['unit'],n0,flush=True)
    dst=vf.OUT/folder;dst.mkdir(exist_ok=True,parents=True)
    vf.save(dst/(key+'_'+mode+'_'+str(harm)+'_'+str(rep)+'.csv'),rows)
if __name__=='__main__':
    dir0,keys,cases,reps,b=sys.argv[1:6]
    k=keys.split(',');m=cases.split(',')
    a=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    r,j=divmod(a,len(k)*len(m));i,l=divmod(j,len(m));mode,z=m[l].split('/')
    assert r<int(reps)
    run(k[i],mode,int(z),r,int(b),dir0)
