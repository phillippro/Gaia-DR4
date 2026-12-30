"""Predict brightness phases in held-out surveys on the TDB clock.

The training frequency is conditional on a chosen candidate. Its local
uncertainty is propagated with a residual block bootstrap. Normalize
the phase template before projection so a variable in a different band
can have a different amplitude. Never add the scores for overlapping
instruments, extractions or masks. Report the signed forecast, an
empirical block null for it and the maximum over channels.
"""
from ground_seasons import *
import clock_test as gaia
from ffi_archive_period import aps
from ffi_fixed import alt
from collections import defaultdict
# Instrument, star for training, target period, label.
PLAN=[('ztf','w30A',.34653693616030057,'ztf30A'),
      ('ztf','w33A',1.03027755,'ztf33A'),
      ('ztf','w33B',.545861608711826,'ztf33B'),
      ('ztf','w23B',.2027654,'r23'),
      ('ztf','w30C',.2028480,'r30'),
      ('tess','w33A',1.0302603352086,'spoc'),
      ('tess','w33A',.26681877991595415,'short33'),
      ('tess','w23A',4.695557811999959,'a23s'),
      ('tess','w23A',.32562802939196445,'a23q')]
def options():
    return [(s,t,p,l,m)for s,t,p,l in PLAN for m in
            (['field','postGaia','matched','preTESS','noTESS']if s=='ztf'else ['archive','deblended'])]
def form(t,dt,r,w,Q,channel,group='all'):
    lev=np.sum(Q**2,1)
    assert max(abs(Q.T@r))<1.e-5
    return SimpleNamespace(t=t,dt=dt,r=r,w=w,Q=Q,ch=channel,g=group,lev=lev)
def prep(a,name,group=None):
    w=np.sqrt(a.w)
    Q=np.linalg.qr(a.X*w[:,None],mode='reduced')[0]
    r=a.y*w;r-=Q@(Q.T@r)
    return form(a.t,a.dt,r,w,Q,name,str(a.s)if group is None else group)
def scene(key,loc):
    h=alt(key,loc,'main') if loc=='D'else series(key,'full',loc,'main',False)
    return [prep(a,'FFI_'+loc)for a in h.blocks]
def aperture(key,code):
    return [prep(a,code)for a in aps(key,code,'cal').blocks]
def gs(key,site,band,mode):
    with np.load(U/'pack/gaia.npz')as z:k=z[key+site+'_'+band]
    ok=np.isfinite(k[:,:3]).all(1)
    if mode!='all':ok&=np.isfinite(k[:,3])
    t,y,e,h=k[ok].T
    base=np.median(y);y=y/base-1.;e=e/base
    X=gaia.basis(t,h,mode,key)
    r,w,Q,scatter,n=gaia.clean(t,y,e,X)
    return form(t,np.zeros(len(t)),r,w,Q,'Gaia_'+site+'_'+band+'_'+mode)
def data(s,star,p,l,m):
    key=star[:3];site=star[3]
    test=[]
    for loc,band,mode in product('AB',['g','rp','bp'],['angle','all','season']):
        test.append(gs(key,loc,band,mode))
    if s=='ztf':
        g=sample(star,m if m=='matched'else 'field')
        tr=[]
        for a in g:
            if m in ('field','matched'):b=a
            else:
                if m=='postGaia':keep=a.t>1860.
                if m=='preTESS':keep=a.t<1720.
                if m=='noTESS':keep=window(a.t,key)[1]>7.
                if sum(keep)<30:continue
                b=make(a,keep,sum(keep)<60)
            if b is not None:tr.append(prep(b,'ZTF_'+site))
        for loc in 'ABCD':test.extend(scene(key,loc))
        for code in (['QLP']if key=='w30'else ['QLP','SPOC']):test.extend(aperture(key,code))
        # Explicitly refit field modes in the disjoint ZTF test sample.
        if m not in ('matched','field'):
            for a in g:
                if m=='postGaia':keep=a.t<=1860.
                if m=='preTESS':keep=a.t>=1720.
                if m=='noTESS':keep=window(a.t,key)[1]<=7.
                if sum(keep)<25:continue
                b=make(a,keep,sum(keep)<80)
                if b is not None:test.append(prep(b,'ZTF_'+site))
    else:
        tr=scene(key,site) if m=='deblended'else aperture(key,'QLP'if l in ('short33','a23q')else 'SPOC')
        for loc in 'ABC':
            test.extend(prep(a,'ZTF_'+loc)for a in sample(key+loc,'field'))
    return tr,test
def wave(v,f):
    t=v.t[:,None]-2500.
    p=TWO*t*f
    h=v.w[:,None]*np.sinc(v.dt[:,None]*f)
    Z=np.stack([h*np.cos(p),h*np.sin(p)],-1).reshape(len(t),-1)
    Z-=v.Q@(v.Q.T@Z)
    return Z
def weight(t,days):
    return np.floor((t+73.185)/days).astype(int)
def local(tr,p):
    t=np.concatenate([a.t for a in tr]);r=np.concatenate([a.r for a in tr])
    def trial(x):
        z=np.vstack([wave(a,np.array([x]))for a in tr])
        y=z.T@r;H=z.T@z;b=np.linalg.solve(H,y)
        return y@b,b,z
    width=1./np.ptp(t);f=1./p
    # Do not fit cycles outside the candidate neighbourhood.
    grid=np.linspace(-1.5,1.5,85)
    scores=np.array([trial(f+u*width)[0]for u in grid])
    j=np.argmax(scores)
    lo=grid[max(0,j-1)];hi=grid[min(len(grid)-1,j+1)]
    opt=minimize_scalar(lambda u:-trial(f+u*width)[0],bounds=(lo,hi),method='bounded',options=dict(xatol=1.e-10))
    fbest=f+opt.x*width
    chi,b0,z=trial(f)
    top,b,Z=trial(fbest)
    assert top>chi-1.e-5
    return SimpleNamespace(t=t,r=r,f=f,fbest=fbest,Z=Z,b=b,b0=b0,peak=top,power=chi,delta=opt.x,width=width)
def boot(q,tr,days,sd,N):
    # Fit a local grid relative to the best training predictor. Use a
    # common residual multiplier across all bands and sites at a date.
    freq=q.fbest+q.width*np.linspace(-1.5,1.5,361)
    M=np.vstack([wave(a,freq)for a in tr]).T.reshape(len(freq),2,-1)
    H=M@M.transpose(0,2,1);V=np.linalg.inv(H)
    base=q.Z@q.b;err=q.r-base
    lev=np.concatenate([a.lev for a in tr])+(q.Z@V[len(freq)//2]*q.Z).sum(1)
    err/=np.sqrt(np.maximum(.1,1.-lev))
    d=weight(q.t,days);u,ix=np.unique(d,return_inverse=True)
    rng=np.random.default_rng(sd)
    s=2*rng.integers(0,2,(len(u),N),dtype=np.int8)-1
    # Contract to observing blocks so the randomizations remain small.
    A=M.reshape(len(freq)*2,-1)
    from scipy.sparse import csr_matrix
    h=csr_matrix((err,(np.arange(len(ix)),ix)),shape=(len(ix),len(u)))
    y=(A@h)@s+(A@base)[:,None]
    z=y.reshape(len(freq),2,N)
    x=V@z
    v=(x*z).sum(1)
    ind=v.argmax(0)
    b=x[ind,:,np.arange(N)]
    b/=np.linalg.norm(b,axis=1)[:,None]
    selected,inv=np.unique(ind,return_inverse=True)
    c=np.column_stack([np.bincount(inv,weights=x)for x in b.T])/N
    check=np.max(abs(q.b-V[len(freq)//2]@M[len(freq)//2]@q.r))
    assert check<1.e-6
    dtheta=lambda v:np.arctan2(v[:,1],v[:,0])/TWO
    off=lambda t:phase(dtheta(b)-np.arctan2(q.b[1],q.b[0])/TWO-(freq[ind]-q.fbest)*(t-2500.))
    row=dict(seed=sd,n=N,days=days,blocks=len(u),max_leverage=max(lev),at_edge=np.mean((ind==0)|(ind==len(freq)-1)),
        branches=len(selected),check=check)
    for name,v in [('period',1./freq[ind]),('phase',off(2500.)),('Gaia',off(700.)),('late',off(3400.))]:
        for quant,y0 in zip(['05','16','50','84','95'],np.quantile(v,[.05,.16,.50,.84,.95])):row[name+quant]=y0
        if name!='period':row[name+'_strength']=abs(np.mean(np.exp(1j*TWO*v)))
    return freq[selected],c,row
def one(v,k,f,c):
    z=wave(v,np.asarray(f))
    X=z@np.asarray(c).ravel()
    assert X@X>0.
    H=np.sum(z.reshape(len(X),-1,2)**2,axis=(0,2))
    return SimpleNamespace(key=k,ch=v.ch,g=v.g,r=v.r,lev=v.lev,t=v.t,
             X=X,support=np.sqrt(X@X*2./np.mean(H)))
def test_group(x,g):
    x0=x[0];key=x0.key
    t=np.concatenate([a.t for a in x])
    X=np.concatenate([a.X for a in x])
    r=np.concatenate([a.r for a in x])
    lev=np.concatenate([a.lev for a in x])
    xx=X@X;xy=X@r
    # Null signs on test residuals. Each forecast, test source and
    # cadence is reprojected before forming the score.
    y=X*r/np.sqrt(np.maximum(1.-lev,.10))
    rec=dict(trial=key,channel=x0.ch,subset=g,n_obs=len(t),first=min(t),last=max(t),rank_max=max(lev),
           support=np.mean([v.support for v in x]),amp=xy/xx,formal=1./np.sqrt(xx),dot=xy,norm=xx)
    return rec,t,y
def forecasts(q,tr,test,sd,n0):
    out=[];train=[]
    for k,f,b in [('fixed',q.f,q.b0),('local',q.fbest,q.b)]:
        out.append((k,[f],b/np.linalg.norm(b)))
    for days in ([1.,7.]if tr[0].ch[:3]=='ZTF'else [.45,2.]):
        f,c,u=boot(q,tr,days,seed(str([sd,'train',days])),n0)
        k='boot'+str(days);out.append((k,f,c));train.append(dict(trial=k,**u))
    allrows=defaultdict(list)
    for k,f,b in out:
        v=defaultdict(list)
        for a in test:
            w=one(a,k,f,b)
            v[w.ch].append(w)
        for ch,z in v.items():
            instrument=ch.split('_')[0]
            if instrument in ('QLP','SPOC','FFI'):instrument='TESS'
            vals=[test_group(z,'full')]
            if len(z)>1:vals.extend(test_group([a],a.g)for a in z)
            allrows[instrument].extend(vals)
    return train,allrows
def nulls(inst,d,sd,N):
    t=np.concatenate([a[1]for a in d])
    checks=[]
    for days in ([.45,2.]if inst=='TESS'else [1.,7.]):
        unique=np.unique(weight(t,days))
        rngseed=seed(str([sd,'validation',inst,days]))
        s=np.random.default_rng(rngseed).integers(0,2,(len(unique),N),dtype=np.int8)*2-1
        z=np.zeros((len(d),len(unique)))
        for i,(r,a,x)in enumerate(d):
            j=np.searchsorted(unique,weight(a,days))
            z[i]=np.bincount(j,weights=x,minlength=len(unique))
        v=np.sqrt(np.sum(z**2,1))
        assert min(v)>0.
        u=(z/v[:,None])@s
        full=np.array([a[0]['subset']=='full'for a in d])
        mx=np.max(u[full],0);absmax=np.max(abs(u[full]),0)
        totalmax=np.max(abs(u),0)
        agree=lambda x,thr:(1.+sum(x>=thr))/(N+1.)
        for i,(r,a,x)in enumerate(d):
            b=r['dot']/v[i];err=v[i]/r['norm']
            checks.append(dict(**r,survey=inst,days=days,n=N,blocks=np.count_nonzero(z[i]),seed=rngseed,
                    z=b,block_err=err,right=agree(u[i],b),left=agree(-u[i],-b),two=agree(abs(u[i]),abs(b)),
                    family=agree(mx,b)if full[i]else '',either=agree(absmax,abs(b))if full[i]else '',
                    all_parts=agree(totalmax,abs(b))))
    return checks
def run(tag,index,n0,N):
    params=options()[index]
    s,t,p,l,m=params
    tr,te=data(*params);q=local(tr,p)
    sd=seed(str(['forecast',params]))
    train,h=forecasts(q,tr,te,sd,n0)
    checks=[row for inst,g in h.items()for row in nulls(inst,g,sd,N)]
    stamp=dict(job=index,study=s,star=t,label=l,training=m,target=p,period=1./q.fbest,
              peak=q.peak,base=q.power,cycles=q.delta,amp0=np.linalg.norm(q.b0),amplitude=np.linalg.norm(q.b),
              phase0=np.arctan2(q.b0[1],q.b0[0])/TWO,phase=np.arctan2(q.b[1],q.b[0])/TWO,
              start=min(q.t),end=max(q.t),points=len(q.t))
    path=U/tag;path.mkdir(exist_ok=True)
    for n,tbl in [('fit',train),('forecast',checks)]:
        save(path/f'{n}_{index}.csv',[dict(**stamp,**v)for v in tbl])
    print(tag,params,len(q.t),1./q.fbest,q.peak,len(checks))
if __name__=='__main__':run(sys.argv[1],int(os.getenv('SLURM_ARRAY_TASK_ID',0)),int(sys.argv[2]),int(sys.argv[3]))
