"""Star-side discrimination conditional on the external data fit.

Inject into held-out Gaia scans at fixed external posterior. This is
sensitivity of this part of the likelihood. A consistent A orbit would
also change the external data. Full constraints come from the fits that
include all the channels. No injection is called an exomoon recovery.
"""
from held_gaia import *
import summary_power as sp
from scipy.special import ndtr
def transform(m,d,tag,J):
    mat,V,C=weights(d,J)
    if tag=='raw':return mat,C
    P=make(m,tag)[0]
    H=rc.design(d['t'],d['s'],d['c'],d['pf'],d['col'])
    W=solve_triangular(np.linalg.cholesky(P@C@P.T),P,lower=True)
    Q,R=np.linalg.qr(W@H,mode='complete')
    assert np.linalg.matrix_rank(W@H)==6
    G=Q[:,6:].T@W
    np.testing.assert_allclose(G@C@G.T,np.eye(len(G)),atol=2.e-8)
    np.testing.assert_allclose(G@H,0.,atol=2.e-8)
    # Each projected residual must be a linear combination of the
    # residuals obtained from all scans.
    np.testing.assert_allclose(G@C@mat.T@mat,G,atol=2.e-7)
    return G,C
def setup(k,d,r,N,seed):
    rng=np.random.default_rng(seed)
    g=[r,(r+1)%3,(r+2)%3]
    t=[curves(k,0,i,d,N,'external',rng)[0]for i in g]
    a=t[0]['signal'];b=np.vstack([v['signal']for v in t[1:]])
    return a,b
def calibrate(m,d,r,ref,test,tag,J,seed,N,smoke):
    mat,C=transform(m,d,tag,J)
    F=ref.mean(0);U=(ref-F)@mat.T
    L=np.linalg.cholesky(np.eye(len(mat))+U.T@U/(len(U)-1))
    Z=solve_triangular(L,mat,lower=True)
    P,Q,V=scan_grid(d,Z,smoke)
    def noise(s,t):
        rng=np.random.default_rng(s)
        return (t-F+rng.normal(size=t.shape)@np.linalg.cholesky(C).T)@Z.T
    # Reproduce the held-out statistic and calibration. Noise is shared
    # between summary types to permit paired comparisons.
    y=scan(noise(seed,test),Q).max(1)
    peak=np.sum(((d['y']-F)@Z.T@Q)**2,axis=1).max()
    cut=np.quantile(y,.99)
    # A separate draw, with replacement, from the held-out latent curves.
    rng=np.random.default_rng(seed+72087)
    held=noise(seed+102283,test[rng.integers(len(test),size=N)])
    f=scan(held,Q).max(1)>cut
    a=dict(hd=m.k,tag=tag,J=J,rep=r,n=N,n_cal=len(y),grid=len(P),rank=len(mat),
      chi_ref=np.sum(((d['y']-F)@Z.T)**2),peak=peak,cut=cut,tail=(1.+sum(y>=peak))/(len(y)+1.),
      FP=f.mean(),sd=np.sqrt(f.mean()*(1.-f.mean())/N),seed=seed)
    return (Z,P,Q,V,cut,held),a
def powers(cal,u,p,amps):
    Z,P,Q,_,cut,held=cal
    N=len(u)
    v=u@Z.T;d=np.sqrt(exact_metric(v,v))
    assert min(d)>1.e-9
    direction=v/d[:,None]
    strength=exact_metric(held,direction)
    # Compute the entire periodogram of noise plus orbit as a
    # quadratic in the amplitude, and check against an explicit scan.
    y=held.astype(np.float32)
    w=v.astype(np.float32)
    scores=np.full((len(amps),N),-np.inf)
    peaks=np.zeros_like(scores,dtype=int)
    for j in range(0,len(P),128):
        bank=Q[j:j+128];n=len(bank)
        T=np.ascontiguousarray(bank.transpose(1,0,2).reshape(len(Z),-1),dtype=np.float32)
        D=(y@T).reshape(N,n,4);E=(w@T).reshape(N,n,4)
        a=np.sum(E*E,axis=2);b=2.*np.sum(E*D,axis=2);c=np.sum(D*D,axis=2)
        for l,x in enumerate(amps):
            z=(x*a+b)*x+c
            ix=z.argmax(1);z=z[np.arange(N),ix];ok=z>scores[l]
            scores[l,ok]=z[ok];peaks[l,ok]=ix[ok]+j
    explicit=scan(held[:8]+amps[-1]*v[:8],Q)
    err=abs(explicit.max(1)-scores[-1,:8]).max()
    assert err<.02,err
    out=[]
    for x,z,h in zip(amps,scores,peaks):
        # Equal-probability classification by nearest template.
        choose0=strength<.5*x*d;chooseA=strength>=-.5*x*d
        det=z>cut
        trueP=abs(P[h]/p-1.)<=.10
        recover=trueP&det
        out.append((dict(amp=x,det=det.mean(),recover=recover.mean(),
                 period=trueP.mean(),classify=.5*(chooseA.mean()+choose0.mean()),
                 class_A=chooseA.mean(),class_B=choose0.mean(),
                 gaussian=ndtr(.5*x*d).mean(),d50=np.median(d)*x,
                 d05=np.quantile(d,.05)*x,d95=np.quantile(d,.95)*x,error=err),
                 det,recover,d))
    return out
def sky_source(k,d):
    # Use the exact same QC rows as the held-out measurement. Some
    # original survey inputs use spacecraft epochs and a looser mask.
    # The HD 206893 baseline already uses the QC file.
    src=sp.source(k)
    path=D/'inputs'
    if k!='206893':path=path/'gaia'
    with np.load(path/(k+'.npz')) as f:
        fields={a:f[a]for a in ('tg','H','pf','ma','ref','Cg')}
        N=int(f['ng'])
    assert N==len(d['s'])
    np.testing.assert_allclose(fields['tg'][:N],d['mjd'],atol=1.e-7,rtol=0.)
    np.testing.assert_allclose(fields['H'][:N,4],d['col'],atol=1.e-7)
    np.testing.assert_allclose(fields['pf'][:N],d['pf'],atol=1.e-7)
    np.testing.assert_allclose(fields['Cg'][:N,:N],np.diag(d['sig']**2+.035**2),atol=1.e-8)
    assert src.d['ref']==fields['ref']
    return sp.SimpleNamespace(k=k,d=fields,ng=N,nh=len(fields['tg'])-N,group=d['group'])
def run_one(k,r,small):
    s=time.time();d=load_catalogue(k);m=sky_source(k,d)
    T=192 if small else 4096
    N=128 if small else 4096
    seed=int.from_bytes(hashlib.sha256(f'curv31_{k}_{r}'.encode()).digest()[:4],'big')
    a,b=setup(k,d,r,T,seed)
    assert len(a)==T and len(b)==2*T
    np.testing.assert_allclose(m.d['tg'][:m.ng],d['mjd'],rtol=0.,atol=.001)
    np.testing.assert_allclose(m.d['H'][:m.ng,:2],np.c_[d['s'],d['c']],atol=2.e-6)
    U=sp.qmc.Sobol(5,scramble=True,seed=seed+507385).random_base2(int(np.log2(N)))
    periods=[277.59,500.] if small else [20.,50.,100.,169.45,277.59,365.25,500.,850.]
    amps=[50.,100.,200.] if small else [25.,50.,75.,100.,150.,200.,300.,500.]
    sigs={}
    for p in periods:
        sigs[p]=np.vstack([sp.signal(m,p,x)[:,:m.ng]for x in np.array_split(U,max(1,N//512))])
    out=[];check=[]
    for J in [.03,.08]:
        assert len(transform(m,d,'single',J)[0])==0
        raw={}
        for tag in ['raw','series']:
            c,v=calibrate(m,d,r,a,b,tag,J,seed,N,small)
            assert v['rank']>=4
            check.append(v)
            for p in periods:
                for t,det,rec,d0 in powers(c,sigs[p],p,amps):
                    key=p,t['amp']
                    if tag=='raw':raw[key]=det,rec,d0
                    other,period,top=raw[key]
                    assert np.max(d0-top)<1.e-7
                    t.update(hd=k,J=J,rep=r,period_days=p,n=N,tag=tag,rank=v['rank'],
                       paired_new=np.mean(other&~det),paired_lost=np.mean(det&~other),
                       paired_new_P=np.mean(period&~rec),paired_lost_P=np.mean(rec&~period),
                       info=np.median((d0/top)**2))
                    out.append(t)
            print(k,r,J,tag,v,len(out),time.time()-s,flush=True)
    name=('tqc_check'if small else 'tqc_sky')+'_'+k+'_'+str(r)
    write(name+'_test',check);write(name+'_rates',out)
if __name__=='__main__':
    k=sys.argv[2].split(',')
    r,i=divmod(int(os.environ.get('SLURM_ARRAY_TASK_ID',0)),len(k))
    run_one(k[i],r,sys.argv[1]=='test')

