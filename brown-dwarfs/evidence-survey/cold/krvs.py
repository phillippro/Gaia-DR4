"""Use the Gaia single-transit *spectra* once, integrated over the systemic RV.

The RV pipeline produced zero valid single-transit solutions here. Using a
common M-dwarf template instead permits a weak independent constraint on
the additional short orbit of A. No reference to K-band calibration.
"""
from kconditional import *
from scipy.special import log_ndtr
from scipy.interpolate import CubicSpline
RR=HERE/'rvs'
WW=RR/'effects'
anchors=['gl752_main_clean','gl752_high_clean','gl752_ind_clean','gl752_main_all','gj406_main_clean']
def formula(a,b):
    # Same normalized, positive common amplitude as in kspectrum.py.
    tau=.55**-2
    r=b+tau
    z=r/np.sqrt(tau+a)
    return .5*(z*z-tau)+.5*np.log(tau/(tau+a))+log_ndtr(z)-log_ndtr(np.sqrt(tau))
def pfit(v,b,a,r,step):
    # Midpoint quadrature over [-110,50] km/s with a broad uniform prior.
    x=np.arange(-110.+step/2.,50.,step);N=len(r)
    off=(x[0]-v[0])/(v[1]-v[0]);stride=int(round(step/(v[1]-v[0])))
    assert v[1]-v[0]==.5 and 2.*step==stride and np.allclose(np.diff(v),.5)
    assert np.max(abs(r))<60.
    w=np.zeros((N,len(x)));q=np.zeros_like(w)
    # Cubic interpolants remove the small sub-grid phase bias that
    # otherwise changes when the systemic quadrature is halved.
    db,da=CubicSpline(v,b,axis=1)(v,1)*.5,CubicSpline(v,a,axis=1)(v,1)*.5
    # Interpolation locations are identical up to integer steps in gamma.
    is0=np.arange(len(x))*stride
    for i in range(r.shape[1]):
        j0=r[:,i]*2.+off
        j=j0.astype(int)
        coef=(j0-j)[:,None];J=j[:,None]+is0[None,:]
        p1=coef**2*(3.-2.*coef);p0=1.-p1
        f0=coef*(1.-coef)**2;f1=coef**2*(coef-1.)
        T=J+1
        w+=p0*b[i][J]+p1*b[i][T]+f0*db[i][J]+f1*db[i][T]
        q+=p0*a[i][J]+p1*a[i][T]+f0*da[i][J]+f1*da[i][T]
    ell=formula(q,w)
    if N<=10:
        z0=sum(CubicSpline(v,t)(u[:,None]+x[None,:])for u,t in zip(r.T,b))
        assert np.allclose(z0,w,atol=1.e-10)
    return logsumexp(ell,axis=1)-np.log(len(x))
def RV(data,t):
    pm=np.column_stack([data['A'+k]for k in ('P','e','phase','length','ci','node','w')])
    obs=t-(ll.JD-2455197.5)
    # Integrate over the passage of the three CCDs. Timing uncertainty is
    # negligible at the shortest 12 h period and RVS velocity precision.
    return orbit_rv(obs,np.full(len(t),14./86400.),pm)
def evaluate(op,rep,branch,tag='kjMain',test=False):
    stem=tag+'_wise_'+branch+'_'+str(rep)+'_70_main_std'
    with np.load(RAW/(stem+'.npz'))as z:data=dict(z)
    with np.load(RR/(op+'.npz'))as z:v,b,a,t=[z[k].astype(float)for k in ('v','b','a','time')]
    d=RV(data,t);n=len(d);zero=d[:1]*0.
    start=time.time()
    def integral(q,step):
        ref=pfit(v,b,a,zero,step)[0]
        return np.concatenate([pfit(v,b,a,q[i:i+2048],step) for i in range(0,len(q),2048)])-ref
    diff=max(abs(integral(d[:128],.5)-integral(d[:128],1.)))
    assert diff<.001,diff
    y=integral(d,1.)
    # Check the integrated amplitude against direct numerical integration
    # at the best constant-velocity point.
    A=a.sum(0);B=b.sum(0);j=formula(A,B).argmax()
    f=np.linspace(0.,5.,50001)
    logg=f*B[j]-.5*f*f*A[j]-.5*((f-1.)/.55)**2
    lognorm=np.log(.55*np.sqrt(T))+log_ndtr(1./.55)
    err=abs(logsumexp(logg[1:-1])-lognorm+np.log(f[1])-formula(A[j],B[j]))
    assert err<.001,err
    rows=[];guard=(data['mbb']<=70.)&(data['apo_ratio']>=5.)
    for c in ('sky','base','tighter','looser','shift'):
        ll0=np.where(guard,data['ln']+(data['l'+c]if c!='sky'else 0.),-np.inf)
        full=ll0+y
        for v0,label in [(ll0,'off'),(full,'pixels')]:
            g=logsumexp(v0);w=np.exp(v0-g)
            u=dict(template=op,branch=branch,rep=rep,run=tag,condition='5',test=c,source=label,n=n,nEpoch=len(t),
                 logint=g-np.log(n),add=g-logsumexp(ll0),ess=1./(w@w),peak=w.max(),
                 half=abs(logsumexp(v0[:n//2])-logsumexp(v0[n//2:])),grid=diff,normerr=err,
                 constant=pfit(v,b,a,zero,1.)[0],delta=np.mean(y),maximum=max(y))
            for k in ('AK','Amass','AP','Aalpha','deltaA'):
                qstats(u,k,w,data[k])
            rows.append(u)
    WW.mkdir(exist_ok=True)
    write(WW/(op+'_'+stem+'.csv'),rows)
    if not test:np.save(RAW/(op+'_'+stem+'.npy'),y)
    print(n,op,rep,branch,'seconds',time.time()-start,diff,err,rows[3]['add'],rows[3]['ess'],flush=True)
def main():
    task=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    mode=sys.argv[1];ops=anchors if mode=='all'else [anchors[0]]
    s,j=divmod(task,2*len(ops))
    evaluate(ops[j//2],s,['star','both'][j%2],tag='kj0'if mode=='trial'else 'kjMain',test=mode=='trial')
if __name__=='__main__':main()
