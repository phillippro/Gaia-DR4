"""Test a variable unresolved source at the selected 19.357 d clock.

The variable component sits at fixed vector D from the mean photocentre.
A fractional modulation delta of the TOTAL G flux then moves the centroid
by D delta/(1+delta). This is an ideal unresolved blend, with linear
flux-weighted centroids and positive component fluxes. D is a lever arm,
not the binary separation. No independence claim for two Gaia products.
"""
from window_test import *
from scipy.stats import qmc
from faint_phys import Test
class Noise(Test):
    def __init__(self,A,y,s,lo,hi):
        Q,b=np.linalg.qr(A,mode='complete')
        assert np.linalg.matrix_rank(A)==A.shape[1]
        B=Q[:,A.shape[1]:]
        val,R=np.linalg.eigh((B.T*s**2)@B)
        assert val.min()>0.
        self.val=val;self.R=R.T@B.T;self.y=self.R@y
        self.init=A,y,s;self.lo=lo;self.hi=hi
        self.bank={}
    def grid(self,k):
        if k not in self.bank:
            x,w=roots_legendre(k)
            j=self.lo*np.exp(.5*np.log(self.hi/self.lo)*(x+1.))
            S=self.val[None,:]+j[:,None]**2
            Z=np.log(.5*w)-.5*(np.log(S)+self.y[None,:]**2/S).sum(1)
            self.bank[k]=j,1./S,Z-logsumexp(Z)
        return self.bank[k]
def combine(cc,flag):
    rows=[]
    for v in cc:
        sub=[s for s in v if flag(s)and clean_g(s)]
        if len(sub)<2:
            rows.append((np.nan,np.nan,np.nan))
            continue
        f,e,t=map(lambda a:values(sub,a),('flux','sflux','time'))
        w=e**-2
        mu=f@w/w.sum()
        disp=max(1.,w@((f-mu)**2)/(len(w)-1))
        rows.append((mu,np.sqrt(disp/w.sum()),t@w/w.sum()))
    return np.array(rows).T
def load_case(mode,k='w27',source='one'):
    scans,x,cc=read(k,source)
    flags=dict(splits())
    if '-' in mode:
        first,last=mode.split('-')
        scans=rebuild(scans,cc,flags[first])
        f,df,tp=combine(cc,flags[last])
    else:
        f,df,tp=map(lambda z:values(x,z),('g_flux','g_flux_error','g_obs_time') if mode=='official'else ('g_clean','g_sigma','g_obs_time'))
        if mode!='official':
            f[values(x,'g_used')<3]=np.nan
    t,u,v,y,s,J,_=readout(scans,'core',0)
    if mode=='K35':
        J=shrink(J,dict(extras(t,u,v,y,s,J,x))['K35'])
    if mode=='detector':
        J=shrink(J,dict(extras(t,u,v,y,s,J,x))['detector'])
    ok=np.isfinite(f+df+tp)&(f>0.)&(df>0.)
    assert ok.sum()>=20
    med=np.median(f[ok]);fp=f[ok]/med-1.;ep=df[ok]/med
    b=(tp[ok]-7.5*Y)*(1.-vf.LB)
    A=np.ones((len(fp),1))
    if mode in ('detector','field'):
        r=values(x,'row')[ok];p=values(x,'fov')[ok]
        A=shrink(A,np.c_[np.column_stack([r==i for i in range(1,8)]),p])
    ph=Noise(A,fp,ep,.0001,.4)
    sky=Noise(J,y,s,.006,.006*np.exp(9.))
    P=terms(t,u,v,PSTAR)
    K=quads(J,y,s,P,160)
    def design(z):
        f=T*z/PSTAR
        return np.array([np.cos(f),np.sin(f)])
    aux=dict(key=k,mode=mode,fixed=PSTAR,nsky=len(t),nflux=len(b),sky_nuisance=J.shape[1],light_nuisance=A.shape[1],
             reference=med,free025=K['025'],free100=K['100'])
    return (sky,ph,design(t),design(b),np.array([u,v]),aux)
def circle(x):
    return np.column_stack((np.cos(T*x),np.sin(T*x)))
def ray(r,s):
    return np.log(r)-2.*np.log(s)-.5*(r/s)**2-np.log(-np.expm1(-.5*(.24/s)**2))
def summarize(a,w,name):
    o=np.argsort(a);cw=w[o].cumsum()
    out=np.interp([.05,.5,.95],cw,a[o])
    return {name+t:v for t,v in zip(('05','50','95'),out)}
def run(mode,rep,n,out,k='w27',source='one'):
    sky,ph,V,F,S,meta=load_case(mode,k,source)
    seed=vf.nums('vim_link_'+k+'_'+mode+'_'+str(rep))
    v=qmc.Sobol(d=4,scramble=True,seed=seed).random_base2(n)
    N=len(v);start=monotonic()
    # Mixture in amplitude concentrates draws around the observed noise.
    z=v[:,0];sig=np.where(z<.75,.013,.06)
    h=np.where(z<.75,z/.75,(z-.75)*4.)
    amp=sig*np.sqrt(-2.*np.log1p(-np.maximum(h,2.**-46)*(-np.expm1(-.5*(.24/sig)**2))))
    logden=np.logaddexp(ray(amp,.013)+np.log(.75),ray(amp,.06)+np.log(.25))
    ab=amp[:,None]*circle(v[:,1])
    unit=circle(v[:,2])
    # The flux modulation and sky direction need not have the same sign.
    # Independent uniform angles include both signs of their dot product.
    logd=np.log(.5)+np.log(800.)*v[:,3];D=np.exp(logd)
    G=np.sqrt(1.-amp**2)
    axis=2.*amp*D/(G*(1.+G))
    p=[];s=[];checks=[];err=[]
    for i in range(0,N,1536):
        sl=slice(i,i+1536)
        df=ab[sl]@F
        dt=ab[sl]@V
        motion=(unit[sl]@S)*(D[sl,None]*dt/(1.+dt))
        for obs,a,r in [(ph,df,p),(sky,motion,s)]:
            y=obs.change(a,144);r.append(y)
            if i==0 or i%30720==0:
                # Avoid cancellation tests at very high chi-square.
                j=np.flatnonzero(np.max(abs(a),1)<(2. if obs is sky else .1))[:32]
                checks.append(obs.compare(a[j],144))
                err.append(max(abs(obs.change(a,224)-y)))
    p=np.concatenate(p);s=np.concatenate(s)
    assert np.isfinite(p+s).all() and max(checks)<2.e-6 and max(err)<5.e-5,(checks,err)
    rows=[]
    for sigma in (.02,.06):
        L=ray(amp,sigma)-logden
        Z=logsumexp(p+L)-np.log(N)
        for lo,hi in ((.5,400.),(.5,10.),(10.,40.),(40.,100.),(100.,200.),(200.,400.),(10.,100.),(.5,200.)):
            q=(D>=lo)&(D<hi)
            norm=np.log(N*np.log(hi/lo)/np.log(800.))
            w=vf.norm((p+s+L)[q])
            joint=logsumexp((p+s+L)[q])-norm
            only=logsumexp((s+L)[q])-norm
            row=dict(**meta,rep=rep,seed=seed,n=N,sd=sigma,lo=lo,hi=hi,check=max(checks),quad=max(err),
                     prior=logsumexp(L[q])-norm,photo=Z,vim=joint,sky_only=only,linked=joint-Z,
                     independent=joint-Z-meta['free100'],gain_photo=joint-only,given_both=joint-Z-only,
                     ess=1./(w@w),wmax=max(w),count=q.sum())
            for name,r in [('amp',amp),('lever',D),('axis',axis),('min_sep',D/(1.-amp))]:
                row.update(summarize(r[q],w,name))
            rows.append(row)
    path=WIN/out;path.mkdir(exist_ok=True)
    vf.save(path/f'vim_{k}_{mode}_{rep}.csv',rows)
    print(mode,rep,N,monotonic()-start,rows[0],flush=True)
if __name__=='__main__':
    tag,source,k,modes,n=sys.argv[1:6];M=modes.split(',')
    rep,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(M))
    run(M[i],rep,int(n),tag,k,source)
