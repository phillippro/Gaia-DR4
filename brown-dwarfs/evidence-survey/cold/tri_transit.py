"""HIP 54597. Predict new TESS events from the older SPOC solutions.
Calendar in BJD_TDB - 2457000. Repeated phases characterize residuals at
the fixed clock, *not* the false alarm of a blind period survey.
"""
from select_list import *
import numpy as np,os,sys,itertools,zlib
from scipy.special import ndtr,logsumexp
from scipy.optimize import minimize
F=P/'trio'
DVS={int(r['version']):r for r in rd(F/'dv.csv')}
SECS=(9,36,63,90,100)
def ephemeris(v):
    r=DVS[v]
    return tuple(float(r[k])/d for k,d in zip(('transitEpochBtjd','orbitalPeriodDays','transitDurationHours','transitIngressTimeHours'),(1.,1.,24.,24.)))
def pulse(x,d,ing):
    return np.clip((.5*d-np.abs(x))/max(ing,1.e-8),0.,1.)
def profile(times,tc,d,ing):
    if times.ndim==1:
        return pulse(times[:,None]-tc+(np.arange(5)-2)/3600.,d,ing).mean(1)
    m=np.isfinite(times)
    return (pulse(np.where(m,times-tc,20.),d,ing).sum(1)/m.sum(1))
def mad(x,axis=None):
    return np.nanmedian(abs(x-np.nanmedian(x,axis=axis,keepdims=True)),axis=axis)*1.482602218
def order(opt):
    return 1 if opt=='line'else 3 if opt=='long'else 2
def baseline(opt):
    return .38 if opt=='long'else .15 if opt=='line'else .245
def get(s,kind):
    with np.load(F/f'phot_w14_{s}.npz')as q:
        t=q['t'];flux=q[kind+'_FLUX'].astype(float);err=q[kind+'_FLUX_ERR'].astype(float)
        pos=q['pos'].astype(float);bg=q['SAP_BKG'].astype(float);mom=np.c_[q['MOM_CENTR1'],q['MOM_CENTR2']].astype(float)
    valid=np.isfinite(flux+err+t)&(err>0.)
    n=np.nanmedian(flux[valid])
    y=1.e6*(flux[valid]/n-1.);sd=1.e6*err[valid]/n
    b=np.column_stack([pos,mom,bg])[valid]
    b-=np.nanmedian(b,axis=0)
    b=np.nan_to_num(b,nan=0.)
    return t[valid],y,sd,b
def measure(data,eph,opt,shift=0.,want=False):
    t,y,err,b=data
    epoch,P0,D0,in0=eph;epoch+=shift;w=baseline(opt)
    z=[]
    for k in range(int(np.ceil((t[0]-epoch)/P0)),1+int(np.floor((t[-1]-epoch)/P0))):
        tc=epoch+P0*k;l,h=np.searchsorted(t,[tc-w,tc+w])
        if h-l<90:continue
        dt=t[l:h]-tc;x=dt/w;a=profile(t[l:h],tc,D0,in0)
        # Require actual baselines on both sides. Do not interpolate
        # missing detector times in the central window.
        if a.sum()<.50*(D0-in0)*720. or min(sum(dt<-.058),sum(dt>.058))<.028*720:continue
        A=np.polynomial.legendre.legvander(x,order(opt))
        if opt=='point':
            u=b[l:h][:,[0,1,4]];A=np.c_[A,(u-u.mean(0))/np.maximum(1.e-8,u.std(0))]
        raw=y[l:h];s=err[l:h];sig=np.median(s);f=s/sig
        scale=max(.8*sig,mad(np.diff(raw))/np.sqrt(2.))
        good=np.isfinite(raw+s)&(s<=3.*sig)
        m=good.copy()
        for _ in range(3):
            wt=m.astype(float)/f
            Q=np.linalg.qr(A*wt[:,None])[0]
            def tr(v):return v-Q@(Q.T@v)
            v=tr(a*wt);u=tr(raw*wt)
            if v@v<.1:break
            depth=-u@v/(v@v)
            r=u+depth*v
            sc=max(scale,mad(r[m]))
            mm=m&(abs(r)<6.*sc)
            if np.array_equal(mm,m):break
            m=mm
        if v@v<.1 or m.sum()<.7*len(m):continue
        # Rebuild the final design explicitly with the chosen mask.
        wt=m.astype(float)/f
        Q=np.linalg.qr(A*wt[:,None])[0]
        v=tr(a*wt);u=tr(raw*wt)
        if v@v<.1:continue
        depth=-u@v/(v@v);r=u+depth*v
        sc=max(scale,mad(r[m]))
        se=sc/np.sqrt(v@v)
        z.append(dict(orbit=k,tc=tc,tcount=(a*m).sum(),n=m.sum(),depth=depth,error=se,scatter=sc,loss=np.sum(~m),
               duty=(a*m).sum()/((D0-in0)*720.)))
        if want:z[-1].update(tt=t[l:h][m],yy=u[m]/sc,design=Q[m],w=wt[m]/sc)
    return z
def combine(g):
    if len(g)<2:return dict(n=len(g),depth=np.nan,sig=np.nan,snr=np.nan,extr=np.nan)
    x=np.array([r['depth']for r in g]);s=np.array([r['error']for r in g])
    y=1./s**2
    dep=y@x/y.sum();e=1./np.sqrt(y.sum());rms=np.sqrt(np.sum(y*(x-dep)**2)/(len(x)-1))
    return dict(n=len(g),depth=dep,sig=e,snr=dep/e,extr=rms)
def subsets(V):
    return dict(S9=[9],S36=[36],S63=[63],S90=[90],S100=[100],discovery=[9,36,63],independent=[90,100]if V==65 else [100],
        training=[9,36,63]if V==65 else [9,36,63,90],all=list(SECS))
def run(code,kind,opt,nflip=65535,nshift=512):
    eph=ephemeris(code);e,p,d,i=eph
    rng=np.random.default_rng(zlib.crc32(f'tri_{code}_{kind}_{opt}'.encode()))
    info=dict(clock=code,channel=kind,model=opt)
    raw={};flips={};timing={};null={};out=[];events=[]
    for s in SECS:
        data=get(s,kind)
        series=measure(data,eph,opt)
        for a in series:events.append(dict(**info,sector=s,**a))
        raw[s]=series;n=len(series);assert n>=4,(s,n)
        y=np.array([r['depth']/r['error']**2 for r in series])
        # Sign symmetries about zero, preserving paired transit chunks.
        signs=1.-2.*rng.integers(2,size=(nflip,n))
        flips[s]=signs@y
        if opt=='long':phase=.435
        else:phase=.31
        phasegrid=(np.arange(nshift)+.5)/nshift*(p-2.*phase)+phase
        control=[combine(measure(data,eph,opt,float(a))) for a in phasegrid]
        assert all(a['n']>=3 for a in control)
        null[s]=np.array([[r['snr']/r['sig'],r['sig']**-2]for r in control])
        wt=np.array([1./r['error']**2 for r in series]);dwt=wt.sum()
    for lab,active in subsets(code).items():
        g=sum([raw[s]for s in active],[])
        r=combine(g)
        a=sum([null[s]for s in active])
        snr=a[:,0]/np.sqrt(a[:,1])
        values=sum([flips[s]for s in active])*r['sig']
        # Fixed phase/time test, including sector-to-sector independent
        # shifts. The shared-phase test gives the same offsets to all.
        block=sum([null[s][rng.integers(nshift,size=nflip)]for s in active])
        mixed=block[:,0]/np.sqrt(block[:,1])
        tail=lambda a:float(1.+(a>=r['snr']-1.e-9).sum())/(1.+len(a))
        omit=[combine(g[:i]+g[i+1:])['depth']for i in range(len(g))]
        z=dict(**info,subset=lab,**r,scatter_se=r['sig']*r['extr'],median=np.median([q['depth']for q in g]),pflip=tail(values),pmix=tail(mixed),
              pcycle=tail(snr),scale=np.std(snr),phaseError=np.std(snr)*r['sig'],nshift=nshift,nflip=nflip,min_leave=min(omit),max_leave=max(omit),
              npositive=sum(q['depth']>0 for q in g))
        for label,j in [('even',0),('odd',1)]:
            other=[x for x in g if x['orbit']%2==j]
            b=combine(other)
            z[label]=b['depth'];z['e_'+label]=b['sig']
        out.append(z)
    tag=f'{code}_{kind}_{opt}'
    save(F/f'pulse_{tag}.csv',out);save(F/f'event_{tag}.csv',events)
    print(tag,[(a['subset'],a['n'],round(a['depth'],2),round(a['sig'],2),round(a['pmix'],4))for a in out],flush=True)
if __name__=='__main__':
    j=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    params=list(itertools.product([65,96],['PDCSAP','SAP'],['main','line','long','point']))
    run(*params[j])
