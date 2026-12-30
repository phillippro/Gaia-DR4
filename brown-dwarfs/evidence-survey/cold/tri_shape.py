"""Timing model for the short photometric clock near HIP 54597.
All searches here are local to a previously reported TESS candidate.
Do not interpret likelihood gains over a flat light curve as blind odds.
"""
from tri_transit import *
from scipy.stats import qmc
from scipy.special import log_ndtr,ndtri
import ctypes as ct
from pathlib import Path
S0=S/'outputs'/'tri'
SH=F/'shape'
def qstats(r,key,x,w):
    i=np.argsort(x)
    qs=[.05,.16,.5,.84,.95]
    val=np.interp(qs,np.cumsum(w[i])-.5*w[i],x[i])
    for a,v in zip(qs,val):r[key+'%02d'%int(round(100*a))]=v
def call(g,x,scale,verify=False):
    lib=ct.CDLL(str(P/'tri_pulse.so'))
    f=lib.tri_pulse;f.restype=ct.c_int
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags=('C_CONTIGUOUS',))
    f.argtypes=[ct.c_int]*4+[ct.c_double]+[ptr]*3
    z=np.zeros((len(x),2));exposure=1./720.
    A=np.zeros((4,2));err=0.
    for row in g:
        t,w,y,Q=[row[k] for k in ('tt','w','yy','design')]
        D=np.ascontiguousarray(np.c_[t,w/scale,y/scale,Q])
        ok=f(len(x),len(t),Q.shape[1],row['orbit'],exposure,x,D,z)
        assert ok==0
        if verify:
            for j,(e,p,d,i) in enumerate(x[:4]):
                # Numerical integral and independent explicit projection.
                off=t[:,None]-(e+p*row['orbit'])+exposure*((np.arange(101)+.5)/101.-.5)
                shadow=pulse(off,d,i).mean(1)*w/scale
                xx=shadow-Q@(Q.T@shadow)
                A[j]+=[xx@xx,-xx@y/scale]
    if verify:
        err=np.max(abs(z[:4]-A)*np.array([300.**2,300.]))
        assert err<.005,err
    return z,err
def margin(a,b,w=300.):
    # normalized half-N(0,w^2) prior on a positive depth in ppm
    den=a+1./w**2
    sd=1./np.sqrt(den);h=b*sd
    return .5*h*h+np.log(sd/w)+log_ndtr(h)+np.log(2.),h*sd,sd
def summary(x,u,Z,mask,groups,ids,mode,label,width,rep):
    z0=sum([Z[i] for i in ids]);a,b=z0.T
    log0,mu,sd=margin(a,b,width)
    L=[];samples={}
    for i,g in enumerate(groups):
        keep=[k for k in g if k in ids]
        if not keep:continue
        z=sum(Z[k]for k in keep)
        l,m,s=margin(z[:,0],z[:,1],width)
        L.append(l)
        samples['dep'+str(i)]=m+s*ndtri(np.clip(1.-ndtr(m/s)*u[:,4+i],1.e-14,1.-1.e-14))
    ll=sum(L);n=len(ll)
    p=logsumexp(ll);base=logsumexp(log0)
    w=np.exp(ll-p)
    r=dict(mode=mode,subset=mask,groups=label,width=width,rep=rep,N=len(w),ess=1./np.sum(w*w),peak=w.max(),
       gain=p-np.log(n),extra=p-base,ref=base-np.log(n),Lmax=ll.max())
    for k,v in zip(['btjd','period','duration','ingress'],x.T):
        qstats(r,k,v*(24. if k in ('duration','ingress')else 1.),w)
    for k,v in samples.items():qstats(r,k,v,w)
    if len(samples)==2:qstats(r,'change',samples['dep1']-samples['dep0'],w)
    if 'dep4'in samples:
        qstats(r,'latestChange',samples['dep4']-samples['dep0'],w)
    return r,w
def prepare(z):
    # Independent uncertainty in transit times near the first and last
    # seasons yields a uniform local parallelogram in epoch and period.
    e,p,d,i=ephemeris(65)
    first=(z[:,0]-.5)*.09;last=(z[:,1]-.5)*.09
    dur=(1.+2.*z[:,2])/24.
    return np.ascontiguousarray(np.c_[e+first,p+(last-first)/1100.,dur,dur*(.045+.395*z[:,3])])
def run(mode,rep,m):
    code=mode.split('_')
    kind='SAP' if 'sap'in code else 'PDCSAP'
    opt=next((u for u in ['point','long','line']if u in code),'main')
    study=rd(F/f'pulse_65_{kind}_{opt}.csv')
    # Local controls give a noise multiplier. Do not shrink the formal
    # scatter even when off-transit windows are quieter.
    noise={s:max(1.,float(next(r for r in study if r['subset']=='S'+str(s))['scale']))for s in SECS}
    rng=np.random.default_rng(zlib.crc32(('shp_'+mode+str(rep)).encode()))
    u=qmc.Sobol(9,seed=rng).random_base2(m);x=prepare(u)
    Z={};events={};errs=[]
    for a,s in enumerate(SECS):
        h=measure(get(s,kind),ephemeris(65),opt,0.,True)
        for j in [0,1]:
            label=a*2+j
            G=[e for e in h if e['orbit']%2==j]
            scale=1. if 'formal' in code else (1.25 if 'high' in code else noise[s])
            Z[label],e=call(G,x,scale,verify=(rep==0));errs.append(e)
            events[label]=len(G)
    S0.mkdir(parents=True,exist_ok=True);SH.mkdir(exist_ok=True)
    a0=list(Z);sectors=[[2*i,2*i+1]for i in range(5)]
    tests=[('all',[a0],a0,'common'),('all',[a0[:6],a0[6:]],a0,'split'),
      ('all',[a0[::2],a0[1::2]],a0,'alternating'),('all',sectors,a0,'season'),
      ('early',[a0[:6]],a0[:6],'common'),('later',[a0[6:]],a0[6:],'common'),
      ('through90',[a0[:8]],a0[:8],'common')]
    out=[]
    for group,part,inc,label in tests:
        for width in ([150.,300.,600.]if mode=='main' and group=='all'else [300.]):
            r,w=summary(x,u,Z,group,part,inc,mode,label,width,rep)
            r.update(check=max(errs),events=sum(events[k] for k in inc),scales=' '.join(str(s)for s in noise.values()))
            out.append(r)
            if width==300. and group=='all'and label=='common':
                # Used as the measurement model for the transit phase only
                # when evaluating the independent radial measurements.
                ix=np.searchsorted(np.cumsum(w),(rng.random()+np.arange(16384))/16384.)
                np.savez_compressed(S0/f'fit_{mode}_{rep}.npz',shape=x[ix],we=w[ix])
                print(mode,rep,r['ess'],r['btjd50'],r['period50'],r['duration50'],r['dep050'],flush=True)
    save(SH/f'main_{mode}_{rep}.csv',out,list(dict.fromkeys(k for r in out for k in r)))
if __name__=='__main__':
    j=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    codes=sys.argv[1].split(',')
    run(codes[j%len(codes)],j//len(codes),int(sys.argv[2]))
