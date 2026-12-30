"""Local timing uncertainty for testing selected TESS clocks on other data.

Only TESS photons inform this calculation. These are local, conditional
timing weights. They are not discovery probabilities or a joint search
of the external data. Carry arbitrary early and late changes instead of
holding the phase fixed when extrapolating. Use the native exposure
length of every combined bin in the analytic trapezoid integral.
"""
from reopen_search import build,response,P14,E14,W14
from select_list import P,rd,save
from scipy.special import log_ndtr,logsumexp,ndtr,ndtri
from itertools import product
import os,sys,zlib,numpy as np
from types import SimpleNamespace
F=P/'ffi'
def info(key):
    if key=='p14':return P14,E14,W14
    r=rd(F/'reBlind'/'peaks_w33_every_B_main_all_1.csv')[0]
    assert key=='p9'
    return tuple(float(r[k]) for k in ('P','epoch','duration'))
def load(site):
    h=build('B'if site in ['total','Bfree']else site,'every','main','all')
    if site in ['total','Bfree']:
        v=build('N','every','main','all')
        assert np.array_equal(h.t,v.t)
        # Use exactly B's weights. Re-estimate noise by sector using
        # all cadences without censoring the event or its neighbours.
        for j in range(len(h.blocks)):
            u=h.gid==j;w=h.w[u]
            x=np.c_[h.y[u],v.y[u]]
            c=(x.T*w)@x/len(x)
            s=1. if site=='total'else -c[0,1]/c[1,1]
            h.y[u]+=v.y[u]*s
            h.w[u]*=h.sd**2/(np.array([1.,s])@c@np.array([1.,s]))
    return h
def score(t,dt,W,y,p,e,wid,start,end,last,ingress):
    # Integer cycles are determined before refining the timing.
    k=np.rint((t-e)/p)
    v=t-e-k*p
    d=max(abs(start).max(),abs(end).max())
    chosen=abs(v)<(.51*wid+.501*dt+1.05*d)
    a=W[chosen];b=y[chosen]-np.average(y,weights=W)
    x=k[chosen]/last
    dtt=dt;v=v[chosen];dt=dtt[chosen]
    L=[];H=[];err=0.
    for j in range(0,len(start),128):
        sl=slice(j,j+128)
        delta=(1.-x[:,None])*start[sl]+x[:,None]*end[sl]
        r=response(v[:,None]-delta,dt[:,None],wid,wid*ingress)
        weight=a@r
        num=-(a*b)@r
        den=a@(r**2)-weight**2/W.sum()
        if j==0:
            for l in (0,min(7,len(num)-1)):
                h=response(t-e-k*p-(1.-k/last)*start[l]-k/last*end[l],dtt,wid,wid*ingress)
                u=h-(W@h)/W.sum()
                err=max(err,abs(-W@(u*y)-num[l]),abs(W@(u*u)-den[l]))
        L.append(num);H.append(den)
    assert err<1.e-6,err
    return np.concatenate(L),np.concatenate(H),err
def weighted(x,w):
    i=np.argsort(x)
    return np.interp([.05,.16,.50,.84,.95],np.cumsum(w[i])-.5*w[i],x[i])
def run(tag,key,site,spec,naxis,nsamples):
    h=load(site)
    p,e,w0=info(key)
    last=int(np.rint((max(h.t)-e)/p))
    rng=np.random.default_rng(zlib.crc32(f'{tag}_{key}_{site}_{spec}'.encode()))
    shift=1.5 if spec!='near'else .75
    step=2.*shift/naxis
    v=(np.arange(naxis)+.5)*step-shift
    a,b=[x.ravel()/24. for x in np.meshgrid(v,v)]
    forms={'box':[(1.,0.)],'taper':[(1.,.16)],'mix':[(f,.16)for f in (.65,.8,1.,1.15,1.3)],
           'near':[(f,.16)for f in (.8,1.,1.15)],'short':[(1.56/24./w0*(p/P14)**(1./3.),.18)]}
    N=len(a)
    L=[];H=[];diag=[];allW=[];allR=[]
    q=h.w/h.sd**2
    for scale,ingress in forms[spec]:
        r=scale*w0
        ln,den,err=score(h.t,h.dt,q,h.y,p,e,r,a,b,last,ingress)
        diag.append(err)
        L.append(ln);H.append(den)
        allW.append(np.full(N,r));allR.append(np.full(N,ingress*r))
    x=np.tile(a,len(L));y=np.tile(b,len(L));W=np.concatenate(allW);R=np.concatenate(allR)
    L=np.concatenate(L);H=np.concatenate(H)
    assert np.min(H)>0.
    out=[];samples={}
    shape=np.arange(len(L))%N
    for noise in [1.,1.25,1.5]:
        u=L/noise**2;h1=H/noise**2
        # Proper half-normal prior of width 1 electron per second
        # (4.17% of the nominal combined B light).
        sd=1./np.sqrt(1.+h1)
        z=u*sd
        g=.5*z**2+np.log(2.*sd)+log_ndtr(z)
        w=np.exp(g-logsumexp(g))
        i=np.argmax(w)
        dmin=np.minimum(shift-abs(x*24.),shift-abs(y*24.))
        name='t'+str(round(noise*100.))
        tol=dict(tag=tag,site=site,clock=key,spec=spec,nominal=p,epoch=e,duration=w0,last=last,noise=noise,
                shift=shift,step=step,n=len(w),samples=nsamples,error=max(diag),ess=1./(w@w),peak=max(w),
                edge=w@(dmin<step),edge20=w@(dmin<.2*shift),early=x[i]*24.,late=y[i]*24.,best=p+(y[i]-x[i])/last,
                z=L[i]/np.sqrt(H[i]),baseline_z=max(L[shape==N//2]/H[shape==N//2]**.5),
                centre_e_s=L[i]/H[i],startH=max(H),endH=min(H))
        # Stratified posterior predictive times and amplitude draws.
        take=np.searchsorted(w.cumsum(),(np.arange(nsamples)+rng.random(nsamples))/nsamples)
        rng.shuffle(take)
        z0=z[take];s0=sd[take]
        amplitude=s0*(z0-ndtri(ndtr(z0)*rng.random(nsamples)))
        assert min(amplitude)>=0.
        times=np.c_[p+(y[take]-x[take])/last,e+x[take],W[take],R[take],amplitude]
        samples[name]=times
        for k,u0 in [('P',times[:,0]),('E',times[:,1]),('W',times[:,2]*24.),('D',amplitude),('early_min',x[take]*1440.),('late_min',y[take]*1440.)]:
            tol.update({k+p0:m for p0,m in zip(('05','16','50','84','95'),np.quantile(u0,[.05,.16,.50,.84,.95]))})
        for item,values in [('x',x),('y',y),('w',W)]:
            r=values[take]
            tol[item+'_test']=abs(np.mean(r)-w@values)*1440.
        out.append(tol)
    path=F/tag;path.mkdir(exist_ok=True)
    stem=f'{key}_{site}_{spec}'
    np.savez_compressed(path/(stem+'.npz'),**samples)
    save(path/(stem+'.csv'),out)
    print(stem,nsamples,out[0]['early_min50'],out[0]['late_min50'],out[0]['edge'],out[0]['z'])
if __name__=='__main__':
    tag,n,m=sys.argv[1:4]
    pairs=list(product(['p9','p14'],['B','small','curve','both','total','Bfree'],['box','taper','mix','near','short']))
    run(tag,*pairs[int(os.getenv('SLURM_ARRAY_TASK_ID',0))],int(n),int(m))
