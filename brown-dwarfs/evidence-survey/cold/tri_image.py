"""Estimate a transit difference image for each TESS sector from the native pixels.
No out-of-phase astrometric template is used in measuring the dimming. Fit
local response to time and pointing simultaneously, including in controls.
"""
from tri_transit import *
from scipy.linalg import qr
def design(t,tc,pos,aux,tag):
    opt='main'if tag in ['main','time','pose','plain','learn']else tag
    A=np.polynomial.legendre.legvander((t-tc)/baseline(opt),order(opt))
    if tag not in ['time','plain','learn']:
        c=pos-np.nanmedian(pos,axis=0)
        vals=np.column_stack([c,aux])if tag=='pose'else c
        vals=np.nan_to_num(vals)
        vals-=vals.mean(0)
        good=np.std(vals,axis=0)>1.e-10
        A=np.column_stack([A,vals[:,good]/np.std(vals[:,good],axis=0)])
    return A
def images(s):
    with np.load(F/f'im_w14_{s}.npz') as a:
        return {k:a[k]for k in a.files}
def calibrated(s,tag,ep):
    q=images(s)
    t=q['t'];z=q['y'].reshape((len(t),-1)).astype(float);n=q['n'];pos=q['pos'].astype(float)
    sky=q['sky'];M=q['mask'].ravel();scale=np.sqrt(n/6.)
    assert z.shape[1]==121 and np.isfinite(z).all()
    o,p,d,i=ep
    dt=t-o;dt-=np.rint(dt/p)*p
    train=abs(dt)>.103
    base=np.median(z[train],axis=0);image=base.reshape(11,11)
    F0=base[M].sum()
    # Measured background variation, excluding the inner 4-pixel circle.
    Y,X=np.indices((11,11));R=np.hypot(X-sky[0,0],Y-sky[0,1])
    bg=np.median(z[:,(R>4.8).ravel()],axis=1)
    support=np.isfinite(pos).all(1)
    pc=pos-np.nanmedian(pos,axis=0)
    v=pc/np.maximum(.003,mad(pc,axis=0))
    support&=(np.max(abs(v),axis=1)<7.)
    v=np.clip(np.nan_to_num(v),-8.,8.)
    bg0=bg-np.median(bg[train]);g=bg0/max(.01,mad(bg0[train]))
    # Only extreme background frames, independent of the transit channels.
    support&=(abs(g)<8.)
    if tag=='plain':support[:]=True
    aux=g[:,None]
    # An alternate reduction learns a position-dependent normalized
    # aperture correction on all data outside the ephemeris.
    if tag=='learn':
        C=np.column_stack((np.ones(len(t)),v,v*v,v[:,0]*v[:,1],g))
        u=support&train
        b=z[:,M].sum(axis=1)/F0
        y0=z/np.maximum(b[:,None],.9)
        B=np.linalg.lstsq(C[u],y0[u],rcond=1.e-5)[0]
        correction=C[:,1:]@B[1:]
        z-=correction*b[:,None]
    times=q['times']
    def at(shift):
        epoch=o+shift
        w=baseline(tag);W=[];Y0=[];KK=[]
        for j in range(int(np.ceil((t[0]-epoch)/p)),1+int(np.floor((t[-1]-epoch)/p))):
            tc=epoch+p*j
            l,h=np.searchsorted(t,[tc-w,tc+w])
            ix=np.arange(l,h)[support[l:h]]
            if len(ix)<21:continue
            d1=t[ix]-tc;a=profile(times[ix],tc,d,i)
            if a.sum()<.50*(d-i)*120. or min(sum(d1<-.058),sum(d1>.058))<4:continue
            B=design(t[ix],tc,pos[ix],aux[ix],tag)
            wt=scale[ix];Q,R=np.linalg.qr(B*wt[:,None])
            if min(abs(np.diag(R)))<1.e-8:continue
            x=a*wt;u=x-Q@(Q.T@x);v2=u@u
            if v2<.7:continue
            u=u*wt
            # A unit injected event on any pixel has unit throughput.
            assert abs(a@u/v2-1.)<1.e-10
            V=-(u@z[ix])/v2
            W.append(v2);Y0.append(V);KK.append(j)
        W=np.array(W);Y0=np.array(Y0)
        return W,Y0,np.asarray(KK)
    return q,train,support,base,F0,at
def one(s,tag,code,count=256):
    if code in DVS:eph=ephemeris(code)
    elif code==0:
        r=rd(F/'clock.csv')[0]
        eph=tuple(float(r[u])for u in ['btjd','P','duration','ingress'])
    else:raise ValueError(code)
    q,train,ok,base,F0,fn=calibrated(s,tag,eph)
    w,y,k=fn(0.)
    assert len(w)>4,(s,tag,len(w))
    observed=np.average(y,weights=w,axis=0)
    # Distinct measurements for training a shrinkage covariance: split
    # the other phases in slices separated by at least one event duration.
    margin=.45 if tag=='long'else .33
    p=eph[1]
    control=[];sig=[];jitter=[]
    for t in np.linspace(margin,p-margin,15):
        wn,yn,_=fn(t)
        control.extend(yn*np.sqrt(wn[:,None]))
    control=np.asarray(control)
    assert len(control)>55
    for t in margin+(np.arange(count)+.5)/count*(p-2.*margin):
        wn,yn,_=fn(t)
        assert len(wn)>2
        sig.append(wn.sum())
        jitter.append(np.average(yn,weights=wn,axis=0)*np.sqrt(wn.sum()/w.sum()))
    # Covariance of a folded image from single event noise, normalized
    # to total support of the exact in-phase events.
    scale=mad(control,axis=0);assert np.all(scale>0.)
    r=(control-np.median(control,axis=0))/scale
    r=np.clip(r,-4.5,4.5)
    C=np.cov(r.T)*scale[:,None]*scale[None,:]/w.sum()
    C0=np.cov(np.array(jitter).T)
    M=q['mask'].ravel()
    raw=observed[M].sum()/F0*1.e6
    test=np.array(jitter)[:,M].sum(1)/F0*1.e6
    rem=np.delete(np.arange(len(y)),0)
    path=S0/'slices';path.mkdir(exist_ok=True,parents=True)
    summ=dict(seg=s,label=tag,clock=code,n=len(w),wt=w.sum(),nctrl=len(control),total=len(ok),used=ok.sum(),F=F0,
            depth=raw,ctrl=np.std(test),ratio=(1.+sum(test>=raw))/(1.+len(test)),
            scale=np.sqrt(C[M][:,M].sum())*1.e6/F0,ap=M.sum())
    np.savez_compressed(path/f'{s}_{tag}_{code}.npz',star=base,mask=M,m=q['wcs'],sky=q['sky'],observed=observed,
        w=w,y=y,orbit=k,F0=F0,cov=C,empirical=C0,null=np.array(jitter),phaseweight=np.array(sig))
    dest=F/'imcheck';dest.mkdir(exist_ok=True)
    save(dest/f'scan_{s}_{tag}_{code}.csv',[summ])
    print(summ,flush=True)
S0=S/'outputs'/'tri'
if __name__=='__main__':
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    one(SECS[idx%5],sys.argv[1].split(',')[idx//5],int(sys.argv[2]))
