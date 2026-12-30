"""Does the 2024+2025 spectral feature follow the expected B velocity?
These are conditional signal diagnostics. One sequence has ambiguous identity.
Common relative velocity lags are scanned *after* shifting by the predicted orbit.
All rotation, mask and temperature choices share photons. Reuse the same random
offsets and resampling signs across all templates to keep their correlations.
"""
from search import *
from predicted import means,read
from itertools import product
import time
config=[('early24',60544.15),('sepB',60929.07)]
def inputs():
    b=read(D.parent/'tables'/'paired_hirise.csv')
    refs=[np.array([t]+means([r for r in b if r['model']=='M0' and abs(float(r['mjd'])-t)<.2])) for t in (60544.15,60545.15,60929.07)]
    return np.stack(refs)
def prepare_one(tag,cut,nf=7):
    a=ref()
    frames=list(measurements(tag,cut))
    Q=[gridify([(x,y[:nf],w[:nf]) for x,y,w in L]) for info,dy,L in frames]
    obj=list(objects(a))
    paths={};ids=[]
    for info,dy,L in frames:ids.append([float(info['mjd']),float(info['berv_km_s'])])
    for lab,spin,q in obj:
        C=[]
        for data in Q:
            y=curves(data,q)
            # Retain per-order and detector terms for science. Controls summed over orders.
            C.append(y[0,:,:2])
            if len(y)>1:C.extend([f[:,:2].sum(0,keepdims=True) for f in y[1:]])
        src=np.array(C[::nf])
        paths[lab+'_%02d'%spin]=src.astype('f4')
        if nf>1:
            z=np.stack([C[t*nf+i][0] for t in range(len(frames)) for i in range(1,nf)])
            paths[lab+'_%02d_ctl'%spin]=z.reshape(len(frames),nf-1,2,len(vel)).astype('f4')
    return np.array(ids),paths
def intensity(table):
    c=table[...,0,:];b=table[...,1,:]
    z=c/np.sqrt(np.maximum(b,1.e-10))
    off=z[...,abs(vel)>75.]
    center=np.median(off,axis=-1,keepdims=True)
    mad=1.4826*np.median(np.abs(off-center),axis=-1,keepdims=True)
    return (z-center)/np.maximum(mad,1.e-9)
def shift(z,ref):
    x=vel[None,:]+np.asarray(ref).reshape(-1,1)
    # Operate on a regular uniform grid, with linear interpolation between pixels.
    q=(x-vel[0])/step
    i=np.clip(np.floor(q).astype(int),0,len(vel)-2)
    w=np.clip(q-i,0.,1.)
    return np.take_along_axis(z,i,axis=-1)*(1.-w)+np.take_along_axis(z,i+1,axis=-1)*w
def normalize(z):
    off=(abs(vel)>75)&(abs(vel)<315.)
    z=z-np.median(z[...,off],axis=-1,keepdims=True)
    return z/np.maximum(1.e-8,1.4826*np.median(abs(z[...,off]),axis=-1,keepdims=True))
def summarize(z):
    q=np.flatnonzero(abs(vel)<=5);p=q[z[q].argmax()]
    i=np.flatnonzero(abs(vel)<=100.);k=i[z[i].argmax()]
    u=np.flatnonzero((abs(vel)>75.)&(abs(vel)<315.))
    return dict(expected=z[ng],height=z[p],dv=vel[p],best=z[k],bestdv=vel[k],
         sidelobe=max(z[u]),fraction_gt=np.mean(z[u]>=z[p]),min_score=min(z[i]))
def analyze(cut,nf=7):
    rng=np.random.default_rng(221463)
    refs=inputs();info=[];C=[]
    for tag,t in config:
        print(tag,cut,time.time(),flush=True)
        ii,cc=prepare_one(tag,cut,nf);info.extend(ii);C.append(cc)
    info=np.array(info);T=info[:,0];berv=info[:,1];n=len(T)
    m=np.argmin(abs(T[:,None]-refs[:,0]),axis=1)
    base=refs[m,2];assert np.array_equal(m,[0,0,1,1,2,2,2])
    det=np.arange(21)%3
    data={k:np.concatenate([c[k] for c in C]).astype(float) for k in C[0]}
    keys=[k for k in data if not k.endswith('_ctl')]
    splits=[];paths={};bytemp=[];A=[];B=[];partial=[]
    allobs=np.ones(n,bool);alldet=np.ones(21,bool)
    for key in keys:
        F=data[key]
        def paired(label,obs=allobs,seg=alldet,rec=True):
            scores=[];labels=[]
            for ch in [0,1]:
                sel=obs&((m==2)==ch)
                if not sel.any():continue
                mat=F[sel][:,seg].sum(axis=(0,1))
                if not mat[1].max()>1.e-8:continue
                scores.append(intensity(mat));labels.append(base[sel].mean())
            if not labels:return
            z=normalize(shift(np.stack(scores),labels).mean(0))
            if rec:
                splits.append(dict(key=key,mask=cut,test=label,frames=obs.sum(),**summarize(z)))
            return z
        z=paired('all')
        paths[key]=z
        for d in range(3):
            paired('det%d'%(d+1),seg=det==d)
            paired('omit_detector%d'%(d+1),seg=det!=d)
            paired('night%d'%d,obs=m==d)
            paired('omit_night%d'%d,obs=m!=d)
        for k in range(7):
            paired('omit_order%d'%k,seg=np.arange(21)//3!=k)
            paired('omit_frame%d'%k,obs=np.arange(n)!=k)
            paired('frame%d'%k,obs=np.arange(n)==k)
        # Each date contributes equally here. Separate, pre-specified score for a
        # jointly moving solution with seven frame weights set by their information.
        arr=np.stack([F[m==k].sum(axis=(0,1)) for k in range(3)])
        Z=shift(intensity(arr),refs[:,2])
        z3=normalize(Z.mean(0))
        splits.append(dict(key=key,mask=cut,test='equal_nights',frames=n,**summarize(z3)))
        A.append(Z);B.append(z)
        partial.append(np.stack([paired('a',obs=m<2,rec=False),paired('b',obs=m==2,rec=False)]))
        paths[key+'_nights']=Z
        tf=F.sum(1)
        def shifted(q,ref):
            return normalize(intensity(np.stack([shift(q[:,j],ref).sum(0) for j in range(2)])))
        for q,r in [('inverse_var',base),('stationary',berv),('stellar',np.full(n,-11.76)),('zero',np.zeros(n))]:
            y=shifted(tf,r)
            splits.append(dict(key=key,mask=cut,test=q,frames=n,**summarize(y)))
            paths[key+'_'+q]=y
        for fiber in range(1,nf):
            G=data[key+'_ctl'][:,fiber-1]
            scores=[intensity(G[m<2].sum(axis=0)),intensity(G[m==2].sum(axis=0))]
            zctl=normalize(shift(np.stack(scores),[base[m<2].mean(),base[m==2].mean()]).mean(0))
            splits.append(dict(key=key,mask=cut,test='control%d'%fiber,frames=n,**summarize(zctl)))
            paths[key+'_ctl%d'%fiber]=zctl
    # Empirical displacement tests. Adjacent lags and templates are correlated.
    # These quantify selectivity, NOT independent false alarm probabilities.
    def displace(P,method,ztrue):
        ntemps,nch,nlag=P.shape
        box=np.flatnonzero(abs(vel)<=5.)-ng
        valid=np.flatnonzero((abs(vel)>75.)&(abs(vel)<305.))
        peaks=[];stationary=[]
        for trial in range(48):
            I=rng.choice(valid,(nch,256,1))
            perm=0.;same=0.
            for k in range(nch):
                perm=perm+P[:,k,I[k]+box[None,:]]
                same=same+P[:,k,I[0]+box[None,:]]
            peaks.append(perm.max(-1)/np.sqrt(nch));stationary.append(same.max(-1)/np.sqrt(nch))
        y=(P[:,:,ng+box].sum(1)/np.sqrt(nch)).max(-1)
        for source,L in [('different',peaks),('common',stationary)]:
            vals=np.hstack(L)
            for k,key in enumerate(keys+['max6']):
                rr=vals[k] if k<ntemps else vals.max(0)
                obs=y[k] if k<ntemps else y.max()
                bytemp.append(dict(mask=cut,test=method,lags=source,template=key,n=len(rr),threshold=obs,
                    exceed=int(np.sum(rr>=obs)),frac=np.mean(rr>=obs),p99=np.percentile(rr,99),p999=np.percentile(rr,99.9),
                    peak_mad=ztrue[k] if k<ntemps else max(ztrue)))
    displace(np.stack(partial),'two_years',[summarize(v)['height'] for v in B])
    displace(np.stack(A),'three_nights',[summarize(normalize(z.mean(0)))['height'] for z in A])
    for label,L in [('split',splits),('offset',bytemp)]:save('coherent_%s_%d.csv'%(label,round(cut*100)),L)
    np.savez_compressed(D/('coherent_%d.npz'%round(cut*100)),vel=vel,times=T,berv=berv,expected=base,**paths)
if __name__=='__main__':
    for t in sys.argv[1:]:analyze(float(t))

