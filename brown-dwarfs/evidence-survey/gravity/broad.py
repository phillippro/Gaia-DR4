"""Large-field check. Wide fringe maps are diagnostics, not astrometric likelihoods.

Profile leakage separately for each file. Use a fixed external wide orbit for
the *changes* in position on HD 13724. The 2022 exposure is scored separately.
"""
from additional_maps import lookup,refpos
from fringe import *
from itertools import combinations
orders=[4,5,6,3,0,1,2,7]
def grid(m,ref):
    center=ref.copy()
    x=np.arange(-80.,80.01,.40);y=x.copy()
    if m.key=='72946_60023':x=np.arange(-80.,160.01,.4)
    if m.key.startswith('13724'):center=np.array([-178.,216.])+ref-refpos('13724',60131.39697809258)
    return center[0]+x,center[1]+y
def field(m,ref,variants):
    x,y=grid(m,ref);X,Y=np.meshgrid(x,y);shape=X.shape
    X,Y=X.ravel(),Y.ravel()
    # Linear interpolation of each 1D baseline profile, only once per baseline.
    # Aggregate sufficient statistics for positive contrast per exposure.
    files,ii=np.unique(m.ids,return_inverse=True)
    vals=np.zeros((len(files),len(X)),np.float32)
    delay=np.zeros(len(X))
    for i in range(len(files)):
        a=np.zeros(len(X));b=a.copy()
        for j in np.where(ii==i)[0]:
            d=m.u[j]*X+m.v[j]*Y+m.shift[j]
            g=np.arange(d.min()-.012,d.max()+.024,.012)
            A=np.exp(1j*np.outer(g,m.k[j]))
            amp=A@(m.z[j]*m.w[j]);sig=m.tt[j]-(abs(A@(m.Q[j]*m.w[j,:,None]))**2).sum(1)
            c=np.interp(d,g,amp);v=np.interp(d,g,np.maximum(sig,1.e-8*m.tt[j]))
            a+=c.real;b+=v
            if variants:delay+=abs(c)**2/v
        vals[i]=np.maximum(a,0.)**2/np.maximum(b,1.e-20)
    return x,y,vals.reshape(len(files),*shape),delay.reshape(shape)
def ranks(x,y,z,k=10):
    j,i=np.where(z==maximum_filter(z,size=7));ix=np.argsort(-z[j,i])[:k]
    return np.c_[x[i[ix]],y[j[ix]],z[j[ix],i[ix]]]
def peaks(x,y,z,raw,ref,key,tag,mode):
    ps=ranks(x,y,z,14);out=[]
    for xy in ps:
        def value(r):return -raw(r)
        fit=minimize(value,xy[:2],method='L-BFGS-B',bounds=[(max(a-.65,v[0]),min(a+.65,v[-1])) for a,v in zip(xy,[x,y])],options={'ftol':1.e-11,'maxiter':28})
        u,v=fit.x;out.append(dict(key=key,variant=tag,mode=mode,east=u,north=v,score=-fit.fun,ref_e=ref[0],ref_n=ref[1],dist=np.linalg.norm(fit.x-ref)))
    out.sort(key=lambda r:-r['score'])
    for i,r in enumerate(out):r.update(rank=i+1,ratio=r['score']/max(out[0]['score'],1.e-10))
    return out
def run(ids=orders):
    store={};allrows=[];cross=[];freq=[]
    for i in ids:
        k,ref,d=lookup(i)
        store[i]=[]
        for j,cfg in enumerate(parts(k)):
            if j>0 and i not in (4,5,6,3):continue
            m=Score(k,d,cfg)
            x,y,a,b=field(m,ref,j==0);store[i].append((m,ref,x,y,a))
            for mode,z in [('file',a.sum(axis=0))]+([('delay',b)] if j==0 else []):
                rows=peaks(x,y,z,lambda q:m.score(mode,*m.raw(q)),ref,k,m.tag,mode)
                allrows.extend(rows)
                best=rows[0];pos=np.array([best['east'],best['north']])
                if mode=='file':
                    if len(a)>1:
                        loo=np.array([ranks(x,y,z-aa,1)[0,:2] for aa in a])
                        best.update(leave_file_near1p5=int((np.linalg.norm(loo-pos,axis=1)<1.5).sum()),n_file=len(a))
                    near=np.where(np.hypot(x[None,:]-ref[0],y[:,None]-ref[1])<5,z,0.)
                    best.update(max_near_prior5=near.max(),near_frac=near.max()/z.max())
                print(k,m.tag,mode,' '.join('%.3f'%c for c in [*pos,best['dist'],rows[1]['ratio']]),flush=True)
        save('broad_peaks',allrows)
        if i==3:track(store)
def track(store):
    rows=[];tests=[];counts=[]
    rng=np.random.default_rng(514209)
    origin=store[4][0][1]
    for j in range(6):
        x,y=store[4][j][2:4]
        for subset in [(4,5,6),(4,5),(4,6),(5,6),(3,4,5,6)]:
            units=[store[i][j] for i in subset]
            mats=[a for m,ref,xx,yy,a in units]
            label='+'.join(m.key.split('_')[-1] for m,ref,xx,yy,a in units)
            for m,ref,xx,yy,a in units:
                assert np.allclose(xx-x,ref[0]-origin[0]) and np.allclose(yy-y,ref[1]-origin[1])
            z=np.concatenate(mats).sum(axis=0)
            def cost(q):
                return sum(m.score('file',*m.raw(q+ref-origin)) for m,ref,xx,yy,a in units)
            peaks_group=peaks(x,y,z,cost,origin,label,m.tag,'shift')
            rows.extend(peaks_group)
            v=peaks_group[0];p=np.array([v['east'],v['north']])
            for i in (4,5,6,3):
                mm,ref,xx,yy,values=store[i][j];target=p+ref-origin
                z0=values.sum(axis=0)
                top=ranks(xx,yy,z0,100)
                d=np.linalg.norm(top[:,:2]-target,axis=1)
                rv=mm.score('file',*mm.raw(target));zz=np.where(np.hypot(xx[None,:]-target[0],yy[:,None]-target[1])<1.0,z0,0.)
                match=np.where(d<1.0)[0]
                tests.append(dict(fit=label,variant=m.tag,held=int(i not in subset),test=mm.key,pre_e=target[0],pre_n=target[1],
                       sep=d[0],score_at=rv,score_near1=zz.max(),score_peak=z0.max(),relative1=zz.max()/z0.max(),rank1=match[0]+1 if len(match) else ''))
            if j==0:
                # Stratified exposure resampling. Group identical bootstrap counts
                # before scoring. No independence assumption between baselines.
                A=np.concatenate(mats)
                u=np.concatenate([rng.multinomial(len(a),np.ones(len(a))/len(a),size=4096) for a in mats],axis=1)
                W,N=np.unique(u,axis=0,return_counts=True)
                vot=np.concatenate([np.argmax(w.astype(np.float32)@A.reshape(len(A),-1),axis=1) for w in np.array_split(W,1+len(W)//24)])
                b,c=np.unravel_index(vot,z.shape);r=np.hypot(x[c]-p[0],y[b]-p[1])
                loo=np.array([ranks(x,y,z-aa,1)[0,:2] for aa in A])
                counts.append(dict(fit=label,nfile=len(A),nconfig=len(W),east=p[0],north=p[1],ratio2=peaks_group[1]['ratio'],
                        same_1p5=np.average(r<1.5,weights=N),loo_near=int((np.linalg.norm(loo-p,axis=1)<1.5).sum())))
                if subset==(4,5,6):
                    np.savez_compressed(D/'broad_track.npz',x=x[::2],y=y[::2],maps=np.stack([a.sum(axis=0)[::2,::2] for a in mats]),origin=origin)
            if len(subset)==3:print('track',label,m.tag,p,peaks_group[1]['ratio'],flush=True)
    save('broad_combined',rows);save('broad_track',tests);save('broad_fractions',counts)
if __name__=='__main__':run()

