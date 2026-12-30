"""Cluster resampling for per-DIT maps. Use the whole night on every search.
Each sampled integration keeps the six baselines and all wavelengths together.
Compare resampling within each exposure, sampling whole science files, nested
resampling, and pairs of consecutive integrations. Common calibration errors
do not randomize here. Reference variants in astrometric.py address that failure.
"""
from astrometric import *
from scipy.ndimage import maximum_filter
def weights(s,rng,mode,n):
    files=np.unique(s.files);nf=len(files)
    fm=np.ones((n,nf),int)
    if mode in ('file','nested'):
        fm=rng.multinomial(nf,np.ones(nf)/nf,size=n)
    W=np.zeros((n,len(s.r)))
    for k,file in enumerate(files):
        g=np.where(s.files==file)[0]
        ids,inv=np.unique(s.dits[g],return_inverse=True)
        m=len(ids);inv=inv.ravel()
        if mode=='file':
            w=np.repeat(fm[:,k,None],m,1)
        elif mode=='block':
            # Stationary length-two blocks with circular end convention.
            w=rng.multinomial(m//2,np.ones(m)/m,size=n)
            w+=np.roll(w,1,axis=1)
            if m%2:w+=rng.multinomial(1,np.ones(m)/m,size=n)
        elif mode=='sign':
            w=rng.choice([-1.,1.],size=(n,m))
        else:
            assert mode in ('dit','nested')
            w=np.array([rng.multinomial(int(a)*m,np.ones(m)/m) for a in fm[:,k]])
        W[:,g]=w[:,inv]
    assert np.all(np.any(W!=0.,axis=1))
    return W
def get_grid(s,step=.38):
    axis=np.linspace(-s.radius,s.radius,2*int(np.ceil(s.radius/step))+1)
    points=np.stack(np.meshgrid(axis,axis),axis=-1).reshape(-1,2)+s.origin
    # Collapse the six baselines only after the model has been whitened.
    key,idx,inv=np.unique(s.files*10000+s.dits,return_index=True,return_inverse=True)
    M=np.eye(len(key))[inv.ravel()].T
    Z=np.empty((len(key),2,len(points)))
    for j in range(0,len(points),1100):
        if s.kernel is not None:
            Z[:,:,j:j+1100]=s.kernel.values(points[j:j+1100],inv.ravel())
        else:
            x=s.terms(points[j:j+1100])
            Z[:,:,j:j+1100]=np.tensordot(M,x,axes=1)
    return axis,points,Z,idx
def candidates(s,maps,W,num=4,null=False):
    axis,points,Z,idx=maps
    F=s.files[idx];ids=np.unique(F);out=[]
    assert np.array_equal(s.labels,ids)
    n=len(axis)
    for j in range(0,len(W),20):
        w=W[j:j+20,idx];a=0.
        for f in ids:
            take=F==f
            b=w[:,take]
            top=b@Z[take,0]
            if null:
                down=Z[take,1].sum(0)[None,:]
            else:down=b@Z[take,1]
            a+=np.maximum(top,0.)**2/np.maximum(down,1.e-16)
        a=a.reshape(-1,n,n)
        good=(a==maximum_filter(a,size=(1,5,5),mode='nearest'))&(a>0.)
        for row,test in zip(a,good):
            ix=np.nonzero(test.ravel())[0]
            assert len(ix)>=num
            out.append(points[ix[np.argsort(-row.ravel()[ix])[:num]]])
    return np.array(out)
def paired(s,pos,w,null=False):
    # Evaluate a different point pattern and different weights for each draw.
    if s.kernel is not None:
        assert null or np.all(w>=0)
        a,b=s.kernel.values(pos,'main',w).swapaxes(0,1)
        return (np.maximum(a,0.)**2/np.maximum(b,1.e-16)).sum(0)
    wd=abs(w) if null else w
    sc=np.zeros(pos.shape[:-1])
    for g in np.unique(s.groups):
        a=b=0.
        for j in np.where(s.groups==g)[0]:
            u,v=s.r[j].interp(pos)
            a=a+u*w[:,j,None]
            b=b+v*wd[:,j,None]
        sc+=np.maximum(a,0.)**2/np.maximum(b,1.e-16)
    return sc
def batch(s,start,w,null=False):
    # Damped Newton ascent, keeping all top aliases from the full map.
    pos=start.copy()
    dr=.003
    stencil=dr*np.array([[0.,0.],[1,0],[0,1],[-1,0],[0,-1],[1,1],[-1,1],[-1,-1],[1,-1]])
    for it in range(9):
        x=pos[:,:,None,:]+stencil
        y=paired(s,x.reshape(len(w),-1,2),w,null).reshape(x.shape[:-1])
        c,xe,yn,xw,ys,ne,nw,sw,se=np.moveaxis(y,-1,0)
        a=(2*c-xe-xw)/dr**2;b=(2*c-yn-ys)/dr**2;t=(nw+se-ne-sw)/(4*dr**2)
        u=(xe-xw)/(2*dr);v=(yn-ys)/(2*dr)
        # Lift small or negative curvature only at the starting grid points.
        lam=.5*(a+b-np.hypot(a-b,2.*t))
        ridge=np.maximum(0.,.08*(abs(a)+abs(b))-lam) if it<3 else np.maximum(0.,-lam+1.e-6)
        a+=ridge;b+=ridge
        det=np.maximum(a*b-t*t,1.e-12)
        dx=np.stack([(b*u-t*v)/det,(a*v-t*u)/det],axis=-1)
        dx/=np.maximum(1.,norm(dx,axis=-1,keepdims=True)/.29)
        pos=np.clip(pos+dx,start-.9,start+.9)
        if np.max(abs(dx))<5.e-6:break
    score=paired(s,pos,w,null)
    k=np.argmax(score,axis=1);i=np.arange(len(k))
    local=pos[i,k]
    gain=score[i,k];gap=score[i,k]-np.sort(score,axis=1)[:,-2]
    boundary=np.max(abs(local-start[i,k]),axis=1)>.895
    return local,gain,gap,boundary,k
def run(hd,night,task,n,ids=None):
    t=time.time()
    v=int(task)//4
    mode=('dit','file','block','nested')[int(task)%4]
    variant=[0,1,5,6,11,4,13][v]
    label,s=model(hd,night,variant,subset=ids)
    if ids is not None: label="pilot_"+label
    rng=np.random.default_rng(92003+int(night[:5])*113+int(task)+50000*(hd=='206c'))
    pub=published(hd,night)
    W=weights(s,rng,mode,n)
    W=np.vstack((np.ones(len(s.r)),W))
    reduced,inv=np.unique(W,axis=0,return_inverse=True)
    print(hd,night,label,mode,len(s.r),n,len(reduced),flush=True)
    maps=get_grid(s)
    starts=candidates(s,maps,reduced,num=5)
    del maps
    pos,gains,gaps,edge,k=batch(s,starts,reduced)
    cross=[]
    for j in np.unique(np.r_[inv.ravel()[0],np.arange(min(8,len(reduced)))]):
        exact=s.exact(pos[j],reduced[j])
        test=s.local(starts[j,k[j]],reduced[j],margin=.9)
        cross.append([abs(gains[j]-exact),abs(gains[j]-test['gain']),norm(pos[j]-location(test))])
    err=np.max(cross,0)
    print('check at direct and optimizer',err,flush=True)
    assert err[0]<.30 and err[1]<.05 and err[2]<.02,err
    ids=inv.ravel()
    delta=norm(pos-pos[ids[0]],axis=1)
    print('best',pos[ids[0]],'gain',gains[ids[0]],'same fraction',np.mean(delta[ids[1:]]<1.),
          'sigma',np.std(pos[ids],0),'time',time.time()-t,flush=True)
    out=[]
    for j,i in enumerate(ids):
        row=dict(hd=hd,night=night,mode=mode,variant=label,draw=j,east=pos[i,0],north=pos[i,1],
                 gain=gains[i],gap=gaps[i],edge=int(edge[i]),grid_choice=k[i],distance=delta[i])
        if pub is not None:row.update(to_public=norm(pos[i]-pub))
        out.append(row)
    save('draws_%s_%s_%s'%(night,label,mode),out)
    save('checks_%s_%s_%s'%(night,label,mode),[dict(hd=hd,night=night,mode=mode,variant=label,n=n,
         n_unique=len(reduced),direct=err[0],local_gain=err[1],local_mas=err[2],edge=int(edge[ids].sum()))])
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4] or '1024'),[int(i) for i in sys.argv[5:]] or None)
