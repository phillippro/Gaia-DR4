"""Integrate a positive, possibly sinusoidally varying off-axis source.

Use a log-uniform fraction f of the reference light. The cosine and sine
coefficients are uniform within the radius-f disk. This requires the
second source to have non-negative flux at every phase. A static source
is allowed with the same fraction and location prior, and can coexist
with an independent small orbit and/or modulation of the central source.
"""
from window_scene import *
def residual(h,x,resp,g,beta,model):
    indices=np.array(dict(none=[],photo=[4,5],sky=[0,1,2,3],both=list(range(6)))[model],int)
    if not len(indices):return h,x,0.
    s=np.array([1.]*4+[.02,.02])[indices]
    G=g[np.ix_(indices,indices)]
    x0=(g@beta)[indices]
    W=(g@resp)[:,indices]
    inv=np.linalg.inv(G+np.diag(s**-2))
    z=.5*(x0@inv@x0-np.linalg.slogdet(np.eye(len(s))+s[:,None]*G*s[None,:])[1])
    H=h-(W.transpose(0,2,1)@inv@W)
    b=x-(W.transpose(0,2,1)@(inv@x0))
    assert np.min(np.linalg.eigvalsh(H))>=-1.e-6
    return H,b,z
def integrate(h,x,order,cap):
    # Integrate log baseline flux, fractional modulation radius squared
    # and phase angle. Constant and variable laws share the same f grid.
    n,m,k=order
    p,r=roots_legendre(n);F=.001*np.exp(np.log(cap/.001)*.5*(1.+p))
    a,b=roots_legendre(m);R=np.sqrt(.5*(1.+a))
    t=T*(np.arange(k)+.5)/k
    terms=np.column_stack([np.ones(m*k),np.outer(R,np.cos(t)).ravel(),np.outer(R,np.sin(t)).ravel()])
    wt=np.repeat(b*.5/k,k)
    q=terms.T
    v=(terms[:,:,None]*terms[:,None,:]).reshape((-1,9)).T
    L=logsumexp(x[:,0,None]*F-.5*h[:,0,0,None]*F**2+np.log(r*.5),axis=1)
    # Shape as flux x shell-angle. Stable even if the secondary is
    # strongly ruled out except at the very faint boundary.
    E=[];mass=[];amp=[]
    for i in range(0,len(x),64):
        a=x[i:i+64]@q
        b=h[i:i+64].reshape((-1,9))@v
        y=(a[:,:,None]-.5*b[:,:,None]*F)*F
        mx=y.max(axis=(1,2))
        y-=mx[:,None,None];np.exp(y,out=y)
        D=(y*(.5*r))@F;A=y@(.5*r)
        Z=A@wt
        E.append(mx+np.log(Z))
        mass.append((D@wt)/Z)
        amp.append((D@(wt*np.repeat(R,k)))/Z)
    return L,np.concatenate(E),np.concatenate(mass),np.concatenate(amp)
def logav(x):return logsumexp(x)-np.log(len(x))
def mean(x,v):return np.exp(x-logsumexp(x))@v
def experiment(folder,stage,case,steps,level,cap):
    t0=monotonic();path=WIN/folder
    with np.load(path/f'coeff_{case}_{steps}.npz')as tab:
        h,x,resp,d,angle,g,beta=(tab[a]for a in ['h','x','response','d','angle','gram','beta'])
    rec=vf.rd(path/f'raw_{case}_{steps}.csv')[0]
    assert len(d)==int(rec['steps'])*int(rec['angles'])
    # At unit modulation, the Frobenius norm upper-bounds the largest
    # singular value. Maximise that upper bound analytically over phase.
    bound=np.linalg.svd(resp[:,:4,1:],compute_uv=False)[:,0]
    static_bias=np.linalg.svd(resp[:,:4,0].reshape((-1,2,2)),compute_uv=False)[:,0]
    light=np.linalg.svd(resp[:,4:,1:],compute_uv=False)[:,0]
    norms=np.linalg.svd(resp[:,4:,1:],compute_uv=False)[:,1]
    order=[(36,7,20),(60,12,36),(96,20,56)][level]
    support=[(.5,400.),(.5,10.),(10.,40.),(40.,100.),(100.,200.),(200.,400.),(80.,300.)]
    models={};masses={};radi={};err=[]
    for mode,lab in [('none',''),('sky','_S'),('both','_SP'),('photo','_P')]:
        H,v,z=residual(h,x,resp,g,beta,mode)
        ref=dict(none=0.,sky=float(rec['sky']),photo=float(rec['photo']),both=float(rec['free']))[mode]
        err.append(abs(z-ref))
        u,w,mf,mc=integrate(H,v,order,cap)
        models['fixed'+lab]=u+z;models['variable'+lab]=w+z
        masses[mode]=mf;radi[mode]=mc
    assert max(err)<1.e-6,err
    groups=[]
    for lo,hi in support:
        k=(d>=lo)&(d<hi)
        base={l:logav(m[k])for l,m in models.items()}
        w=models['variable'][k]
        rec0=dict(case=case,level=level,steps=steps,angles=rec['angles'],cap=cap,lo=lo,hi=hi,n=k.sum(),**base,
               source=base['variable']-base['fixed'],vs_central=base['variable']-base['fixed_SP'],
               sky_after=base['variable_S']-base['variable'],after_core=base['fixed_SP']-base['fixed_P'],
               max_shift=bound[k].max(),med_shift=np.median(bound[k]),min_mod=float(rec['amp'])/bound[k].max(),
               max_alias=static_bias[k].max(),max_flux=light[k].max(),min_flux=norms[k].min(),
               mean_f=mean(w,masses['none'][k]),mean_mod=mean(w,radi['none'][k]),mean_sep=mean(w,d[k]),
               share=np.exp(logsumexp(w)-logsumexp(models['variable'])),check=max(err),sec=monotonic()-t0)
        groups.append(rec0)
    rings=[]
    for r in np.unique(d):
        mask=d==r
        rings.append(dict(case=case,level=level,steps=steps,cap=cap,separation=r,**{l:logav(m[mask])for l,m in models.items()},
                       flux=mean(models['variable'][mask],masses['none'][mask]),amplitude=mean(models['variable'][mask],radi['none'][mask]),
                       share=np.exp(logsumexp(models['variable'][mask])-logsumexp(models['variable'])),
                       max_shift=max(bound[mask]),min_light=min(norms[mask]),max_light=max(light[mask])))
    dest=WIN/stage;dest.mkdir(exist_ok=True)
    name=f'{case}_{steps}_{level}_{round(100*cap):02d}.csv'
    vf.save(dest/('scene_'+name),groups)
    vf.save(dest/('rings_'+name),rings)
    print(groups[0],flush=True)
if __name__=='__main__':
    folder,dest,cases,steps,levels,caps=sys.argv[1:7]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    M=cases.split(',');L=levels.split(',');C=caps.split(',')
    j,i=divmod(i,len(M));s,j=divmod(j,len(L))
    experiment(folder,dest,M[i],int(steps),int(L[j]),float(C[s]))
