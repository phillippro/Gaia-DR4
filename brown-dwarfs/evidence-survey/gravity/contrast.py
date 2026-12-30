"""Conditional search for a SECOND luminous point source near B.

This tests *fringe contrast*, with no assumed mass-luminosity law. Data are the
same integrations as used for astrometry. A score or calibration derived here
must never multiply a visit likelihood. Both coordinates, colour and amplitude
of B project out to first order, along with the complex stellar leakage per
baseline and DIT. Exclude the unresolved centre. Test residual correlations
by wild sign flips in blocks and repeat recovery with injected fringes. The
calibration is a noise assumption and is not a guarantee of exchangeability.
"""
from astrometric import *
from raw_null import vector,getfit
from scipy.special import jv
from itertools import product
from collections import defaultdict
def cartesian(radius):
    # Independent trials span 12 equally spaced position angles per radius.
    rho=np.repeat(np.array([1.5,2.,3.,4.,6.,8.,10.,12.,14.]),12)
    phi=np.tile(TAU*np.arange(12)/12.,9)+np.arange(len(rho))//12*.071+.037
    return np.c_[rho*np.sin(phi),rho*np.cos(phi)],rho
def grid(radius=15.,step=.5):
    axis=np.arange(-radius,radius+step/2.,step)
    x,y=np.meshgrid(axis,axis)
    k=(np.hypot(x,y)>=1.5)&(np.hypot(x,y)<=radius)
    return np.c_[x[k],y[k]]
def templates(r,center,amp,points,rank=25):
    # Separate the high-frequency carrier. For each baseline evaluate
    # exp(-i k*(nu-1)) by the Bessel expansion on -K<=k<=K. Verify the
    # resulting projected columns against direct complex exponentials.
    a,b,d,e=r.H
    z=r.L*np.exp(-1j*(r.uv@center)*r.nu)*amp
    Z=np.r_[(a-1j*b)*z,(d-1j*e)*z]
    nu=np.tile(r.nu,2);k=points@r.uv;K=max(1.,abs(k).max()*1.0001)
    # Need enough orders for larger baselines in K.
    rank=max(rank,int(2*K*np.max(abs(nu-1.)))+16)
    j=np.arange(rank)
    t=(-1j)**j;t[1:]*=2.
    H=Z[:,None]*(jv(j[None,:],K*(nu[:,None]-1.))*t[None,:])
    H=np.c_[H.real,H.imag];H-=r.Q@(r.Q.T@H)
    v=np.polynomial.chebyshev.chebvander(k/K,rank-1)
    V=np.ascontiguousarray(np.c_[v*np.cos(k[:,None]),v*np.sin(k[:,None])])
    X=np.column_stack([Z.real,(Z*(nu-1.)).real]+[(Z*(-1j*nu*u)).real for u in r.uv])
    X-=r.Q@(r.Q.T@X)
    return V,H,X
def sign_blocks(dits,score,level):
    group=dits.copy()
    if level=='file':group[:,1]=0
    if level=='pair':group[:,1]//=2
    if level=='parity':group[:,1]%=2
    keys,g=np.unique(group,axis=0,return_inverse=True)
    return np.eye(len(keys))[g.ravel()].T@score
def accumulate(s,center,amp,points,ni,fit='file',checks=True):
    order=dits=np.unique(np.c_[s.files,s.dits],axis=0)
    index={tuple(x):i for i,x in enumerate(order)}
    n=len(points);diag=np.zeros(n);response=np.zeros((n,ni));Y=np.zeros((len(dits),n))
    # Within-file offsets and slopes are nuisance parameters. Parity is a
    # second projection that absorbs the odd/even phase displacement.
    ids=[(int(f),int(i%2) if fit=='parity' else 0) for f,i in dits]
    if fit=='common':ids=[(0,0)]*len(ids)
    q=np.array([0,1,n//2,n-3,n-1]);dim=4
    G=np.zeros((len(dits),dim,dim));L=np.zeros((len(dits),n,dim))
    yx=np.zeros((len(dits),dim));Z=np.zeros(len(dits));df=0
    direct=defaultdict(list);err=0.
    for r,c in zip(s.r,amp):
        if c<=0.:continue
        it=index[(r.file,r.dit)]
        V,H,X=templates(r,center,c,points)
        d=np.sum((V@(H.T@H))*V,axis=1)
        diag+=d
        response+=V@((H.T@H)@V[-ni:].T)
        Y[it]+=V@(H.T@r.y)
        Z[it]+=r.y@r.y
        G[it]+=X.T@X;L[it]+=V@(H.T@X)
        yx[it]+=X.T@r.y;df+=len(r.y)-r.Q.shape[1]
        if checks:
            raw=c*np.column_stack([vector(r,center+p) for p in points[q]])
            err=max(err,norm(raw-H@V[q].T)/norm(raw))
            direct[ids[it]].append((raw,X,r.y))
    # Residualize numerator and templates separately before block weights.
    # Sum of the per-block score is the full projected score.
    coeffs=[];dchi=0.
    for key in sorted(set(ids)):
        ix=np.flatnonzero([k==key for k in ids])
        A=L[ix].sum(0);F=G[ix].sum(0);b=yx[ix].sum(0)
        if F[0,0]==0:continue
        assert np.linalg.cond(F)<1.e10,(key,F)
        theta=np.linalg.solve(F,b);P=np.linalg.solve(F,A.T)
        Y[ix]-=np.einsum('bnk,k->bn',L[ix],theta)+(yx[ix]-G[ix]@theta)@P
        diag-=np.einsum('ij,ji->i',A,P)
        response-=A@P[:,-ni:]
        dchi+=theta@b;df-=len(b);coeffs.append(theta)
    dense_y=np.zeros(len(q));dense_v=dense_y.copy()
    if checks:
        assert err<1.e-8,err
        for items in direct.values():
            h,x,y=[np.concatenate(a) for a in zip(*items)]
            Q=np.linalg.qr(x,mode='reduced')[0]
            h=h-Q@(Q.T@h)
            dense_y+=h.T@y;dense_v+=(h*h).sum(0)
        np.testing.assert_allclose(Y.sum(0)[q],dense_y,atol=1.e-6,rtol=2.e-8)
        np.testing.assert_allclose(diag[q],dense_v,atol=1.e-6,rtol=2.e-8)
    assert min(diag)>0.
    np.testing.assert_allclose(diag[-ni:],np.diag(response[-ni:]),rtol=1.e-7)
    return dict(dits=dits,V=diag,score=Y,R=response,noise=(Z.sum()-dchi)/df,df=df,
      maxerr=err,fit=np.array(coeffs))
def estimate(base):
    # The tangent displacement is only a diagnostic of the quality of
    # the single-source expansion point.
    c=base['fit']
    return np.hypot(c[:,2],c[:,3])/np.maximum(c[:,0],.001)
def threshold(s,q=.99):
    return np.sort(s)[min(len(s)-1,int(np.ceil((len(s)+1)*q))-1)]
def randomize(row,d,field,rho,rng,level,n=4096,save_maps=False):
    g=len(field);v=d['V'][:g];y=d['score'][:,:g];noise=d['noise']
    z=y.sum(0)/np.sqrt(v*noise);fit=z*np.sqrt(noise/v)
    j=z.argmax()
    blocks=sign_blocks(d['dits'],y,level)/np.sqrt(v*noise)
    k=len(blocks)
    exact=k<=12
    if exact:
        signs=np.array(list(product([-1.,1.],repeat=k)))
        z0=signs@blocks
        T=threshold(z0.max(1))
        # Include the identity; protect ties on summation.
        pv=np.mean(z0.max(1)>=z[j]-1.e-7)
        simulations=z0
        validation=float('nan')
    else:
        signs=2*rng.integers(2,size=(2*n,k))-1
        values=signs@blocks
        T=threshold(values[:n].max(1));simulations=values[n:]
        validation=np.mean(simulations.max(1)>T)
        pv=(1+sum(values.max(1)>=z[j]-1.e-7))/(2*n+1.)
    a=dict(**row,level=level,nblocks=k,threshold=T,exact=int(exact),validation=validation,
           global_tail=pv,trials=len(signs),peak=z[j],dE=field[j,0],dN=field[j,1],
           contrast=fit[j],positive_blocks=sum(blocks[:,j]>0),point_sigma=np.sqrt(noise/v[j]),
           block_sd=np.std(blocks[:,j])*np.sqrt(k),n_grid=len(field))
    extra=dict(offsets=field,score=z,contrast=fit,formal=np.sqrt(noise/v),blockdev=np.sqrt((blocks**2).sum(0)))
    return a,simulations,T,extra
def inject(rng,row,d,field,probes,rho,samp,T,nrep):
    g=len(field);signal=d['R'][:g]/np.sqrt(d['V'][:g,None]*d['noise'])
    rows=[]
    # One planet, unknown position in the complete search. Quoted values
    # refer to coherent flux within the fiber, with stellar leakage removed.
    for I,r in enumerate(np.unique(rho)):
        ix=np.where(rho==r)[0];den=len(ix)*nrep
        for ratio0 in [.003,.01,.03,.05,.10,.20,.30]:
            ok=det=0
            for i in ix:
                z=samp[rng.integers(len(samp),size=nrep)]+signal[:,i]*ratio0
                jj=z.argmax(1);high=z[np.arange(nrep),jj]>T
                sep=norm(field[jj]-probes[i],axis=1)
                ok+=sum(high&(sep<=1.5));det+=sum(high)
            rows.append(dict(**row,ratio=ratio0,radius=r,trials=den,angles=len(ix),
                 threshold=T,detect=det/den,localize=ok/den))
    return rows
def run(hd,night,job,anchor,seed=520141):
    start=time.time();config=[(0,'file'),(0,'parity'),(4,'file'),(5,'file'),(6,'file'),(11,'file'),(0,'common'),(13,'file')]
    v,axis=config[job];label,s=model(hd,night,v)
    peak=s.local(anchor,margin=1.3)
    assert not peak['boundary']
    p=location(peak)
    amp=getfit(s,p)
    field=grid();probes,rho=cartesian(15.)
    rng=np.random.default_rng(seed+job*1709+int(''.join(x for x in night if x.isdigit())))
    a=accumulate(s,p,amp,np.vstack([field,probes]),len(probes),axis)
    shifts=estimate(a)
    row=dict(hd=hd,night=night,variant=label,case=axis,job=job,seed=seed,east=p[0],north=p[1],
        max_template_err=a['maxerr'],nrow=len(s.r),max_shift=max(shifts),noise=a['noise'],dof=a['df'])
    out=[];recovery=[];tag=night+'_%02d'%job
    for block in ('file','dit','pair','parity'):
        u,z,t,pan=randomize(row,a,field,rho,rng,block)
        out.append(u)
        print(block,u['threshold'],u['global_tail'],u['contrast'],u['dE'],u['dN'],time.time()-start,flush=True)
        if block=='pair':
            recovery.extend(inject(rng,dict(**row,block=block),a,field,probes,rho,z,t,96))
            np.savez_compressed(OUT/('contrast_'+tag+'.npz'),**pan,coefs=a['fit'])
    save('contrast_'+tag,out);save('inject_'+tag,recovery)
    print('finished',time.time()-start,flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]),np.array(sys.argv[4:6],float))
