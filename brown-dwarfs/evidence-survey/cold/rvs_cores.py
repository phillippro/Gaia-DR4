"""Allow the Ca triplet cores to fill independently of photospheric absorption.

Analytic integration of signed line-core coefficients under zero-centered
Gaussian priors. The instrumental width is included in the observed sigmas.
Every fit uses exactly the same pixels and the same continuum projection
as the corresponding absorption-only run. Scores use a common velocity
prior on a finite grid with the same rotational broadening alternatives.
"""
from rvs_pixel import *
def family(key,ref,weight,sel,offset,scale):
    v,hg,B0,R,X,s,rho=per_visit(key,ref,'all',weight,sel)
    _,y,e,m=data(key,sel)
    WID=np.array([10.,14.,19.,26.,37.])
    H,N,J=B0.shape
    B=np.empty((len(WID),H,N,J))
    assert len(set(p.tobytes()for p in m))<6
    tags=dict(key=key,ref=ref,weight=weight,filt=sel,offset=offset,scale=scale)
    label=f'{key}_{ref}_{weight}_{sel}_{offset:g}_{scale:g}'
    depth=[];checks=0.;width_out=[]
    # Basis is for a full shift of the star, with or without an empirical
    # offset of all chromospheric cores relative to the metal lines.
    for mask in dict.fromkeys(p.tobytes()for p in m):
        I=np.frombuffer(mask,dtype=bool)
        ix=np.flatnonzero((m==I[None]).all(axis=1))
        r=np.r_[0.,rho*(np.diff(np.where(I)[0])==1)]
        def whiten(t):
            z=t[...,I]
            return (z-r*np.roll(z,1,axis=-1))/np.sqrt(1.-r*r)
        Q=np.linalg.qr(whiten(np.polynomial.legendre.legvander((W-858.)/12.,4).T).T)[0]
        def proj(t):
            y=whiten(t);return y-(y@Q)@Q.T
        Z=proj(y[ix])
        T0=np.stack([proj(template(ref,h,v)) for h in hg])
        tt=np.einsum('hjk,hjk->hj',T0,T0)
        yt=np.einsum('ik,hjk->hij',Z,T0,optimize=True)
        for n,bw in enumerate(WID):
            F0=C*(W[None,None,:]/CA[:,None,None]-1.)-(v[None,:,None]+offset)
            A=proj(np.exp(-.5*(F0/bw)**2)).transpose(1,0,2)
            aa=np.einsum('jlk,jtk->jlt',A,A)
            ya=np.einsum('ik,jlk->ijl',Z,A,optimize=True)
            ta=np.einsum('hjk,jlk->hjl',T0,A)
            for k,i in enumerate(ix):
                w=s[i]**-2
                prior=1./scale**2
                G=aa*w+prior*np.eye(3)[None,:,:]
                inv=np.linalg.inv(G)
                u=ya[k]*w
                v0=np.einsum('jkl,jl->jk',inv,u)
                t0=np.einsum('jkl,hjl->hjk',inv,ta*w)
                shift=.5*np.sum(v0*u,axis=1)-.5*np.linalg.slogdet(G/prior)[1]
                b=w*(yt[:,k]-np.einsum('jk,hjk->hj',v0,ta))
                a=w*(tt-np.einsum('hjk,hjk->hj',t0,ta))
                assert np.min(a)>0.
                B[n,:,i]=margin(b,a)+shift
                checks=max(checks,np.max(abs(B0[:,i]-margin(w*yt[:,k],w*tt))))
    assert checks<1.e-5,checks
    # Equal prior mass per width, per broadening and per velocity node.
    for n,bw in enumerate(WID):
        stat,rows=joint(v,hg,B[n],R)
        width_out.append(dict(**tags,width=bw,**stat))
    summary,visit=joint(v,np.tile(hg,len(WID)),B.reshape(len(WID)*H,N,J),R)
    before,_=joint(v,hg,B0,R)
    n,p,j=np.unravel_index(B.sum(2).argmax(),(len(WID),H,J))
    summary.update(width=WID[n],absorption=before['log0'],improve=summary['log0']-before['log0'],identity=checks)
    E=np.exp(-.5*((C*(W[None,:]/CA[:,None]-1.)-(v[j]+offset))/WID[n])**2)
    # Independent solve at the modal profile, including determinant.
    for k,u in enumerate(R):
        I=m[k];rr=np.r_[0.,rho*(np.diff(np.where(I)[0])==1)]
        def wh(q):
            a=q[...,I]
            return (a-np.roll(a,1,axis=-1)*rr)/np.sqrt(1.-rr**2)/s[k]
        Q=np.linalg.qr(wh(np.polynomial.legendre.legvander((W-858.)/12.,4).T).T)[0]
        def project(a):
            q=wh(a);return q-(q@Q)@Q.T
        z=project(y[k]);D0=project(np.vstack((template(ref,hg[p],v[j:j+1]),E)))
        prior=np.diag(1./np.array([.55,scale,scale,scale])**2)
        ave=np.array([1.,0.,0.,0.])
        A=prior+D0@D0.T;C0=np.linalg.inv(A);b=prior@ave+D0@z
        mean=C0@b
        d=np.sqrt(np.diag(C0))
        value=.5*(mean@b-ave@prior@ave+np.linalg.slogdet(prior)[1]-np.linalg.slogdet(A)[1])+log_ndtr(mean[0]/d[0])-log_ndtr(1./.55)
        assert abs(value-B[n,p,k,j])<1e-6
        depth.append(dict(**tags,idx=k,tid=u['tid'],time=u['BJD_TDB'],v=v[j],h=hg[p],width=WID[n],snr=u['snr'],
                   alpha=mean[0],ea=d[0],ca1=mean[1],ca2=mean[2],ca3=mean[3],e1=d[1],e2=d[2],e3=d[3],check=abs(value-B[n,p,k,j])))
    OUT1=F/'cores';OUT1.mkdir(exist_ok=True)
    save(OUT1/f'main_{label}.csv',[dict(**tags,**summary)])
    save(OUT1/f'visit_{label}.csv',[dict(**tags,**r)for r in visit])
    save(OUT1/f'width_{label}.csv',width_out)
    save(OUT1/f'depth_{label}.csv',depth)
    np.savez_compressed(CACHE/f'core_{label}.npz',v=v,h=hg,L=B,w=WID,id=np.array([int(r['tid'])for r in R]))
    print(label,*(round(summary[q],3)for q in 'v50 v05 v95 improve hmax width spread vary s32 pipe_minus_mode'.split()),flush=True)
if __name__=='__main__':
    n=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    key,ref,weight,sel,off,scl=sys.argv[1].split(',')[n].split(':')
    family(key,ref,weight,sel,float(off),float(scl))
