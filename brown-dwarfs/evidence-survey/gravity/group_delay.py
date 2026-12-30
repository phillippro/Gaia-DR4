"""Which HD 984 position survives a free carrier phase?

Change the phase model at the level of the six complex baselines, prior to
forming the map. All pixels still share a common east and north position.
Two real contrast coefficients per baseline and science exposure (or
per short block of integrations) remove arbitrary achromatic rotations.
Wavelength structure and the change in projected baseline still constrain
the delay. These diagnostic maxima do not supply evidence for an orbit.
"""
import os,sys,time
import numpy as np
import astrometric as uv
from split984 import data
from scipy.optimize import minimize
from scipy.ndimage import maximum_filter
from scipy.sparse import csr_matrix
from numpy.linalg import norm
def amplitude(V):
    a,b,c,d,e=V
    den=c*e-d*d
    if np.any((den<=0.)|(c<=0.)|(e<=0.)):raise ArithmeticError((np.min(den),np.min(c),np.min(e)))
    return np.stack([(e*a-d*b)/den,(c*b-d*a)/den])
def score(V):
    return (amplitude(V)*V[:2]).sum(axis=0)
def raw(r,x):
    # Two explicit real columns. This calculation has no interpolation
    # and forms the second column by rotating the input visibility.
    a,b,d,e=r.H;m=r.L*np.exp(-1j*(r.uv@x)*r.nu);p=np.stack([m,1j*m],axis=1)
    Y=np.r_[a[:,None]*p.real+b[:,None]*p.imag,d[:,None]*p.real+e[:,None]*p.imag]
    Z=Y-r.Q@(r.Q.T@Y)
    return Z,r.y
def packed(Z,y):
    G=Z.T@Z
    return np.r_[Z.T@y,G[0],G[1,1]]
def evals(r,P):
    delay=P@r.uv;carrier=np.exp(-1j*delay)
    N,B0,B2=np.moveaxis(r.curve(delay),-1,0)
    N*=delay*carrier
    B0=B0.real*delay**2;B2*=delay**2*carrier**2
    return np.stack([N.real,-N.imag,B0+B2.real,-B2.imag,B0-B2.real])
def calc(rows,P,sp):
    A=np.stack([evals(r,P) for r in rows])
    T=(sp@A.reshape(len(A),-1)).reshape(sp.shape[0],5,-1)
    return T.transpose(1,0,2)
def verify(rows,point,g):
    # The same coefficients solve all phases within a group. Check direct
    # least squares at arbitrary phase, and check exact recovery of a noiseless
    # signal with one independently rotated complex coefficient in each group.
    seed=np.random.default_rng(50429)
    val=[];sigma=[];norms=[];synth=[]
    for i in np.unique(g):
        m=np.flatnonzero(g==i)
        Z,y=zip(*(raw(rows[j],point) for j in m))
        Z=np.vstack(Z);y=np.concatenate(y)
        G=packed(Z,y);amp=amplitude(G)
        sol=np.linalg.lstsq(Z,y,rcond=None)[0]
        np.testing.assert_allclose(amp,sol,rtol=1.e-7,atol=1.e-11)
        theta=seed.uniform(-np.pi,np.pi)
        c,s=np.cos(theta),np.sin(theta)
        Q=Z@np.array([[c,-s],[s,c]])
        test=packed(Q,y)
        loss=score(G)
        val.append(loss);sigma.append(abs(loss-score(test))/max(1.,loss))
        w=seed.normal(size=2)
        t=Q@w
        synth.append(norm(amplitude(packed(Q,t))-w))
        norms.append(2.*y@(Z@sol)-norm(Z@sol)**2)
    np.testing.assert_allclose(val,norms,rtol=1.e-7,atol=1.e-8)
    return sum(val),max(sigma),max(synth)
def inputs(j,tag='984'):
    if tag=='206':
        night=['58681','58708','60491','60462','60428','60485'][j]
        q=uv.setup('h206',night)
        return q,uv.published('h206',night),night,10,np.mean([a['pos'] for a in q],axis=0),38.
    if j==4:
        q=uv.setup('984','59454')
        p=np.array([180.217973,176.664844])
        return q,p,'bright',10,np.array([209.,188.]),65.
    if j==5:
        q=uv.setup('984','59876')
        return q,uv.published('984','59876'),'published',10,np.mean([a['pos'] for a in q],axis=0),45.
    pred=uv.read(uv.OUT/'split984_prediction.csv')
    p=np.median([[float(r['E50']),float(r['N50'])] for r in pred if not r['host']],axis=0)
    lab='later' if j<2 else 'pair';pol=11+j%2
    q=data(pol,lab,'flux')
    return q,p,lab,pol,np.array([82.32,213.373]),79.
def run(i,tag='984'):
    z=time.time()
    m,j=divmod(i,6);degree,interval=[(4,1000),(4,8),(2,1000),(6,1000)][m]
    q,p,lab,pol,center,radius=inputs(j,tag)
    rows=uv.rows(q,degree=degree)
    files=np.array([r.file for r in rows])
    keys=np.array([(r.file,r.b,r.dit//interval) for r in rows])
    tags,g=np.unique(keys,axis=0,return_inverse=True);g=g.reshape(-1)
    sp=csr_matrix((np.ones(len(rows)),(g,np.arange(len(rows)))),shape=(len(tags),len(rows)))
    # Remove the common leakage column and factor the geometric delay
    # before computing the projected norm. Zero response at the exact
    # stellar position is excluded by the search region.
    for r in rows:r.spline(center,radius+2.,.12,True)
    assert max(abs(p-center))+1.<radius
    x=calc(rows,p[None,:],sp)
    check,rot,synt=verify(rows,p,g)
    err=abs(score(x).sum()-check)
    assert err<.05 and rot<1.e-6 and synt<1.e-6,(err,rot,synt)
    print('checked',i,lab,len(rows),len(tags),check,err,rot,synt,time.time()-z,flush=True)
    f=np.unique(files)
    masks={'all':np.ones(len(tags),bool)}
    for u in f:
        masks['only'+str(u)]=tags[:,0]==u
        masks['drop'+str(u)]=tags[:,0]!=u
    for u in range(6):masks['omit'+str(u)]=tags[:,1]!=u
    if len(f)>=2:
        masks['first']=tags[:,0]<np.median(f);masks['last']=tags[:,0]>=np.median(f)
    masks={k:v for k,v in masks.items() if np.any(v)}
    # The initial diagnostic used unconstrained local refinement at
    # the edge. Later checks clip local refinements to the search box.
    h=.78 if m else .55
    n=int(np.ceil(2*radius/h));h=2*radius/n
    u=(np.arange(n)+.5)*h-radius
    X,Y=np.meshgrid(u,u);P=center+np.c_[X.ravel(),Y.ravel()]
    D=np.empty((len(masks),len(P)))
    V=np.array(list(masks.values()),float)
    for start in range(0,len(P),640):
        end=min(start+640,len(P))
        D[:,start:end]=V@score(calc(rows,P[start:end],sp))
    S=D.reshape(len(masks),n,n)
    print('searched',i,n,time.time()-z,flush=True)
    def local(start,sel):
        # Restrict the local numerical work to these groups.
        which=sel[g]
        a=[r for r,b in zip(rows,which) if b];mat=sp[sel,:][:,which]
        def cost(x):
            t=calc(a,x[None,:],mat)
            return -score(t).sum()
        bounds=np.stack([start-1.2,start+1.2],axis=1)
        if m or tag!='984':bounds=np.clip(bounds,(center-radius)[:,None],(center+radius)[:,None])
        y=minimize(cost,start,method='L-BFGS-B',bounds=bounds,
                   options=dict(gtol=1.e-4,ftol=1.e-10,eps=2.e-5,maxiter=22))
        return y.x,-float(y.fun)
    out=[]
    for (test,sel),grid in zip(masks.items(),S):
        best=np.flatnonzero(grid==maximum_filter(grid,size=5))
        b=best[np.argsort(grid.flat[best])[::-1]];top=[]
        for y in b[:4 if test=='all' else 1]:
            pt,sc=local(P[y],sel)
            if top and min(norm(pt-point) for point,_ in top)<.8:continue
            top.append((pt,sc))
        top.sort(key=lambda v:-v[1])
        for rank,(pt,sc) in enumerate(top):
            val=score(x[:,sel]).sum()
            rec=dict(id=i,mode=lab,pol=pol,degree=degree,interval=interval,test=test,rank=rank+1,
                     groups=sum(sel),nrow=sum(sel[g]),n=n,step=h,east=pt[0],north=pt[1],gain=sc,
                     E=p[0],N=p[1],distance=norm(p-pt),at_ref=val,loss=sc-val,above=np.mean(grid>val),
                     error=err,rotation=rot,recovery=synt,room=radius-max(abs(pt-center)))
            if rank==0 and test=='all':
                gain,delta,noise=verify(rows,pt,g)
                assert abs(gain-sc)<.1,(sc,gain)
                rec.update(direct_error=abs(gain-sc),phase_error=delta,injection_error=noise)
                print('solution',rec,flush=True)
            out.append(rec)
    uv.save('delay%s_%02d'%(tag,i),out)
    print('done',time.time()-z,flush=True)
if __name__=='__main__':run(int(os.environ['SLURM_ARRAY_TASK_ID']),*sys.argv[1:])

