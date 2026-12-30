"""A conservative check of an exclusively photospheric displacement.

Compress the stellar data along the four independent linear orbital
columns at a clock taken from RVs. Do not fit a pole, a mass or a
luminosity relation to calibrate this check. Allow a *different* point
anywhere inside the stellar disk on every visit, including Hipparcos.
"""
from align import *
from scipy.optimize import lsq_linear,linprog
from scipy.special import gammaincc,gammainccinv
from scipy.linalg import svd
def rows(h,x,noise,fit):
    h.model=0
    D,y,C=h.design((np.log(np.array([noise,.08])/.006)/9.))
    ii=np.flatnonzero(h.data[:,7]==0)
    t,u,v,_,_,_,_,b,g,_,_=h.data[ii].T
    C=C[np.ix_(ii,ii)]
    z=D[ii,:h.extra]
    C=C+z@z.T
    A=D[ii,h.extra:];y=y[ii]
    # A-only fit with free position, proper motion, chromatic coefficient
    # and parallax. No B observations or shared distance information.
    use=[0,1,2,3,4,6]
    if fit=='quad':use.extend([11,12])
    if fit=='cubic':use.extend([11,12])
    if fit=='bound':C+=h.meta[5]**2*(A[:,11:13]@A[:,11:13].T)
    M=A[:,use]
    if fit=='cubic':M=np.c_[M,u*(t/Y)**3,v*(t/Y)**3]
    W=solve_triangular(np.linalg.cholesky(C),np.eye(len(y)),lower=True)
    U,vals,_=svd(W@M,full_matrices=True)
    rank=np.sum(vals>1.e-9*vals[0])
    P=U[:,rank:].T@W
    assert np.max(abs(P@M))<1.e-5
    p0=x[0]/(1.-vf.LB)
    xy=check.orbit(t,p0,x[1],(vf.tdb(ll.JD)-x[2])/x[0])[0]*g[:,None]
    X=np.column_stack((u[:,None]*xy,v[:,None]*xy))
    Q,s,V=svd(P@X,full_matrices=False)
    Q=Q[:,s>s[0]*1.e-10]
    H=Q.T@P
    assert np.max(abs(H@C@H.T-np.eye(len(H))))<1.e-6
    q=H@y
    # Each visit could have its own unconstrained spot geometry.
    # Even choose a fully asymmetric disk independently at every epoch.
    # For each radius also certify the primal answer by the dual bound.
    return M,P,y,rank,s,H,q,ii
def dist(y,H,r):
    if r==0.:return np.linalg.norm(y),0.
    ans=lsq_linear(H,y,bounds=(-r,r),method='bvls',tol=1.e-12,max_iter=2000)
    assert ans.success
    w=y-H@ans.x;upper=np.linalg.norm(w)
    u=w/max(upper,1.e-12)
    lower=max(0.,u@y-r*np.sum(abs(u@H)))
    assert upper-lower<1.e-6,(upper,lower)
    return lower,upper-lower
def model_radius(M,orb):
    # Reduce orbital motion by every free astrometric column. The
    # smallest remaining max |AL| is obtained by a linear program.
    q=M.shape[1]
    A=np.c_[np.vstack([M,-M]),-np.ones(2*len(orb))]
    sol=linprog(np.r_[np.zeros(q),1.],A_ub=A,b_ub=np.r_[orb,-orb],bounds=[(None,None)]*q+[(0.,None)],method='highs')
    assert sol.success and max(abs(orb-M@sol.x[:q]))<sol.fun+1.e-7
    return sol.fun
def test(frame):
    h=build('w14',frame)
    with np.load(vf.STORE/'orbit'/'w14_check_0.npz')as f:
        g=rl.Orb(vf.dataset('w14','check'))
        x=g.decode(f['z0'][None,:])[0]
    with np.load(vf.STORE/'aligned'/'w14_orbitacc_check_0.npz')as f:
        w=vf.norm(f['base']+f['keep'][:,0]);o=f['z'][:,2:9]
        pp=f['keep'][:,1]
        ii=np.minimum(len(w)-1,np.searchsorted(np.cumsum(w),(np.arange(128)+.5)/128.))
        pred=[]
        t,u,v,_,_,_,_,b,d,_,_=h.data.T
        for i in ii:
            X=check.orbit(t,*o[i,:3])[0]@check.matrix(o[i]).T
            pred.append((u*X[:,0]+v*X[:,1])*d*pp[i])
    output=[]
    for mode in ['bound','quad','cubic']:
        for noise in [.010,.030,.060,.120]:
            M,P,y,rank,s,H,q,ind=rows(h,x,noise,mode)
            if noise==.010:
                geom=np.array([model_radius(M,a[ind])for a in pred])
                stats=np.quantile(geom,[.05,.50,.95])
            obs=P@y
            row=dict(frame=frame,base=mode,jitter=noise,n=len(ind),hip=h.ng-h.nGaia,columns=rank,df=len(H),svmin=min(s),svmax=max(s),
                     clock=x[0],ecc=x[1],tp=x[2],geometry05=stats[0],geometry50=stats[1],geometry95=stats[2],
                     rms=np.sqrt((obs@obs-q@q)/(len(obs)-len(q))))
            # Radius needed for the compressed data to fall within the
            # 95% and 99% Gaussian noise balls. These are bounds on an
            # asymmetric light contribution, not spot covering factors.
            for level in [95,99]:
                target=np.sqrt(2.*gammainccinv(len(q)*.5,1.-.01*level))
                low=0.;hi=.30
                for step in range(19):
                    z0=.5*(low+hi)
                    if dist(q,H,z0)[0]>target:low=z0
                    else:hi=z0
                row['required_mas'+str(level)]=low
                row['fraction'+str(level)]=low/(.84*.00465046726*25.5)
            for rad in [0.,.084,.21,.42,.66,.84,1.,1.5]:
                theta=rad*.00465046726*25.50
                z,err=dist(q,H,theta)
                # Under the entire bounded null set the distance cannot
                # exceed the norm of the actual projected noise vector.
                output.append(dict(**row,radius=rad,mas=theta,distance=z,gap=err,p_bound=gammaincc(.5*len(q),.5*z*z)))
    folder=vf.OUT/('diskbound'if 'bound' in sys.argv else 'disk');folder.mkdir(parents=True,exist_ok=True)
    vf.save(folder/(frame+'.csv'),output)
    for r in output:
        if r['radius']==.84 and r['jitter']==.03:print(r,flush=True)
if __name__=='__main__':
    a=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    test(sys.argv[1].split(',')[a])

