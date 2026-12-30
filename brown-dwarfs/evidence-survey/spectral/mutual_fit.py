"""Exploratory dynamical refit of the archived CD-35 2722 B velocities.

A multi-start search for possible solutions at specified orientations,
not a nested evidence calculation. The 23 published measurements are
used alone. Do not add these likelihoods to the 22-night profile fits.
"""
from mutual_archive import *
from scipy.stats import qmc
from scipy.integrate import solve_ivp
from functools import lru_cache
from scipy.optimize import OptimizeResult
base=H/'mutual'/'fits'
sigma=np.hypot(sig,p['Jitter 1'])
def encode(x):
    P,K,f,e,w=convert(x)
    return np.array([P[0],K[0],(f[0]+w[0])%TAU,P[1],K[1],(f[1]+w[1])%TAU,
                    e[0]*np.sin(w[0]),e[0]*np.cos(w[0]),e[1]*np.sin(w[1]),e[1]*np.cos(w[1])])
def decode(u):
    y=np.zeros((2,5));y[:,:3]=u[:6].reshape(2,3)
    for i in range((len(u)-6)//2):
        h,k=u[6+2*i:8+2*i];e=math.hypot(h,k)
        if e>0.:
            y[i,2]-=math.atan2(h,k)
            y[i,3:]=np.array([h,k])/np.sqrt(e)
    return y
import math
def phys(b,ci,kind):
    return (b,ci,-ci if kind=='retro' else ci,
            np.pi if kind=='retro' else np.pi/2 if kind=='cross' else 0.)
def forward(x,q,t=tt,eps=1.e-8):
    s,z=initial(x,*q,epsilon=eps)
    s.exit_min_distance=.00105;s.exit_max_distance=20.*z['a_out']
    rv=np.empty(len(t));star=s.particles[0]
    try:
        for i,f in enumerate(t):
            if i:s.integrate(f)
            rv[i]=star.vz*(AU/86400.)
    except (rebound.Escape,rebound.Encounter):return None
    return rv
def residual(u,q,t=tt,data=obs,err=sigma,mask=None):
    x=decode(u)
    pred=kep(x,t) if q is None else forward(x,q,t)
    if pred is None:return np.full(len(t) if mask is None else np.sum(mask),1.e4)
    if mask is not None:pred=pred[mask];data=data[mask];err=err[mask]
    r=pred-data;w=err**-2
    return (r-w@r/w.sum())/err
lo=np.array([150.,40.,-20.,60.,5.,-20.,-.38,-.38,-.25,-.25])
hi=np.array([200.,480.,20.,120.,250.,20.,.38,.38,.25,.25])
sc=np.array([2.,30.,.25,2.,25.,.30,.07,.07,.05,.05])
def fit(v,q,n=120,mask=None):
    a=len(v)
    def fn(u):return residual(u,q,mask=mask)
    return least_squares(fn,v,bounds=(lo[:a],hi[:a]),x_scale=sc[:a],
           max_nfev=n,ftol=1.e-7,xtol=1.e-8,gtol=1.e-6,diff_step=8.e-7)
@lru_cache(None)
def kinematic():
    z=encode(x0)[:6];a=[]
    for j in range(3):
        y=fit(z,None);a.append(y);z=np.r_[y.x,0.,0.]
    return a
def start(i):
    if i==0:return encode(x0)[:6]
    if i==1:return kinematic()[0].x.copy()
    u=qmc.Sobol(6,scramble=True,seed=1330892).random_base2(8)[i-2]
    dx=np.array([8.,75.,.85,6.,60.,1.30])
    a=encode(x0)[:6]+(2.*u-1.)*dx
    if i%2==1:
        # Keep mean longitudes near a kinematic solution near the
        # center of the observed span while varying the two periods.
        w=encode(x0)[:6]
        a[[2,5]]+=TAU*np.median(tt)*(1./w[[0,3]]-1./a[[0,3]])
    return np.clip(a,lo[:6]+1.e-3,hi[:6]-1.e-3)
def pars(tag):
    kind,b,i=tag.split('_')
    return phys(float(b),np.cos(np.radians(float(i))),kind)
def solve(tag,i,niter=100,depth=3):
    q=None if tag.startswith('kep_') else pars(tag)
    seed=start(i)
    x=seed.copy();rows=[]
    for j in range(depth):
        label=['CC','EC','EE'][j];tic=time.time()
        if i==0 and j==2:
            ori=fit(encode(x0),q,niter)
            alt=fit(x,q,niter)
            y=ori if ori.cost<alt.cost else alt
        else:y=fit(x,q,niter)
        x=y.x
        if y.cost>1.e8:break
        r=2*y.cost
        a=decode(x);P,K,f,e,w=convert(a)
        m=dict(tag=tag,trial=i,model=label,nvar=len(x)+1,nobs=len(obs),Pout=P[0],Pin=P[1],Kout=K[0],
                  Kin=K[1],eout=e[0],ein=e[1],chi=r,calls=y.nfev,status=y.status,time=time.time()-tic,
                  boundary=int(np.any(np.abs(y.active_mask)>0)),**{'u%d'%k:v for k,v in enumerate(x)})
        if q is not None:
            z,xx,rr=evolve(a,*q,yr=0,epsilon=1.e-10,details=True)
            m.update(z)
            m['check']=abs(z['nbody_chi']-r)
            m['accurate']=int(m['check']<.005)
        else:m.update(accurate=1,check=abs(chi(kep(a))[0]-r))
        rows.append(m)
        x=np.r_[x,0.,0.]
    return rows
def independent(x,q):
    # Separate high-order explicit ODE in Cartesian coordinates, after
    # the same Jacobi initialization, during the measurement window.
    s,_=initial(x,*q);m=np.array([u.m for u in s.particles])
    def rhs(t,u):
        r=u.reshape(3,6)
        delta=r[None,:,:3]-r[:,None,:3]
        a=(np.sum(delta**2,axis=2)+np.eye(3))**(-1.5)*m[None,:]
        return np.c_[r[:,3:],G*np.einsum('ij,ijk->ik',a,delta)].ravel()
    y=np.r_[[v.xyz+v.vxyz for v in s.particles]].ravel()
    z=solve_ivp(rhs,(0.,tt[-1]),y,t_eval=tt,method='DOP853',atol=1.e-15,rtol=2.e-12)
    assert z.success
    return z.y[5]*AU/86400.
def write_rows(label,rows):
    base.mkdir(exist_ok=True,parents=True)
    with (base/(label+'.csv')).open('w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)) or ['tag'])
        w.writeheader();w.writerows(rows)
def check():
    np.testing.assert_allclose(kep(decode(encode(x0))),kep(x0),rtol=0.,atol=1.e-8)
    out=[]
    for kind in ['pro','retro','cross']:
        q=phys(31.,0.,kind);a=forward(x0,q,eps=1.e-10)
        if a is not None:
            b=independent(x0,q)
            print(kind,'DOP853',max(abs(a-b)),flush=True)
            assert max(abs(a-b))<2.e-3
        first=solve(kind+'_31_90',0,15,1)
        if first:
            assert first[0]['accurate']
            out.append(first[0])
    k=kinematic();print('kinematic chi2',*[2.*r.cost for r in k],flush=True)
    assert 2.*k[-1].cost<=chi(kep(x0))[0]
    write_rows('check',out)
def run(ix,opts,ntrial,niter,key):
    tags=opts.split(',');j,k=divmod(ix,len(tags))
    tag=tags[k];out=[];tic=time.time()
    for i in range(j*ntrial,(j+1)*ntrial):
        a=solve(tag,i,niter)
        out.extend(a)
        print(tag,i,[round(y['chi'],2) for y in a],time.time()-tic,flush=True)
    write_rows('fit_%s_%s_%02d'%(key,tag,j),out)
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    else:run(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),sys.argv[5])
