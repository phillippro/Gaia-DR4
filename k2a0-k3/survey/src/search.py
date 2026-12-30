"""Projected eccentric period search, day-block signs, random-orientation injection tests."""
from model import *
def library(m,b):
 q=orth(np.column_stack((b.A,b.jac)))
 def freq(k):return np.arange(1/m.pmax,1/m.pmin,1/(k*m.span))
 els=np.array([(1/f,e,ph) for e,p,k in [(0.,1,6),(.5,4,4),(.78,6,4)] for ph in np.arange(p)/p for f in freq(k)])
 # Project in chunks. Evaluate templates in the tangent space of the re-fitted K2 model.
 bank=np.empty((len(els),4,m.n),np.float32)
 for i in range(0,len(els),512):
    x,y=coordinates(m.t,els[i:i+512])
    D=np.stack([x*m.s,x*m.c,y*m.s,y*m.c],axis=2)
    D=m.L@D
    D-=q@(q.T@D)
    U,S,_=np.linalg.svd(D,full_matrices=False)
    bank[i:i+len(U)]=U.transpose(0,2,1)*(S>S[:,0:1]*1.e-9)[:,:,None]
 return q,els,bank
def draws(m,b,q,ninj,rng):
 # Inject isotropic photocentre ellipses at 1x, 2x and 4x the fitted per-visit residual scatter.
 P=np.exp(rng.uniform(np.log(m.pmin),np.log(m.pmax),ninj))
 e=rng.uniform(0,.8,ninj);ph=rng.random(ninj)
 x,y=coordinates(m.t,np.c_[P,e,ph])
 W,O=rng.uniform(0,TAU,(2,ninj,1));c=rng.uniform(-1,1,(ninj,1))
 yhat=(x*np.cos(W)-y*np.sin(W))*np.cos(m.a-O)+(x*np.sin(W)+y*np.cos(W))*c*np.sin(m.a-O)
 sig=np.sqrt(np.mean(np.linalg.solve(m.L,b.R)**2))
 v=(m.L@yhat.T)*sig
 return P,sig,np.column_stack([b.R[:,None]+amp*v for amp in (1,2,4)])
def scan(m,b,ns=511,ninj=64):
 q,els,bank=library(m,b)
 basis=bank.reshape(-1,m.n)
 def score(Y):
    Y=Y-q@(q.T@Y)
    Y/=np.maximum(1.e-14,np.linalg.norm(Y,axis=0))
    return np.sum(np.square((basis@Y.astype('f')).reshape(-1,4,Y.shape[1])),axis=1)
 rng=np.random.default_rng(int(m.r.source_id))
 r=b.R-q@(q.T@b.R)
 first=score(r[:,None])[:,0]
 order=np.argsort(-first)
 mx=order[0];peak=float(first[mx])
 seeds=[]
 for i in order:
    f=m.span/els[i,0]
    if all(abs(f-z[0])>.6 for z in seeds):seeds.append([f,*els[i,1:]])
    if len(seeds)==3:break
 if m.pmin<m.r.jointP<m.pmax and all(abs(m.span/m.r.jointP-z[0])>.5 for z in seeds):seeds.append([m.span/m.r.jointP,.08,.0])
 _,g=np.unique(np.floor(m.t),return_inverse=True)
 ng=g.max()+1
 null=[]
 R=r/np.sqrt(np.maximum(.05,1-(q*q).sum(1)))
 for i in range(0,ns,160):
    Y=R[:,None]*rng.choice([-1.,1.],size=(ng,min(160,ns-i)))[g]
    null.extend(score(Y).max(0))
 p=(1+np.count_nonzero(np.asarray(null)>=peak))/(1+ns)
 cut=np.quantile(null,.99)
 P,sig,Y=draws(m,b,q,ninj,rng)
 arr=score(Y)
 rec=((arr.max(0)>cut)&(np.abs(els[arr.argmax(0),0]/np.tile(P,3)-1)<=.05)).reshape(3,ninj).mean(1)
 W=np.column_stack((q,bank[mx].T))
 def drop(A,mask):
    return np.sum(solve(A[mask],r[mask])[0]**2)
 minimum=min(1-drop(W,g!=j)/max(1.e-30,drop(q,g!=j)) for j in range(ng))
 return dict(peak=peak,grid_period=els[mx,0],grid_e=els[mx,1],ntemplates=len(els),null_p=p,nsign=ns,days=ng,min_delete=minimum,cut99=cut,ninj=ninj,rms=sig,rec1=rec[0],rec2=rec[1],rec4=rec[2],tangent_rank=q.shape[1]),seeds
def astrometry(r,v,ns=511,ninj=64):
 assert len(v)==r.n and len(v)>=40
 m=Model(r,v)
 b=m.baseline()
 stats,seeds=scan(m,b,ns,ninj)
 fits=[m.fit(np.r_[b.z,seed],maxeval=170) for seed in seeds]
 d=min(fits,key=lambda f:f.rss)
 if not d.ok:
    alt=m.fit(d.z,maxeval=400)
    if alt.rss<=d.rss:d=alt
 free=Model(r,v,mode='free')
 fb=free.fit(b.z,maxeval=250)
 fd=free.fit(d.z,maxeval=250)
 P,e,ph=d.els[-1]
 out=dict(n=len(v),span=m.span,**stats,**m.cal,nmulti=int(v.multipeak.sum()),nblend=int(v.blended.sum()),
   bestP=P,e3=e,phase3=ph,amp=amp(d),plx_fit=d.beta[2],bic=delta(m,b,d),free_bic=delta(free,fb,fd),freeP=fd.els[-1,0],
   free_ok=fb.ok and fd.ok,k2_ok=b.ok,k3_ok=d.ok,k2_boundary=b.bound,k3_boundary=d.bound,
   rank=d.rank,ratio=d.cond,nstarts=len(seeds),ncalls=sum(f.nfev for f in fits)+b.nfev,
   k2_z=b.z.tolist(),k3_z=d.z.tolist(),elements=d.els.tolist(),coeff=d.beta[-12:].reshape(3,4).tolist())
 return out

