"""Conditional joint fit for four targets. Time origin J2017.5, angles east then north."""
import os,sys
from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.optimize import least_squares
from scipy.linalg import block_diag
from multiprocessing import Pool
I=json.load(open('raw/inits.json'))
A,R,G,F=[pd.read_csv('raw/'+f+'.csv',dtype={'source_id':str}) for f in ['al','rv','literature_epochs','reference']]
R=R[R.rv_validity_flag&~R.rv_assumed_sb2]
tau=2*np.pi
def xy(t,els,rv=False):
    P,e,m=np.array(els).T[:,:,None]
    M=tau*((t/P+m+.5)%1-.5)
    E=M+.85*e*np.sign(np.sin(M))
    for _ in range(15):
        step=(E-e*np.sin(E)-M)/(1-e*np.cos(E));E-=step
        if abs(step).max()<1.e-10:break
    x=np.cos(E);y=np.sqrt(1-e*e)*np.sin(E)
    if rv:return np.stack([(1-e*e)*x/(1-e*x),y/(1-e*x)],axis=1).reshape(-1,len(t)).T
    return np.stack([x-e,y],axis=1).reshape(-1,len(t)).T
def astro(t,d,p):
    return np.c_[d,p,d*(t/365.25)[:,None]]
def ap(t,d,els):
    return (xy(t,els)[:,:,None]*d[:,None,:]).reshape(len(t),-1)
def fitlinear(X,y,w):
    beta,_,rank,_=np.linalg.lstsq(X*w[:,None],y*w,rcond=1.e-11)
    return (y-X@beta)*w,beta
def aa(x):return np.linalg.norm(x.reshape(2,2),2)
def hip(k):
    h=I[k]
    p=Path('raw')/h['hip']
    r=np.loadtxt(p);r=r[r[:,6]>0]
    a,b,plx,pmx,pmy=map(float,p.read_text().splitlines()[10].split()[1:6])
    ref=F[F.source_id==h['sid']].iloc[0]
    dx=(a-ref.ra0)*3600000*np.cos(np.radians(ref.dec0));dy=(b-ref.dec0)*3600000
    d=r[:,3:5];dt=r[:,1]*365.25
    y=r[:,5]+astro(dt,d,r[:,2])@np.array([dx,dy,plx,pmx,pmy])
    # Treat satellite orbits as blocks and include an extra per-orbit systematic.
    t=dt-26.25*365.25
    H=astro(t,d,r[:,2])
    J=astro(dt,d,r[:,2])[:,[0,1,3,4]]
    # Conservative frame uncertainty and downweighting of the special Hip solutions
    factor={'nu':1.5,'gj':2.}.get(k,1.)
    C=np.diag((r[:,6]*factor)**2)+.8**2*(r[:,0,None]==r[None,:,0])+J@np.diag([4,4,.7**2,.7**2])@J.T
    return y,H,d,t,np.linalg.inv(np.linalg.cholesky(C))
class Fit:
 def __init__(self,k,scan,withhip,ground):
    h=I[k];sid=h['sid'];self.k=k;self.h=h
    a=A[A.source_id==sid].sort_values('t')
    t=self.t=a.t.values;ang=a.a.values
    d=self.d=np.c_[np.sin(ang),np.cos(ang)]
    Z=astro(t,d,a.pf.values)
    def harm(orders):return np.stack([f(o*ang) for o in orders for f in (np.sin,np.cos)],axis=1)
    Z=np.c_[Z,harm([3,5])]
    y=a.y.values.copy();w=1/np.hypot(a.se.values,h['jitter'])
    mat=np.eye(len(a))
    if scan=='field':
        M=harm([4,6]);y-=M@np.array(h['mu'])
        u,s,_=np.linalg.svd(w[:,None]*M*h['sd'],full_matrices=False)
        mat-= (u*(1-1/np.sqrt(1+s*s)))@u.T
    else:Z=np.c_[Z,harm([4,6] if scan=='free' else [4,6,7,8])]
    self.L=mat*w;self.Y=self.L@y;self.Z=self.L@Z
    self.aerr=1.
    self.H=hip(k) if withhip else None
    self.cat=np.array(h['cat']);self.P=self.cat[:,0];self.off=self.cat[:,2]
    self.init=np.array(h['model']['elements']);self.span=np.ptp(t)
    self.long=k=='long'
    if self.long:
        b=pd.read_csv('raw/sb2.csv').sort_values('obs_time_rv')
        dp=b.radial_velocity_primary.values-b.radial_velocity_secondary.values
        take=(abs(dp)>20)
        B=np.c_[np.ones(len(b)),-dp][take]
        self.rt=b.obs_time_rv.values[take]-2739.375
        self.ry=b.radial_velocity_secondary.values[take]
        self.rs=np.hypot(.45,np.hypot(.4*b.radial_velocity_primary_error.values[take],.6*b.radial_velocity_secondary_error.values[take]))
    else:
        q=R[R.source_id==sid]
        self.ry=q.radial_velocity.values;self.rs=np.hypot(q.radial_velocity_error.values,.2)
        self.rt=q.obs_time_rv.values-2739.375;B=np.ones((len(q),1))
    self.ng=len(self.rt);self.B=B
    if ground and k in ['gj','hd']:
        g=G[G.source_id==sid]
        self.rt=np.r_[self.rt,g.JD.values-2457936.875]
        self.ry=np.r_[self.ry,g.rv_kms.values]
        self.rs=np.r_[self.rs,np.hypot(g.error_kms.values,.2 if k=='gj' else .05)]
        self.B=block_diag(B,pd.get_dummies(g.instrument).values.astype(float))
    self.rerr=1.
    self.n=len(t)+len(self.rt)+(len(self.H[0]) if self.H is not None else 0)
 def elements(self,z):
    base=np.c_[1/(1/self.P+z[:2]/self.span),z[2:4],self.off+z[4:6]]
    if len(z)==9:base=np.vstack([base,[self.span/z[6],z[7],z[8]]])
    return base
 def evaluate(self,z,details=False):
    el=self.elements(z)
    X=np.c_[self.Z,self.L@ap(self.t,self.d,el)]
    w=np.ones(len(X))/self.aerr;y=self.Y
    if self.H is not None:
        yh,J,d,t,W=self.H
        Xh=np.c_[J,np.zeros((len(J),self.Z.shape[1]-5)),ap(t,d,el)]
        X=np.vstack([X,W@Xh]);y=np.r_[y,W@yh];w=np.r_[w,np.ones(len(J))]
    rr,ab=fitlinear(X,y,w)
    D=np.c_[self.B,xy(self.rt,el[1:] if self.long else el,True)]
    rw=1/self.rs.copy();rw[:self.ng]/=self.rerr
    vr,rb=fitlinear(D,self.ry,rw)
    if not details:return np.r_[rr,vr]
    return dict(b=ab,v=rb,el=el,z=z,res=[rr[:len(self.t)],rr[len(self.t):],vr[:self.ng],vr[self.ng:]],loss=rr@rr+vr@vr)
 def start(self):
    b=self.h['model']
    starts=[np.r_[0,0,self.cat[:,1],0,0],np.array(b['k2_z']),np.array(b['k3_z'][:6])]
    if self.k=='hd':starts.append(np.r_[(1/np.array([3650,122.177])-1/self.P)*self.span,.056,.046,((2457936.875-np.array([2457233,2458945.35]))/[3650,122.177]-self.off+.5)%1-.5])
    if self.k=='gj':starts.append(np.r_[0,0,.15,.3,0,0])
    return starts
 def solve(self,starts,nmax=300):
    b=np.minimum(.35,.35*self.span/self.P)
    lo=np.r_[-b,.001,.001,-.49,-.49];hi=np.r_[b,.97,.97,.49,.49]
    if len(starts[0])==9:
        cn=self.span/self.init[2,0];half=.43 if self.long else .25
        lo=np.r_[lo,cn-half,.001,self.init[2,2]-.505]
        hi=np.r_[hi,cn+half,.88,self.init[2,2]+.505]
    best=None
    for z in starts:
        q=least_squares(self.evaluate,np.clip(z,lo+1.e-6,hi-1.e-6),bounds=(lo,hi),x_scale='jac',max_nfev=nmax,ftol=1.e-8,xtol=1.e-8)
        if best is None or q.cost<best.cost:best=q
    r=self.evaluate(best.x,True)
    r.update(ok=best.success,bound=np.where(np.minimum(best.x-lo,hi-best.x)<1.e-4)[0].tolist(),nfev=best.nfev)
    return r
 def run(self):
    # Estimate Gaia noise scales once from the two-orbit training baseline. Freeze them for comparison.
    b=self.solve(self.start())
    self.aerr=max(1.,np.sqrt(np.mean(b['res'][0]**2)))
    self.rerr=max(1.,np.sqrt(np.mean(b['res'][2]**2)))
    b=self.solve([b['z']]+self.start())
    z3=np.array(self.h['model']['k3_z'])
    d=self.solve([z3,np.r_[b['z'],z3[6:]],np.r_[b['z'],z3[6],.15,z3[8]],np.r_[b['z'],z3[6],.55,z3[8]+.3]])
    return b,d
def worker(item):
 k,scan,H,G=item
 f=Fit(k,scan,H,G);b,d=f.run()
 parts=np.array([x@x-y@y for x,y in zip(b['res'],d['res'])])
 res=dict(target=k,scan=scan,hip=H,ground=G,al_scale=f.aerr,rv_scale=f.rerr,n=f.n,delta_BIC=parts.sum()-9*np.log(f.n),AL_gain=parts[0],hip_gain=parts[1],GaiaRV_gain=parts[2],ground_gain=parts[3],P3=d['el'][2,0],ecc3=d['el'][2,1],alpha3=aa(d['b'][-4:]),K3=np.linalg.norm(d['v'][-2:]),P1=d['el'][0,0],P2=d['el'][1,0],base_ok=b['ok'],extra_ok=d['ok'],base_bounds=str(b['bound']),extra_bounds=str(d['bound']))
 print(k,scan,H,G,round(res['delta_BIC'],1),res['base_ok'],res['extra_ok'],flush=True)
 def details(r):
    return dict(els=r['el'].tolist(),coeff=r['b'].tolist(),rv_coeff=r['v'].tolist(),chi=[float(x@x) for x in r['res']],nfev=int(r['nfev']),bounds=r['bound'])
 key=f'{k}_{scan}_{int(H)}_{int(G)}'
 return key,res,[details(b),details(d)]
if __name__=='__main__':
 items=[(k,s,h,g) for k in ['gj','hd','nu','long'] for s in ['field','free','wide'] for h,g in ([(0,0),(0,1),(1,1)] if k in ['gj','hd'] else [(0,0),(1,0)])]
 if 'quick' in sys.argv:items=items[:1]
 with Pool(int(os.environ.get('SLURM_CPUS_PER_TASK',2))) as p:res=p.map(worker,items,chunksize=1)
 pd.DataFrame([v for k,v,d in res]).to_csv('results/joint.csv',index=False)
 Path('results/joint.json').write_text(json.dumps({k:d for k,v,d in res},indent=1))
