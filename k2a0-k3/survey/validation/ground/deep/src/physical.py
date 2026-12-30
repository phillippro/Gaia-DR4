"""Profile the candidate as the orbit of the star providing the measured light and RV.
Keep both old orbits flexible as in joint.py. Project the static columns only once.
Sky matrix = (I - 2 u u'/[1+u'u]) O, line of sight = 2 u/[1+u'u].
O is orthogonal. The resulting two 3-vectors are orthonormal including at i=0.
"""
from external import *
from scipy.linalg import lstsq
src=Path('results/pi')
cases=pd.read_csv(src/'joint.csv')
saved=json.loads((src/'joint.json').read_text())
def unpack(z):
    th,x,y,plx=z[-4:];c=np.cos(th);s=np.sin(th)
    u=np.array([x,y]);ez=2*u/(1+u@u)
    plane=(np.eye(2)-np.outer(u,ez))@np.array([[c,s],[-s,c]])
    return plane,ez,plx
def init(b):
    plane=np.array(b['coeff'][-4:]).reshape(2,2)
    U,w,V=np.linalg.svd(plane)
    sign=np.linalg.det(U@V)
    O=U@np.diag([1.,sign])@V
    mu=sign*w[1]/w[0]
    u=U[:,1]*np.sqrt(max(0,(1-mu)/(1+mu)))
    return np.r_[np.arctan2(O[0,1],O[0,0]),u,b['coeff'][2]]
def zv(f,d):
    P,e,m=np.array(d['els']).T
    z=np.r_[(1/P[:2]-1/f.P)*f.span,e[:2],m[:2]-f.off]
    return z if len(P)==2 else np.r_[z,f.span/P[2],e[2],m[2]]
class Physical:
 def __init__(self,k,s):
    key=k+'_'+s+'_1_1'
    f=self.f=Fit(k,s,1,1);self.scan=s;b,d=self.orig=saved[key]
    row=cases[(cases.target==k)&(cases.scan==s)&(cases.hip==1)&(cases.ground==1)].iloc[0]
    f.aerr=row.al_scale;f.rerr=row.rv_scale
    y,H,dirs,ts,W=f.H
    n=len(f.t)
    self.t=np.r_[f.t,ts];self.dir=np.vstack([f.d,dirs])
    wt=block_diag(f.L/f.aerr,W)
    X=np.vstack([f.Z/f.aerr,np.c_[W@H,np.zeros((len(ts),f.Z.shape[1]-5))]])
    self.y=np.r_[f.Y/f.aerr,W@y];self.plx=X[:,2]
    q=np.linalg.qr(np.delete(X,2,axis=1))[0]
    self.w=wt-q@(q.T@wt)
    self.y-=q@(q.T@self.y);self.plx-=q@(q.T@self.plx)
    r=1/f.rs.copy();r[:f.ng]/=f.rerr
    qr=np.linalg.qr(r[:,None]*f.B)[0]
    self.wr=(np.eye(len(r))-qr@qr.T)*r
    self.rv=self.wr@f.ry
    self.seed=zv(f,d)
    self.geo=init(d)
    g,e,p=unpack(self.geo)
    assert np.max(abs(g*aa(np.array(d['coeff'][-4:]))-np.reshape(d['coeff'][-4:],(2,2))))<1.e-5
    self.n=f.n
 def eval(self,z,details=False):
    f=self.f;el=f.elements(z[:9])
    sky,depth,par=unpack(z)
    X=self.w@ap(self.t,self.dir,el);V=self.wr@xy(f.rt,el,True)
    P,e,_=el[2]
    vel=tau*149597870.7/(86400*P*par*np.sqrt(1-e*e))*np.r_[depth[1],-depth[0]]
    # The sky and velocity amplitudes share one scale. Fit both known orbits freely.
    A=X[:,:-4];B=V[:,:-2]
    x=np.c_[self.y-par*self.plx,X[:,-4:]@sky.ravel()]
    v=np.c_[self.rv,V[:,-2:]@vel]
    x-=A@lstsq(A,x,lapack_driver='gelsy',check_finite=False)[0]
    v-=B@lstsq(B,v,lapack_driver='gelsy',check_finite=False)[0]
    r,s=np.vstack([x,v]).T
    a=(s@r)/(s@s);r=r-s*a
    if not details:return r
    n=len(x);m=len(f.t);i=n+f.ng
    return dict(chi=np.array([p@p for p in [r[:m],r[m:n],r[n:i],r[i:]]]),el=el,alpha=abs(a),incl=np.degrees(np.arcsin(min(1,np.linalg.norm(depth)))),K=abs(a)*np.linalg.norm(vel),plx=par)
 def run(self,cap,innercap=.97,seed=None):
    f=self.f;b,d=self.orig
    za=self.seed;geo=self.geo
    width=np.minimum(.35,.35*f.span/f.P)
    u=f.span/f.init[2,0];v=f.init[2,2];p=geo[3]
    lo=np.r_[-width,.001,.001,-.49,-.49,u-.25,.001,v-.505,-20.,-10.,-10.,.6*p]
    hi=np.r_[width,.97,innercap,.49,.49,u+.25,cap,v+.505,20.,10.,10.,1.4*p]
    guesses=[np.r_[za,geo*[1,sgn,sgn,1]] for sgn in (1,-1,0)]
    guesses+=[np.r_[zv(f,b),za[6],.2,za[8],geo*[1,0,0,1]]]
    if seed is not None:guesses=[np.array(seed),guesses[-1]]
    def solve(z):
        return least_squares(self.eval,np.clip(z,lo+1e-6,hi-1e-6),bounds=(lo,hi),x_scale='jac',max_nfev=220,ftol=5e-8,xtol=5e-8)
    sol=[solve(z) for z in guesses]
    best=min(sol,key=lambda a:a.cost)
    if not best.success:
        best=least_squares(self.eval,best.x,bounds=(lo,hi),x_scale='jac',max_nfev=700,ftol=1e-7,xtol=1e-7)
    diff=np.minimum(best.x-lo,hi-best.x)
    q=self.eval(best.x,True)
    gain=np.array(b['chi'])-q['chi']
    assert abs(q['chi'].sum()-2*best.cost)<1.e-5
    direction,K=orient(d['coeff'][-4:],*d['els'][2][:2],d['coeff'][2])
    return dict(target=f.k,cap=cap,scan=self.scan,delta_BIC=gain.sum()-7*np.log(f.n),loss_vs_free=q['chi'].sum()-sum(d['chi']),AL=gain[0],Hip=gain[1],GaiaRV=gain[2],ground=gain[3],P=q['el'][2,0],e=q['el'][2,1],e_inner=q['el'][1,1],alpha=q['alpha'],tilt=q['incl'],K=q['K'],free_K=np.linalg.norm(d['rv_coeff'][-2:]),implied_K=K,plx=q['plx'],success=best.success,bounds=str(np.flatnonzero(diff<1.e-4).tolist()),z=json.dumps(best.x.tolist()),starts=json.dumps([round(2*r.cost,4) for r in sol]))
def go(a):
 k,case_scan,cap=a
 p=Physical(k,case_scan)
 r=p.run(cap)
 print(a,round(r['delta_BIC'],2),round(r['K'],3),round(r['tilt'],2),r['success'],r['bounds'],flush=True)
 return r
if __name__=='__main__':
 tasks=[(k,s,c) for c in [.88,.6] for s in ['field','free','wide'] for k in ['hd','gj'] if k=='gj' or c==.88]
 with Pool(3) as p:rows=p.map(go,tasks,chunksize=1)
 pd.DataFrame(rows).to_csv('results/physical.csv',index=False)
