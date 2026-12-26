"""Independent (inclination, node) search for the common Tau Ceti solutions.
The reduction and weights are shared, the orientation solver is independent.
"""
from paths import *
import joint
from scipy.optimize import minimize
from functools import lru_cache
from time import monotonic

def design(inc,node):
    i,o=np.broadcast_arrays(inc,node)
    ci,si=np.cos(i),np.sin(i)
    c,s=np.cos(o),np.sin(o)
    z=np.zeros_like(i)
    return np.stack([np.stack([s,c,c*ci,-s*ci,si,z],axis=-1),
                     np.stack([c*ci,-s*ci,-s,-c,z,si],axis=-1)],axis=-2)
@lru_cache(None)
def grid():
    near=np.geomspace(.0001,2.,31)
    theta=np.r_[0.,near,np.arange(2.5,178.,.5),180.-near[::-1],180.]
    node=np.arange(0.,360.,1.)
    inc,lon=map(np.ravel,np.meshgrid(np.deg2rad(theta),np.deg2rad(node)))
    return inc,lon,design(inc,lon)
def search(H,b):
    inc,lon,D=grid()
    def gain(A):
        u=A@b
        M=(A@H)@A.swapaxes(-1,-2)
        q,r=u[...,0],u[...,1]
        x,y,z=M[...,0,0],M[...,1,1],M[...,1,0]
        return (q*q*y+r*r*x-2*q*r*z)/(x*y-z*z)
    scores=gain(D)
    top=int(np.argmax(scores))
    starts=[]
    for l,h in [(0,1),(1,6),(6,30),(30,90),(90,150),(150,174),(174,179),(179,181)]:
        idx=np.where((inc>=np.deg2rad(l))&(inc<np.deg2rad(h)))[0]
        starts.append(idx[np.argmax(scores[idx])])
    ans=[]
    for j in starts:
        f=minimize(lambda x:-gain(design(*x)),[inc[j],lon[j]],method='Nelder-Mead',
          options=dict(xatol=1.e-10,fatol=1.e-10,maxiter=480))
        ans.append((-f.fun,*f.x))
    best=max(ans)
    k=design(*best[1:]);a=np.linalg.solve((k@H)@k.T,k@b)
    u=k.T@a
    return dict(n_grid=len(scores),grid_gain=scores[top],best=best[0],inc=np.degrees(np.arccos(np.cos(best[1]))),
                alpha_mas=np.linalg.norm(a)/1000.,agreements=sum(abs(q[0]-best[0])<1e-5 for q in ans),
                sky_orthogonality=u[0]*u[2]+u[1]*u[3]+u[4]*u[5])

def main():
    t0=monotonic()
    r=joint.labels()['Tau Ceti']
    rows=[]
    for t in out('tau_peaks').query("window=='year'").itertuples():
        blocks=joint.prepare(r,0 if t.method=='median' else 1,t.model,t.variant)
        a=out('joint_fixed')
        item,=a[(a.label==r.label)&(a.method==t.method)&(a.model==t.model)&(a.variant==t.variant)].itertuples()
        for lab,P,score in [('year',t.P,t.gain),('fixed',r.P,item.common_gain)]:
            y=[];X=[]
            # Independent circular model using observed sky directions.
            for d in blocks:
                phase=2.*np.pi*d.t/P;f,g=np.cos(phase),np.sin(phase)
                zero=np.zeros_like(f)
                if d.key=='V':
                    B=KFAC/(r.plx*1000.*P)*np.column_stack([zero,zero,zero,zero,f,-g])
                else:
                    e,n=d.L.T
                    B=np.column_stack([f*e,f*n,g*e,g*n,zero,zero])
                X.append(d.clean(B));y.append(d.u)
            X=np.vstack(X);y=np.concatenate(y)
            z=search(X.T@X,X.T@y)
            rec=dict(model=t.model,variant=t.variant,method=t.method,choice=lab,P=P,gain=score,
                      difference=z['best']-score,**z)
            print(round(monotonic()-t0,1),t.method,t.model,t.variant,lab,rec['difference'])
            rows.append(rec)
            assert abs(rec['difference'])<1.e-5
    save('tau_crosscheck',rows,16)
if __name__=='__main__':main()

