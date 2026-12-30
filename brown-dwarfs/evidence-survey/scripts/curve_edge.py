"""Direct profile through the proposed upper boundary.

For a sky coefficient contrast d·b=t, optimize the complete wide orbit and
all remaining linear terms, including an optional independent A displacement.
The reported upper-side crossings are feasible witnesses in a local nonlinear
region. No claim of a global extremum of that region is needed.
"""
import os,sys,time,csv
import numpy as np
from scipy.optimize import least_squares,brentq
import host_linear as l
pilot=sys.argv[1]=='check'
i=int(os.environ['SLURM_ARRAY_TASK_ID'])
jobs=[(7,1,p)for p in [100.,130.,171.4,277.59,365.25,500.,600.,800.,1000.]]
jobs+=[(15,2,p)for p in [100.,171.4,277.59,500.,600.]]
jobs+=[(3,3,p)for p in [800.,1000.]]
task,cell,p=jobs[i]
sys.argv=[sys.argv[0],str(task)]
import identifiable as old

def run():
    m,x,h,H,C,keep,version,oldchi=old.model()
    start=time.perf_counter();assert not h
    u=12 if m.known else 6
    o=np.vstack((m.A,np.zeros((1,m.A.shape[1]))))
    def raw(a):
        return np.r_[m.y-m.predict(a)[0],m.d['ma']-a[u]]
    V,y,info=l.whiten(H,C,raw(x),keep)
    W,_,_=l.whiten(o,C,raw(x),keep)
    with (l.R/f'stress_{cell}.csv').open()as fp:
        test,=[q for q in csv.DictReader(fp)if float(q['period'])==p]
    k=float(test['k'])
    B=old.rawstar(m,np.array([1./p]))[0,:,:4].copy()
    B[2*m.ni:]=0.
    B[:2*m.ni]*=np.repeat(m.d['bb'],2)[:,None]
    worst=float(test['worst'])
    checks=[];out=[]
    for option,other in [('absent',None),('same',p),('opposing',worst)]:
        if pilot and option!='opposing':continue
        A=None if other is None else old.rawstar(m,np.array([1./other]))[0]
        theory,sup=l.fixed(V@B,y,k,None if A is None else V@A)
        target=float(test[option])
        x0=x.copy()
        if abs(theory['upper_mj']/target-1.)>.01:
            raise ValueError((target,theory['upper_mj']))
        P=W if A is None else l.whiten(np.c_[o,A],C,raw(x),keep)[0]
        X=P@B
        inv=np.linalg.inv(X.T@X);K=inv@X.T
        def fit(initial,d=None,t=None):
            if d is not None:
                g=inv@d;var=d@g;sd=np.sqrt(var)
            def prediction(a,ret=False):
                try:r=P@raw(a)
                except ValueError:return np.full(len(P)+1,1.e6)
                b=K@r
                rem=r-X@b
                if d is None:
                    return b if ret else np.r_[rem,0.]
                err=t-d@b
                return b+g*(err/var) if ret else np.r_[rem,err/sd]
            est=least_squares(prediction,initial,x_scale='jac',max_nfev=500,xtol=5.e-11,ftol=5.e-11)
            b=prediction(est.x,True)
            assert b.shape==(4,)
            value=est.fun@est.fun
            r=P@(raw(est.x)-B@b)
            assert abs(r@r-value)<1.e-5
            if d is not None:assert abs(d@b-t)<1.e-7
            return value,b,est.x,int(est.success)
        chi,b0,xc,ok=fit(x0)
        def direction(b):
            a,s,v=np.linalg.svd(b.reshape(2,2))
            return np.outer(a[:,0],v[0]).ravel(),s[0]
        d,_=direction(sup[1])
        prev=0.;hits=0
        # Start each scalar profile from the unrestricted optimum to keep
        # comparable derivatives across the successive bracket evaluations.
        for j in range(5):
            lower=d@b0;step=max(target*k-lower,.05*target*k)
            upper=lower+1.4*step
            memory={}
            def equation(t):
                if t not in memory:memory[t]=fit(xc,d,t)
                return memory[t][0]-chi-l.LEVEL
            assert equation(lower)<0
            for _ in range(6):
                if equation(upper)>0:break
                upper=lower+1.65*(upper-lower)
            assert equation(upper)>0
            root=brentq(equation,lower,upper,xtol=1.e-9)
            value,b,xe,done=memory[root]
            hits+=len(memory)
            ok=ok and done
            nd,amplitude=direction(b)
            err=value-chi-l.LEVEL
            checks.append(dict(task=task,period=p,option=option,iteration=j,angle=amplitude,
                          alpha=root,raw_delta=value-chi,ok=done,calls=len(memory)))
            if abs(prev-amplitude)<1.e-5*amplitude and abs(err)<.001:break
            prev=amplitude;d=nd
        pred=m.predict(xe)[1]
        data=dict(hd=m.k,task=task,case=version,period=p,option=option,star_period=other or '',
             mass_angular=k,first=target,linear=theory['upper_mj'],crossing=amplitude/k,
             change=amplitude/k/target-1.,best_mass=direction(b0)[1]/k,
             chi=chi,edge_chi=value,error=err,ratio=root/amplitude,ok=int(ok),
             mass_at_edge=pred[5],plx_at_edge=pred[7],
             conditional_mass=amplitude/l.scale(pred[5],pred[7],p),iterations=j+1,solves=hits,
             contrast_converged=int(abs(root/amplitude-1.)<1.e-4))
        if A is not None:
            src=W@(raw(xe)-B@b)
            alpha=np.linalg.lstsq(W@A,src,rcond=None)[0]
            res=src-(W@A)@alpha
            assert abs(res@res-value)<1.e-5
            orb=np.linalg.svd(alpha[:4].reshape(2,2),compute_uv=False)
            lifted=np.sqrt(max(0.,orb[0]**2-orb[1]**2))
            rv=2.*np.pi*149597870700.*lifted/(pred[7]*other*86400.)
            data.update(A_mass=orb[0]/l.scale(pred[4]*l.J,pred[7],other),Kfit=np.linalg.norm(alpha[4:]),Ksky=rv)
        out.append(data)
        print(i,option,target,data['crossing'],err,ok,round(time.perf_counter()-start,1),flush=True)
    tag=('check_edge_' if pilot else 'profile_')+str(i)
    l.emit(tag+'_summary',out);l.emit(tag+'_iterations',checks)
if __name__=='__main__':run()
