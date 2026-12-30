"""Check the 60 coincident SCR 0838-5855 scans with joint AF2-9 fits.
Use each detector window once. The line shapes are approximate. Absolute
calibration remains tied to A. Only the differential position is tested.
"""
import numpy as np
import os,sys,math,csv
from pathlib import Path
from scipy.optimize import least_squares
from scipy.special import erf
from collections import defaultdict
F=Path(__file__).resolve().parent/'windows'
def read(f):
    with open(F/f) as h:return list(csv.DictReader(h))
def write(f,data):
    with open(F/f,'w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for x in data for k in x)))
        w.writeheader();w.writerows(data)
x=np.arange(18,dtype=float)
def core(c,v,beta):
    # A normalized continuous Gaussian or Moffat-like core. Integrate the
    # Gaussian across the pixel. Keep the Moffat profile in sample space.
    t=(x-c)/v
    if beta:
        f=1.+.5*t**2/beta
        g=f**(-beta)
        return g,g*t/(f*v),g*t*t/(f*v)
    a=t-.5/v;b=t+.5/v
    e=np.exp(-.5*a*a);f=np.exp(-.5*b*b)
    g=v*math.sqrt(.5*math.pi)*(erf(b/np.sqrt(2.))-erf(a/np.sqrt(2.)))
    return g,e-f,g/v+a*e-b*f
def prediction(p,beta):
    a,b,c,d,w,z,m,r=p
    f,f1,f2=core(c,w,beta);g,g1,g2=core(d,z,beta)
    return a*f+b*g+m+r*(x-8.5),np.c_[f,g,a*f1,b*g1,a*f2,b*g2,np.ones(18),x-8.5]
def estimate(obs,ca,cb,beta,tilt=False,dx=0.):
    zero=np.percentile(obs,10.)
    def at(c):return max(obs[np.clip(round(c),0,17)]-zero,300.)
    v=.71 if not beta else .665
    center=[at(ca),at(cb),ca+dx,cb-dx,v,v,zero,0.]
    lo=[10.,10.,ca-1.1,cb-1.1,.38,.38,-np.inf,-np.inf]
    hi=[np.inf,np.inf,ca+1.1,cb+1.1,1.36,1.36,np.inf,np.inf]
    weights=1./np.sqrt(np.maximum(obs,1.)+25.)
    k=7+int(tilt)
    def fun(u,deriv=False):
        value,G=prediction(u if tilt else np.r_[u,0.],beta)
        return G[:,:k]*weights[:,None] if deriv else (value-obs)*weights
    opt=least_squares(fun,center[:k],jac=lambda z:fun(z,True),x_scale='jac',bounds=(lo[:k],hi[:k]),
        max_nfev=100,xtol=1.e-9,ftol=1.e-9,gtol=1.e-8)
    p=opt.x
    C=np.linalg.pinv(opt.jac.T@opt.jac,hermitian=True)
    cov=C[2:4,2:4];s=np.array([-1.,1.]);var=s@cov@s
    ok=bool(opt.success and not np.any(opt.active_mask) and .001<p[1]/p[0]<1 and var>0.)
    return dict(fit=int(ok),gain=2*opt.cost,dof=18-k,A=p[2],B=p[3],sep=p[3]-p[2],vA=p[4],vB=p[5],
        level=p[6],ratio=p[1]/p[0],sig=np.sqrt(max(0.,var)),rho=cov[0,1]/np.sqrt(cov[0,0]*cov[1,1]),nfev=opt.nfev)
def verify():
    delta=[];jdiff=[]
    for beta in (0.,2.5):
        for c in np.linspace(1.2,16.,12):
            if abs(c-8.2)<3.3:continue
            p=np.array([45000.,8700.,8.2,c,.72,.81,1200.,-12.])
            y,M=prediction(p,beta)
            for i in range(8):
                d=np.eye(8)[i]*1.e-5*max(1.,abs(p[i]))
                h=(prediction(p+d,beta)[0]-prediction(p-d,beta)[0])/(2*d[i])
                jdiff.append(np.max(abs(h-M[:,i]))/np.max(abs(M[:,i])))
            q=estimate(y,p[2]+.14,p[3]-.12,beta,True)
            assert q['fit']
            delta.append(abs(p[3]-p[2]-q['sep']))
    assert max(delta)<1.e-6 and max(jdiff)<1.e-6
    return dict(draws=len(delta),residual=max(delta),jac=max(jdiff))
laws={'gaussian':(0.,False),'moffat':(2.5,False),'tilt':(2.5,True),'core':(1.5,False)}
def run(tag):
    beta,tilt=laws[tag]
    points=[]
    for r in read('scr83_duplicates.csv'):
        if not (r['selected']==r['useA']==r['useB']=='1'):continue
        x0=np.array([float(r['s'+str(i)]) for i in range(18)])
        ca,cb,unit=[float(r[k]) for k in ('cA','cB','unit')]
        if abs(cb-ca)<2.:continue
        g=estimate(x0,ca,cb,beta,tilt)
        # Move the starting centroids independently toward and away
        # from the partner, staying inside the same fitting domain.
        if int(r['j']) in [2,4,7]:
            q=estimate(x0,ca,cb,beta,tilt,dx=.26*np.sign(cb-ca))
            g['start_diff']=(q['sep']-g['sep'])*unit
        g.update(law=tag,transit=r['transit'],j=r['j'],day=r['day'],unit=unit,ca=ca,cb=cb,margin=min(cb,17.-cb),
            distance=abs(cb-ca),DIPD=float(r['sep']),eA=r['eA'],eB=r['eB'],flagA=r['fA'],flagB=r['fB'],
            delta=(g['sep']-cb+ca)*unit,dA=(g['A']-ca)*unit,dB=(g['B']-cb)*unit,error=g['sig']*unit)
        points.append(g)
    write('scr83_'+tag+'_fits.csv',points)
    print(tag,len(points),sum(s['fit'] for s in points),flush=True)
if __name__=='__main__':
    v=verify();print(v)
    if len(sys.argv)>1 and sys.argv[1]=='check':sys.exit()
    ix=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    run(list(laws)[ix])
