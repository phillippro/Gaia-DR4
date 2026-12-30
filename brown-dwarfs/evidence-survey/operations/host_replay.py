"""Independent portable audit of the measured orbit pairs.
Use NumPy and SciPy only. No cluster, compiled libraries or raw archives.
"""
import os,sys,math
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import brentq
D=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(D/'scripts'))
from host_snapshot import read,cover
from host_summary import H,load
from continuous_host import shifted
def rss(H,y):
    x=H/np.maximum(np.linalg.norm(H,axis=0),1.e-18)
    b=np.linalg.lstsq(x,y,rcond=2.e-9)[0]
    r=y-x@b
    return r@r
def independent(d,period,ea,phase,sky=0):
    # Construct astrometry and signed line-of-sight velocity from the
    # eccentric anomaly, using a bracketed scalar root independent of the
    # production Newton and trigonometric routines.
    epoch=np.r_[d.ti,d.tg,d.tr]
    t=(epoch-float(d.ref))/period+phase
    mean=(t-np.rint(t))*math.tau
    if ea==0:E=mean
    else:E=np.array([brentq(lambda e:e-ea*math.sin(e)-m,-4.5,4.5,xtol=1.e-13)for m in mean])
    ca=np.cos(E);sa=np.sin(E);f=np.sqrt(1.-ea*ea)
    M=np.column_stack([ca-ea,f*sa])
    j=len(d.ti);k=len(d.tg)
    if sky==1:
        M=M[:j]*d.bb[:,None]
        z=np.zeros((len(d.r),4))
        z[:j*2]=np.kron(M,np.eye(2))[:,[0,2,1,3]]
        return z
    q=np.zeros((len(d.r),6))
    q[:j*2,:4]=np.kron(M[:j],np.eye(2))[:,[0,2,1,3]]
    proj=-np.stack((d.s,d.c),axis=-1)
    q[j*2:j*2+k,:4]=np.einsum('ij,ik->ijk',proj,M[j:j+k]).reshape(k,4)
    v=np.column_stack([-sa,f*ca])/(1.-ea*ca)[:,None]
    q[j*2+k:-1,4:]=-v[j+k:]*math.tau*149597870700./(period*86400.*d.meta[7])
    return q
def scale(mass,p,parallax):
    return parallax*((p/365.25)**2/1047.35)**(1./3.)*mass**(-2./3.)
def main():
    models=load('joint_[0-9]*_limit',32)+load('continuous_[0-9]*_limit',53)
    if '--basic' not in sys.argv:models+=load('shape_[0-9]*',504)+load('hierarchy_[0-9]*',432)
    fixed=load('meas_[0-9]*_fits',2856)
    peaks=load('cap_[0-9]*_tests',32)
    gain_err=0.;score_err=0.;total=0;points=0
    for i in [*range(14),15,16,*range(20,25)]:
        d=read(i)
        W=solve_triangular(np.linalg.cholesky(d.C[np.ix_(d.keep,d.keep)]),np.eye(sum(d.keep)),lower=True)
        def trans(z):return W@z[d.keep]
        y=trans(d.r);trend=trans(d.H)
        val=rss(trend,y)
        waves={}
        def mats(p,e=0.,m=0.,side=1):
            k=p,e,m,side
            if k not in waves:waves[k]=trans(independent(d,p,e,m,side))
            return waves[k]
        for r in fixed:
            if r['task']!=str(i)or r['mode']!='full' or r['rank']!='4':continue
            p=float(r['period'])
            A=trend if r['star']=='absent'else np.c_[trend,mats(p,side=0)]
            gain=rss(A,y)-rss(np.c_[A,mats(p)],y)
            gain_err=max(gain_err,abs(gain-float(r['gain'])))
            points+=1
        for r in peaks:
            if r['task']!=str(i):continue
            p=float(r['free_period'])
            A=trend if r['model']=='absent'else np.c_[trend,mats(p,side=0)]
            gain=rss(A,y)-rss(np.c_[A,mats(p)],y)
            gain_err=max(gain_err,abs(gain-float(r['free'])))
            points+=1
        for r in models:
            if int(r.get('task','7'))!=i:continue
            vec=lambda name,n:np.array([float(r[name+str(j)])for j in range(n)])
            a=vec('a',6);b=vec('b',4);p=float(r['period']);other=float(r['period_lower'])
            ma,mb,mc,plx=d.meta[4:8]
            A=13.*scale(1047.35*ma,other,plx)*mats(other,float(r.get('eA',0)),float(r.get('phaseA',0)),0)
            B=scale(mb,p,plx)*mats(p,float(r.get('eB',0)),float(r.get('phaseB',0)),1)
            residual=y-A@a-B@b
            q0=rss(trend,residual);q1=rss(np.c_[trend,A],residual);q2=rss(np.c_[trend,A,B],residual)
            score=q1-q2+.25*(q0-q1)
            score_err=max(score_err,abs(score-float(r['stat'])))
            total+=1
        if i in (3,7,15,20,21,22,23,24):
            n=sum(x['count']for x in cover(d,.2))
            assert {int(r['cells'])for r in models if int(r.get('task',-1))==i and 'cells'in r}=={n}
        print(i,str(d.name),str(d.version),len(y),round(val,6),points,total,flush=True)
    assert gain_err<2.e-5 and score_err<1.e-6 and points==574 and total==len(models),(points,total,gain_err,score_err)
    assert abs(shifted(.2)-15.09093065543)<1.e-8
    print('Recomputed',points,'real-data gains and',total,'orbit-pair statistics. Max errors',gain_err,score_err)
if __name__=='__main__':main()
