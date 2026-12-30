"""Repeat the full outer-system fit with altered calibration or data on A."""
import os,sys
import numpy as np
from scipy.optimize import least_squares
import host_linear as l
from host_snapshot import storage,read,cover
task=int(os.environ['SLURM_ARRAY_TASK_ID'])
case=['noGaia','noRV','double','omit','night'][task-20]
sys.argv=[sys.argv[0],'7']
import identifiable as old
def run():
    m,x,h,H,C,keep,_,chi=old.model()
    d=m.d;j=2*m.ni
    assert not h and m.known
    if case=='noGaia':keep[j:j+m.ng]=False
    if case=='noRV':keep[j+m.ng+m.nh:-1]=False
    if case=='omit':
        bad=(d['ti'].astype(int)==60127)&d['bb']&(d['cams']=='GRAVITY')
        assert bad.sum()==1
        keep[:j]&=~np.repeat(bad,2)
    if case=='double':C[:j,:j]*=4.
    if case=='night':
        grav=d['cams']=='GRAVITY';day=d['ti'].astype(int)
        C[:j,:j]+=.1**2*np.kron((day[:,None]==day)&np.outer(grav,grav),np.eye(2))
    offsets=np.vstack([m.A,np.zeros((1,m.A.shape[1]))])
    def raw(a):return np.r_[m.y-m.predict(a,h)[0],d['ma']-a[12]]
    P,_,_=l.whiten(offsets,C,raw(x),keep)
    def residual(a):
        try:return P@raw(a)
        except ValueError:return np.full(len(P),1.e6)
    fit=least_squares(residual,x,x_scale='jac',max_nfev=750,ftol=1.e-10,xtol=1.e-10)
    assert fit.success,fit.message
    x=fit.x;val=fit.fun@fit.fun
    J=old.derivative(lambda a:-raw(a),x)
    H=np.c_[J,offsets]
    y=raw(x)
    _,r,info=l.whiten(H,C,y,keep)
    assert abs(val-info['base'])<1.e-3*max(1.,val)
    params=m.predict(x,h)[1]
    fields={k:m.d[k]for k in ['s','c','ti','tg','tr','bb']}
    np.savez_compressed(storage(task),task=task,name=m.k,version=case,ref=m.ref,C=C,keep=keep,H=H,
                        chi=val,r=y,meta=params,**fields)
    use=read(task)
    print(case,task,len(r),params[5],params[7],info['base'],sum(a['count']for a in cover(use,.2)))
if __name__=='__main__':run()
