"""Archive the inputs of the conditional linear fit for portable checks.
Only compressed, real-valued numerical arrays. No samplers or pickles.
"""
import numpy as np,sys,os
import host_linear as l
from pathlib import Path
from types import SimpleNamespace

def storage(task):
    return l.R/f'linear_{task}.npz'
def read(task):
    with np.load(storage(task),allow_pickle=False) as src:
        z=SimpleNamespace(**{k:src[k] for k in src.files})
    return z

def extract(task):
    sys.argv=[sys.argv[0],str(task)]
    import identifiable as old
    m,x,h,H,C,keep,version,chi=old.model()
    obs,params,_=m.predict(x,h)
    u=12 if m.known else 6
    r=np.r_[m.y-obs,m.d['ma']-x[u]]
    fields={k:m.d[k]for k in ['s','c','ti','tg','tr','bb']}
    out=storage(task)
    np.savez_compressed(out,task=task,name=m.k,version=version,ref=m.ref,C=C,keep=keep,H=H,
                        chi=chi,r=r,meta=params,**fields)
    d=read(task)
    assert d.name==m.k and all(np.array_equal(v,getattr(d,k))for k,v in fields.items())
    V,y,info=l.whiten(d.H,d.C,d.r,d.keep)
    print(task,version,out.stat().st_size,chi,info['base'],flush=True)
    if task in (7,15,3,11):
        for eps in (.2,.4,.8):
            grids=cover(d,eps)
            print(eps,sum(x['count'] for x in grids),min(x['center']for x in grids),max(x['center']for x in grids))
def cover(d,eps):
    """Cover every stellar frequency from .001 to .1 d^-1 by cells.
    Fixed phase at a block pivot. Row-wise Lipschitz seminorms for any 3D
    orientation and m_A<=13 Mj bound the whitened mean shift to the midpoint.
    """
    ma,mb,_,plx=d.meta[4:8]
    t=np.r_[np.repeat(d.ti,2),d.tg,d.tr,0.][d.keep]
    q=np.r_[np.ones(2*len(d.ti)),np.hypot(d.s,d.c),np.zeros(len(d.tr)+1)][d.keep]
    v=np.r_[np.zeros(2*len(d.ti)+len(d.tg)),np.ones(len(d.tr)),0.][d.keep]
    assert np.all(v*q==0.)
    W=np.abs(np.linalg.inv(d.C[np.ix_(d.keep,d.keep)]))
    # At a fixed frequency the derivative of alpha times a sine has
    # Euclidean norm alpha*sqrt((2/3f)^2+(2 pi dt)^2) for a sky component.
    # The depth velocity has exponent +1/3 and a quadrature phase shift.
    sides=np.geomspace(.001,.1,65)
    blocks=[]
    for low,high in zip(sides,sides[1:]):
        alpha=l.scale(ma*l.J,plx,1./low)*13.
        K=l.scale(ma*l.J,plx,1./high)*13.*(2.*np.pi*149597870700./(86400.*plx))*high
        capacity=alpha*q+K*v
        weights=capacity*(W@capacity)
        center=(t@weights)/weights.sum()
        speed=(t-center)*2.*np.pi
        bound=q*alpha*np.hypot(2./(3.*low),speed)+v*K*np.hypot(1./(3.*low),speed)
        rate=np.sqrt(bound@W@bound)
        steps=int(np.ceil(rate*(high-low)*.5/eps*(1.+1.e-9)))
        gap=(high-low)/steps
        assert rate*gap*.5<=eps
        blocks.append(dict(start=low,end=high,center=center,count=steps,width=gap,rate=rate,
                           max_norm=rate*gap*.5,eps=eps))
    return blocks
if __name__=='__main__':extract(int(os.environ['SLURM_ARRAY_TASK_ID']))
