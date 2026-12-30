"""A diagnostic of label specificity, conditional on the actual time series.
Roll the smooth thermal labels along each segment. Hold its data, masks,
all non-thermal directions and fitted shifts fixed. These are negative
controls. There is no assumption that real line labels are exchangeable.
"""
import numpy as np
import color_flex as cf
from color_flex import lc,cl,pm,bg
from scipy.linalg import helmert
import sys,time
ROOT=cf.OUT/'offsets'
def stats(d,cols,clock):
    # Leave one free coefficient per visit per segment for *each*
    # nuisance direction. All stellar and detector translations,
    # including their calibration errors, are therefore removed.
    Q=d['contrast'];n=len(Q)
    P,y,_=cf.subset(d['info'],d['rhs'],d['response'],cols,n)
    idx=np.arange(n,2*n);rest=np.setdiff1d(np.arange(len(P)),idx)
    L=P[idx][:,rest]@pm.inverse(P[rest][:,rest])
    s=y[idx]-L@y[rest]
    C=pm.symmetric(P[idx][:,idx]-L@P[rest][:,idx])
    f=Q@clock[d['ix']]
    I=f@C@f;R=f@s
    assert I>0.
    assert abs(P[idx,:n]-L@P[rest,:n]).max()<1.e-6
    return dict(score=R,info=I,z=R/np.sqrt(I),slope=R/I*1.e3,error=1.e3/np.sqrt(I))
def calc(h,N,start=0,trial=False):
    root=ROOT/('test'if trial else 'production')
    root.mkdir(exist_ok=True,parents=True)
    g,origin,meta,y,u=lc.raw(h)
    v,r=lc.register(y,origin)
    alt=lc.solve(g,1.45,.013,True)
    fn=cf.matrix(origin,u,v)
    lab,_=lc.make_labels(u,v,'base')
    m=len(u);lo,hi=u.min(),u.max();span=hi-lo
    kept=cf.OPTIONS['shape'];cols=[cf.KEYS[i]for i in kept]
    t=bg.col(bg.read(lc.D/'epochs.csv'),'bjd')
    wave=cl.template(t)[:,0]
    # Freeze the transmission and the labels of all other properties.
    # The occasional wrap boundary is an artifact of this control.
    def prepare(model,t):
        return t+origin-model['shiftgrid'],fn(model,t,y['idx'])[:,kept]
    j=y['idx']
    ref,mat=prepare(y,y['Xstar'])
    fine,mat2=prepare(alt[1],g[2][:,1]+alt[1]['shiftgrid']-alt[1]['v'][j])
    assert span>500.
    records=[];start_t=time.time()
    for i in range(start,start+N):
        shift=0. if not i else np.random.default_rng(636821+h+i*257).uniform(70.,span-70.)
        def basis(model,t,k):
            x,M=(ref,mat) if model is y else (fine,mat2)
            if not i:return M
            arr=M.copy()
            T=lab(lo+(x-lo+shift)%span)[:,0]
            arr[:,1]=T*arr[:,0];arr[:,7]=T*arr[:,5];arr[:,8]=T*arr[:,6]
            j,b,_=lc.operator(t,model['step'],len(model['spectrum']))
            surf=model['amp'][k]*np.einsum('ij,ij->i',b,model['spectrum'][j])
            arr[:,13]=T*surf
            return arr
        d,e=lc.profile_block(h,g,meta,y,False,alt,basis=basis,keys=cols)
        if not i:
            with np.load(cf.OUT/f'flex_{h:02d}.npz')as z:
                W,a,_=cf.subset(z['info'],z['rhs'],z['response'],kept,len(z['contrast']))
                np.testing.assert_allclose(W,d['info'],atol=1.e-7)
                np.testing.assert_allclose(a,d['rhs'],atol=1.e-7)
        for name in ('base','shape'):
            result=stats(d,cf.OPTIONS[name],wave)
            records.append(dict(model=name,h=h,control=i,shift=shift,span=span,r=r,**result))
        if i%20==0:print(h,i,round(time.time()-start_t,3),round(result['z'],4),flush=True)
    bg.save(root/f'placebo_{h:02d}_{start}.csv',records)
if __name__=='__main__':
    j,h=divmod(int(sys.argv[1]),15)
    n=int(sys.argv[2])
    calc(lc.eligible()[h],n,j*n,'test'in sys.argv)

