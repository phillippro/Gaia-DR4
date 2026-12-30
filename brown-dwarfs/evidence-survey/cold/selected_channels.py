"""Estimate correlated detector responses at a *selected* TESS maximum.

Replay the exact multidimensional block signs used for each recorded
full search. Propagate the winning mask and the same signs through
every other stellar channel. Responses from another extraction of the
same photons are conditional checks and are not independent data.
"""
from reopen_search import build,block_sign,P14,E14,W14
from select_list import *
import numpy as np,os,sys
U=P/'ffi'
CHANNELS=['B','N','both','small','curve','A','C','D']
def exact_mask(t,r):
    p,e,w=(float(r[k])for k in ('P','epoch','duration'))
    # The first cadence can be exactly on the left or right edge.
    # Recover the *same* integer bins as the original search. Rounding
    # an absolute epoch before applying a symmetric cut is ambiguous.
    from ffi_boxes import bank,windows
    if not hasattr(exact_mask,'bank'):
        exact_mask.bank=bank(t)
    f,b,d=exact_mask.bank
    h=int(np.searchsorted(f,1./p))
    i=min([j for j in (h-1,h)if 0<=j<len(b)],key=lambda j:abs(f[j]-1./p))
    width=round(w*b[i]/p)
    left=round((e-t.min())*b[i]/p-.5*width)
    assert width in d and 0<=left<b[i]
    period,epoch,dur,cycle,out=windows(t,f,b,[0,i,left,width])
    assert max(abs(period-p),abs(epoch-e),abs(dur-w))<1.e-9
    return out
def score(h,u,sign):
    w=h.w;wt=w.sum();nw=w[u].sum()
    y=h.y*sign
    b=-np.sum(w[u]*y[u])/nw
    v=w@y/wt
    depth=(b+v)/(1.-nw/wt)
    err=h.sd/np.sqrt(nw*(1.-nw/wt))
    W=(w/wt-w*u/nw)/(1.-nw/wt)
    dev=abs(W@y-depth)
    assert dev<2.e-6
    return depth,err,depth/err,dev
def joint(H,u,sign):
    # Equal B weights for all stars remove the effect of slightly
    # different clipping and local weight estimates in each reduction.
    b=H['B'];w=b.w
    W=(w/w.sum()-w*u/w[u].sum())/(1.-w[u].sum()/w.sum())
    x=np.column_stack([h.y for h in H.values()])
    z=W@(x*sign[:,None])
    # Estimate a covariance only to form orthogonal detector directions.
    # Keep this transformation fixed under the full set of common signs.
    T=np.zeros((len(z),len(z)))
    for i in range(len(b.blocks)):
        j=b.gid==i
        y=x[j]
        c=(y.T@(w[j,None]*y))/len(y)
        T+=c*(W[j]**2/w[j]).sum()
    assert np.linalg.eigvalsh(T).min()>-1.e-7
    y=z[:2];T=T[:2,:2]
    chi=y@np.linalg.solve(T,y)
    free={};free['corr']=T[0,1]/np.sqrt(np.prod(T.diagonal()))
    free['chi2']=chi
    for k,v in zip(CHANNELS,z):free[k+'_common']=v
    for k,v in [('total',[1.,1.]),('onlyB',[1.,-T[0,1]/T[1,1]]),
                ('onlyN',[-T[0,1]/T[0,0],1.]),('trade',[1.,-1.])]:
        a=np.array(v)
        if k=='trade':a=np.linalg.solve(T,a)/(a@np.linalg.solve(T,a))
        free[k+'_flux']=a@y
        free[k+'_sd']=np.sqrt(a@T@a)
        free[k+'_z']=free[k+'_flux']/free[k+'_sd']
    assert abs(free['chi2']-free['trade_z']**2-free['total_z']**2)<1.e-5
    return free
def evaluate(H,sign,r,group,select,scheme,rep,j):
    b=H['B'];u=exact_mask(b.t,r)
    x=dict(group=group,selection=select,scheme=scheme,rep=rep,draw=j,P=r['P'],epoch=r['epoch'],duration=r['duration'],samples=sum(u))
    checks=[]
    for name,h in H.items():
        dep,e,z,dev=score(h,u,sign)
        checks.append(dev);x.update({name+'_loss':dep,name+'_error':e,name+'_z':z})
    if 'normal'in r:
        k=select
        checks.extend([abs(x[k+'_z']-float(r['normal'])),abs(float(r['depth'])-x[k+'_loss'])])
        assert sum(u)==int(r['npts'])
    x.update(joint(H,u,sign))
    checks.append(abs(x['B_common']-x['B_loss']))
    x['test']=max(checks)
    assert x['test']<2.e-5
    return x
def run(tag,src,i,count):
    root=U/tag;root.mkdir(exist_ok=True)
    H={k:build(k,'every','main','all')for k in CHANNELS}
    b=H['B'];T=b.t
    for h in H.values():
        assert np.array_equal(h.t,T)and np.array_equal(h.dt,b.dt)and np.array_equal(h.gid,b.gid)
    controls=[rd(U/f'reBlind/peaks_w33_every_{k}_main_all_1.csv')[0]for k in ('B','small','both','N','curve')]
    assert float(controls[1]['P'])==P14 and float(controls[1]['epoch'])==E14
    out=[]
    if i==0:
        for k,v in zip(['B','small','both','N','curve'],controls):
            out.append(evaluate(H,np.ones(len(T)),v,'data',k,'obs',0,0))
    for seq in range(i*count,(i+1)*count):
        rep,typ=divmod(seq,2);scheme=['0.45','2'][typ]
        file=U/src/f'null_w33_every_B_main_all_1_{scheme}_{rep}.csv'
        d=rd(file)
        assert len(d)==16 and len({a['seed']for a in d})==1
        rng=np.random.default_rng(int(d[0]['seed']))
        Z=block_sign(T,len(d),rng,scheme)
        for j,v in enumerate(d):
            assert int(v['draw'])==j and v['scheme']==scheme
            for label,r in [('winner',v),('fixed9',controls[0]),('fixed14',controls[1])]:
                t=r if label=='winner'else {k:r[k]for k in ('P','epoch','duration')}
                row=evaluate(H,Z[:,j],t,label,'B',scheme,rep,j)
                if label=='fixed14':
                    err=abs(row['B_z']-float(v['test']))
                    row['test']=max(row['test'],err)
                    assert err<1.e-6
                out.append(row)
    save(root/f'channels_{i}.csv',out)
    print(i,len(out),max(r['test']for r in out))
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(os.getenv('SLURM_ARRAY_TASK_ID',0)),int(sys.argv[3]))
