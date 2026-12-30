"""Recompute the observed sky period maximum with the satellite mass capped.
Use primal/dual certificates for the statistic at every frequency and
bracket the exceedance counts in matched Monte Carlo null trials.
"""
import os,sys,time
task=int(os.environ['SLURM_ARRAY_TASK_ID'])
pilot=sys.argv[1]=='check'
sys.argv=[sys.argv[0],str(task)]
import identifiable as old
import host_linear as l
from sky_cap import support,radius,nuc
import numpy as np

def matrices(V,m,f,mask):
    A=old.rawstar(m,f)
    B=np.zeros_like(A[:,:,:4]);B[:,:2*m.ni,:]=A[:,:2*m.ni,:4]*np.repeat(m.d['bb'],2)[None,:,None]
    raw=V@B
    if mask:
        S=l.orth(V@A)
        X=raw-S@(S.transpose(0,2,1)@raw)
    else:X=raw
    return X
def SVD(X):
    U,s,v=np.linalg.svd(X,full_matrices=False)
    e=s>np.maximum(s[:,:1]*1.e-7,1.e-9)
    U*=e[:,None,:]
    pinv=(v.transpose(0,2,1)/np.where(e,s,np.inf)[:,None,:])@U.transpose(0,2,1)
    return U,pinv,s[:,0]**2
def observations(m,V,r,f,sizes,model):
    out=[]
    for j in range(0,len(f),112):
        w=slice(j,j+112);X=matrices(V,m,f[w],model=='same')
        U,T,L=SVD(X)
        H=X.transpose(0,2,1)@X
        g=X.transpose(0,2,1)@r
        free=T@r
        power=np.sum((U.transpose(0,2,1)@r)**2,1)
        a,b,beta=support(H,g,L,sizes[w],power,580,1.e-6)
        for i,v in enumerate(f[w]):
            out.append(dict(hd=m.k,task=task,model=model,period=1./v,
                       free=power[i],mass_ratio=radius(free[i:i+1])[0]/sizes[j+i],
                       constrained=a[i],bound=b[i],cap_ratio=radius(beta[i:i+1])[0]/sizes[j+i]))
    return out
def evaluate(Y,V,m,f,sizes,model,u,v,indices):
    """Threshold is in [u,v]. A witness above v proves exceedance.
    A dual ceiling below u rules it out for this trial at this frequency."""
    yes=np.zeros(len(Y),bool);maybe=np.zeros(len(Y),bool)
    # This ordering changes cost only. All frequencies are considered for
    # every trial without a certified exceedance.
    for j in range(0,len(f),64):
        w=indices[j:j+64]
        X=matrices(V,m,f[w],model=='same')
        U,T,L=SVD(X)
        H=X.transpose(0,2,1)@X
        ia=np.flatnonzero(~yes)
        if len(ia)==0:break
        for a in range(0,len(ia),1024):
            sl=ia[a:a+1024];z=Y[sl]
            val=(z@U.transpose(1,0,2).reshape(len(V),-1)).reshape(len(z),len(w),4)
            free=np.einsum('bki,bki->bk',val,val)
            row,col=np.nonzero(free>=u-1.e-7)
            if len(row)==0:continue
            g=(z@X.transpose(1,0,2).reshape(len(V),-1)).reshape(len(z),len(w),4)[row,col]
            enough=2.*nuc(g)*sizes[w[col]]>=u-1.e-7
            if not enough.any():continue
            row=row[enough];col=col[enough];g=g[enough]
            lo,hi,_=support(H[col],g,L[col],sizes[w[col]],free[row,col],120,1.e-6,(u-1.e-7,v+1.e-7))
            yes[sl[row[lo>v+1.e-7]]]=True
            maybe[sl[row[hi>=u-1.e-7]]]=True
    assert not np.any(yes&~maybe)
    return yes,maybe
def run():
    start=time.perf_counter()
    m,x,h,A,C,keep,label,chi=old.model()
    y=np.r_[m.y-m.predict(x,h)[0],m.d['ma']-x[12 if m.known else 6]]
    V,r,info=l.whiten(A,C,y,keep)
    d=m.d;W=np.ptp(np.r_[d['ti'],d['tg'],d['tr']])
    nsteps=194 if pilot else int(np.ceil(.099*W*5.))
    f=np.unique(np.r_[np.linspace(.001,.1,nsteps+1),1./l.P])
    ma,mb,mc,plx=m.predict(x,h)[1][4:8]
    cap=mb*.10
    sizes=cap*l.scale(mb,plx,1./f)
    n=512 if pilot else 8192
    if n:
        rng=np.random.default_rng(7531013+task)
        trial,p,mas,o=old.make_planets(dict(m=m,x=x[:m.nw]),rng,n)
        z=rng.normal(size=(n,len(r)))
        Y=np.vstack((z,z+trial@V.T))
    records=[];curve=[]
    for model in ('absent','same'):
        g=observations(m,V,r,f,sizes,model)
        free=max(g,key=lambda q:q['free']);a=max(g,key=lambda q:q['constrained']);b=max(g,key=lambda q:q['bound'])
        u=a['constrained'];v=b['bound']
        status=dict(hd=m.k,task=task,case=label,model=model,freq=len(f),cap=cap,
                    free=free['free'],free_period=free['period'],free_mass=free['mass_ratio']*cap,
                    at_free=free['constrained'],at_free_bound=free['bound'],
                    peak=a['period'],mass=a['cap_ratio']*cap,gain=u,gain_max=v,
                    max_gap=max(q['bound']-q['constrained'] for q in g),n=n)
        print(task,model,'obs',status,flush=True)
        if n:
            # Put a dispersed set of periods first to reduce the active set.
            ids=np.random.default_rng(76083).permutation(len(f))
            yes,maybe=evaluate(Y,V,m,f,sizes,model,u,v,ids)
            status.update(noise_min=int(yes[:n].sum()),noise_max=int(maybe[:n].sum()),
                          A_min=int(yes[n:].sum()),A_max=int(maybe[n:].sum()))
            print(task,model,yes[:n].mean(),maybe[:n].mean(),yes[n:].mean(),maybe[n:].mean(),flush=True)
        records.append(status)
        if task in (7,11,15):curve+=g
        print('elapsed',time.perf_counter()-start,flush=True)
    name=('cap_probe_'if pilot else 'cap_')+str(task)
    l.emit(name+'_tests',records)
    if curve:l.emit(name+'_curve',curve)
if __name__=='__main__':run()
