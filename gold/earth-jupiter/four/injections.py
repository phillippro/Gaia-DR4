"""Paired Gaia, Hipparcos + Gaia, Gaia + RV and all-data experiments.
Run from gold/earth-jupiter. Retain unthresholded scores for reproducibility.
"""
from pathlib import Path
import os,sys
for key in ('VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import model as md
from inject import design,draw,noise
from model import resid,orth,orbit,pi,AU,mj
from multiprocessing import get_context
import time

arms=['G','HG','GR','HGR']
cache=Path('four/cache')
# Index 0 is the observation. Block 0 includes null calibration + independent test.
# 1 and 2 contain single calibration + independent test. All pairs held out.
counts=[1199,600,600,600,200,200]
state=np.repeat([-1,0,1,2,3,4,5],[1]+counts)
def gaia(x):
    # Re-estimate Gaia-only weights and residuals without any Hipparcos scans.
    n=x.ng
    e=x.eg[x.good].copy()
    H=x.H[:n];hall=x.Hall[:n]
    for j in range(2):
        z=resid(orth(hall/e[:,None]),x.y[:n]/e)
        e*=np.maximum(1,np.abs(z)/max(7,6*md.robust(z)))
    e*=max(1,md.robust(z))
    q=orth(H/e[:,None])
    u=resid(orth(hall/e[:,None]),x.y[:n]/e)
    return e,q,u,resid(q,x.y[:n]/e)

def simulations(x,rng):
    n=len(state)-1;st=state[1:]
    gerr,gq,gz,gy=gaia(x)
    v=noise(x,x.zr,x.tr,rng,n)
    g=noise(x,gz,x.t[:x.ng],rng,n)
    h=noise(x,x.za[x.ng:-4],x.t[x.ng:-4],rng,n)
    # Identical physical along-scan perturbations in both astrometric reductions.
    y=np.vstack((g*gerr[:,None]/x.err[:x.ng,None],h,rng.normal(size=(4,n))))
    _,L=draw(x,rng,600)
    params=np.full((len(state),2,4),np.nan)
    for k,el in enumerate(L):
        indices=[];src=[]
        for j in ([1,3,4,5] if k==0 else [2,3,4]):
            sel=np.flatnonzero(st==j)
            indices.extend(sel);src.extend(np.arange(len(sel))+min(j,4)*600)
        idx=np.array(indices)
        a,m,e,c,w,O,ph=[q[src,None] for q in el]
        mass=x.M+m/mj
        p=np.sqrt(a**3/mass); alpha=a*(m/mj)/mass
        K=2*pi*AU*alpha*np.sqrt((1-c*c)/(1-e**2))/p
        tp=-p*ph/(2*pi)
        X,Z,_=orbit(x.t[None,:],p,e,w,tp)
        al=((x.S*np.cos(O)+x.C*np.sin(O))*X+(-x.S*np.sin(O)+x.C*np.cos(O))*Z*c)
        al=(al*x.pl*alpha).T
        y[:,idx]+=al/x.err[:,None]
        g[:,idx]+=al[:x.ng]/gerr[:,None]
        v[:,idx]+=(K*orbit(x.tr[None,:],p,e,w,tp)[2]/x.er).T
        params[idx+1,k]=np.column_stack((p,a,m,e))
    return params, (gerr,gq),[np.c_[gy,g],np.c_[x.ya,y],np.c_[x.yrv,v]]

def power(D,V):
    c=D.reshape(-1,D.shape[2])@V
    c*=c
    return c.reshape(*D.shape[:2],-1).sum(axis=1)

def second(D,V,ix):
    # Same greedy subtraction rule for every frequency search.
    pred=np.empty_like(V)
    for j in range(0,len(ix),256):
        s=slice(j,j+256)
        b=D[ix[s]]
        beta=b@V[:,s].T[:,:,None]
        pred[:,s]=(b.transpose(0,2,1)@beta)[:,:,0].T
    return power(D,V-pred)

def search(x,weights,Y):
    f0=np.sqrt(x.M/10**3);f1=np.sqrt(x.M/.85**3)
    # Common grid, independent of any injected period or measured RV period.
    f=np.linspace(f0,f1,1+int(np.ceil((f1-f0)*8*30.)))
    ge,gq=weights
    sn=np.c_[x.S,x.C]
    D=[design(x.t[:x.ng],ge,gq,sn[:x.ng],f),design(x.t,x.err,x.qa,sn,f),
       design(x.tr,x.er,x.qr,np.ones((len(x.tr),1)),f)]
    D=[np.ascontiguousarray(d,dtype='f4') for d in D]
    V=[np.ascontiguousarray(y,dtype='f4') for y in Y]
    P=[power(d,v) for d,v in zip(D,V)]
    out=[]
    for subset in [(0,),(1,),(0,2),(1,2)]:
        p=sum(P[j] for j in subset)
        i=p.argmax(axis=0)
        pp=sum(second(D[j],V[j],i) for j in subset)
        pp[np.abs(f[:,None]/f[i]-1)<.07]=-np.inf
        j=pp.argmax(axis=0)
        out.append(np.c_[1/f[i],1/f[j],p.max(axis=0),pp.max(axis=0)])
    return np.array(out)

def init():
    md.load()

def one(name):
    dest=cache/(name+'.npz')
    if dest.is_file():return name
    x=md.observations(name)
    rng=np.random.default_rng(928073+int(x.row.hip))
    params,w,Y=simulations(x,rng)
    res=search(x,w,Y)
    assert np.isfinite(res).all()
    tmp=cache/(name+'.tmp.npz')
    np.savez_compressed(tmp,peaks=res.astype('f4'),truth=params.astype('f4'))
    tmp.replace(dest)
    return name

if __name__=='__main__':
    names=md.load();cache.mkdir(exist_ok=True)
    if len(sys.argv)>1:names=names[:int(sys.argv[1])]
    start=time.time()
    nw=int(os.getenv('WORKERS','6'))
    if nw==1:todo=map(one,names)
    else:
        pool=get_context('spawn').Pool(nw,initializer=init)
        todo=pool.imap_unordered(one,names,chunksize=2)
    for i,s in enumerate(todo,1):
        if i==1 or i%10==0:print(i,s,'elapsed',round(time.time()-start,1),flush=True)
    if nw!=1:pool.close();pool.join()
