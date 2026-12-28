"""Blind shared-frequency screening and paired injections at the three observed schedules."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[key]='1'
import model as md
import numpy as np, pandas as pd
from multiprocessing import get_context
import sys,time
from pathlib import Path
from model import resid,pi,AU,mj,orbit

def design(t,w,proj,sel,f):
    # Jacobi SVD, one whitened basis for each search frequency.
    u=2*pi*t[None,:]*f[:,None]
    z=np.stack([np.cos(u),np.sin(u)],axis=-1)
    D=(z[:,:,:,None]*(sel/w[:,None])[None,:,None,:]).reshape(len(f),len(t),-1)
    H=resid(proj,D.transpose(1,0,2).reshape(len(t),-1)).reshape(len(t),len(f),-1).transpose(1,0,2)
    U,s,_=np.linalg.svd(H,full_matrices=False)
    return np.ascontiguousarray((U*(s[:,None,:]>1e-8)).transpose(0,2,1))
def blind(x,V,Y,rvonly=False):
    # Search over a padded interval. Never pass injected periods to the search.
    f0=np.sqrt(x.M/10**3);f1=np.sqrt(x.M/.85**3)
    f=np.linspace(f0,f1,1+int(np.ceil((f1-f0)*8*max(12.,np.ptp(x.tr)))))
    R=design(x.tr,x.er,x.qr,np.ones((len(x.tr),1)),f)
    if not rvonly:A=design(x.t,x.err,x.qa,np.c_[x.S,x.C],f)
    V=V.copy();Y=Y.copy()
    out=[]; block=[]
    def power(d,y):
        return np.sum((d.reshape(-1,d.shape[-1])@y).reshape(d.shape[0],d.shape[1],-1)**2,axis=1)
    def remove(d,Y,idx):
        b=d[idx]
        c=(b@Y.T[:,:,None])
        Y-=(b.transpose(0,2,1)@c)[:,:,0].T
    for k in range(3):
        rv=power(R,V)
        sc=rv if rvonly else rv+np.minimum(45.,power(A,Y))
        for prev in block: sc[np.abs(f[:,None]/prev-1)<.07]=-np.inf
        ix=sc.argmax(axis=0)
        cols=np.arange(len(ix))
        best=sc[ix,cols];rvp=rv[ix,cols]
        ok=(best>=55)&(rvp>=22)
        out.append(np.c_[1/f[ix],rvp,best,ok])
        block.append(f[ix])
        remove(R,V,ix)
        if not rvonly: remove(A,Y,ix)
    return np.array(out)
def draw(x,rng,n):
    # states 0=null, 1=A, 2=B, 3=AB, 4=Jupiter + Saturn, 5=AB with independent poles.
    nn=6*n
    state=np.repeat(np.arange(6),n)
    L=[]
    for a0,a1,m0,m1 in [(1,4,.1,13),(4,8,.3,3)]:
        a,m,e,ci,w,om,phase=np.empty((7,nn))
        L.append([a,m,e,ci,w,om,phase])
        a[:]=np.exp(rng.uniform(np.log(a0),np.log(a1),nn))
        m[:]=np.exp(rng.uniform(np.log(m0),np.log(m1),nn))
        e[:]=rng.beta(.867,3.03,nn)
        ci[:]=rng.uniform(-1,1,nn)
        w[:],om[:],phase[:]=rng.uniform(0,2*pi,(3,nn))
    for q in L:
        hi=q[2]>.75
        while hi.any():
            q[2][hi]=rng.beta(.867,3.03,hi.sum());hi=q[2]>.75
    a,m,e,ci,w,om,phase=L[0]; b,j,g,cj,v,O,ph=L[1]
    pair=(state==3)|(state==5)
    for _ in range(200):
        hill=((m+j)/(3*mj*x.M))**(1/3)*(a+b)/2
        bad=pair&((a*(1+e)>=b*(1-g))|((b-a)<np.sqrt(12)*hill))
        count=int(bad.sum())
        if not count: break
        a[bad]=np.exp(rng.uniform(0,np.log(4),count));b[bad]=np.exp(rng.uniform(np.log(4),np.log(8),count))
        m[bad]=np.exp(rng.uniform(np.log(.1),np.log(13),count));j[bad]=np.exp(rng.uniform(np.log(.3),np.log(3),count))
        e[bad]=rng.beta(.867,3.03,count);g[bad]=rng.beta(.867,3.03,count)
        for ecc in (e,g):
            while (ecc>.75).any(): ecc[ecc>.75]=rng.beta(.867,3.03,(ecc>.75).sum())
    assert not bad.any()
    solar=state==4
    a[solar]=5.204;m[solar]=1.;e[solar]=.0489
    b[solar]=9.583;j[solar]=.2994;g[solar]=.0565
    # Rotate the orbital normal of the second planet around that of the first.
    co=(state==3)|solar
    d=np.where(solar,np.deg2rad(1.25),rng.rayleigh(np.deg2rad(3),nn))
    phi=rng.uniform(0,2*pi,nn)
    si=np.sqrt(1-ci**2)
    cj[co]=(ci*np.cos(d)-si*np.sin(d)*np.cos(phi))[co]
    O[co]=(om+np.arctan2(np.sin(d)*np.sin(phi),si*np.cos(d)+ci*np.sin(d)*np.cos(phi)))[co]
    return state,L
def noise(x,z,tt,rng,n):
    # A sign flip per 60-day block preserves short residual correlations.
    group=np.unique(np.floor(tt*365.25/60),return_inverse=True)[1]
    signs=2*rng.integers(0,2,(group.max()+1,n),dtype=np.int8)-1
    return np.clip(z,-5,5)[:,None]*signs[group]+rng.normal(0,.25,(len(z),n))
def simulate(x,n,rng):
    st,L=draw(x,rng,n); nt=len(st)
    V=noise(x,x.zr,x.tr,rng,nt);Y=noise(x,x.za,x.t,rng,nt)
    Y[-4:]=rng.normal(size=(4,nt))
    truth=[]
    for k,elem in enumerate(L):
        mask=np.where(np.isin(st,([1,3,4,5] if k==0 else [2,3,4,5])))[0]
        a,m,e,ci,w,O,phase=[q[mask,None] for q in elem]
        mass=x.M+m/mj
        p=np.sqrt(a**3/mass); alpha=a*(m/mj)/mass
        K=2*pi*AU*alpha*np.sqrt((1-ci**2)/(1-e**2))/p
        tp=-p*phase/(2*pi)
        X,Z,_=orbit(x.t[None,:],p,e,w,tp)
        al=((x.S*np.cos(O)+x.C*np.sin(O))*X+(-x.S*np.sin(O)+x.C*np.cos(O))*Z*ci)
        Y[:,mask]+=(al*x.pl*alpha/x.err).T
        V[:,mask]+=(K*orbit(x.tr[None,:],p,e,w,tp)[2]/x.er).T
        true=np.full(nt,np.nan);true[mask]=p.ravel();truth.append(true)
    return st,L,truth,np.c_[x.yrv,V],np.c_[x.ya,Y]
def hits(out,p1,p2,tol=.15):
    first,second=[((abs(out[:,1:,0]/p-1)<tol)&(out[:,1:,3]>0)) for p in (p1,p2)]
    both=first.any(axis=0)&second.any(axis=0)
    ambiguous=both&((first|second).sum(axis=0)<2)
    if ambiguous.any():
        h=(abs(out[:,1:,0]/p1-1)<abs(out[:,1:,0]/p2-1))
        first[:,ambiguous]&=h[:,ambiguous];second[:,ambiguous]&=~h[:,ambiguous]
    return first.any(axis=0).astype(int)+2*second.any(axis=0).astype(int)
def assigned(search,planets,tol):
    # One peak cannot explain two signals. Maximize distinct matches first.
    import itertools
    ds=np.abs(search[:,0,None,0]/[p.period for p in planets]-1)
    good=(ds<tol)&(search[:,0,None,3]>0)
    rank=lambda z: (sum(good[i,j] for j,i in enumerate(z)), -sum(ds[i,j] for j,i in enumerate(z) if good[i,j]))
    match=max(itertools.permutations(range(3),len(planets)),key=rank)
    return [int(good[i,j]) for j,i in enumerate(match)]
def run(args):
    name,n=args; x=md.observations(name);rng=np.random.default_rng(172906+int(x.row.hip))
    state,L,truth,V,Y=simulate(x,n,rng)
    combined=blind(x,V,Y)
    rv=blind(x,V,Y,True)
    rec=hits(combined,*truth)
    out=x.info.copy()
    out['raw_peaks']=int(combined[:,0,3].sum())
    out['null_peaks']=int((combined[:,1:n+1,3]>0).any(axis=0).sum())
    for k in range(3):
        for j,z in enumerate(('Pyr','rvpower','score','accept')):
            out[z+str(k+1)]=combined[k,0,j]
    for label,search,tol in [('det',combined,.15),('rv',rv,.15),('tight',combined,.10)]:
        for p,hit in zip(x.planets,assigned(search,x.planets,tol)):
            out[label+p.j]=hit
    data={'state':state,'recovered':rec,'rv_only':hits(rv,*truth),'tight':hits(combined,*truth,tol=.10),'null_trigger':(combined[:,1:,3]>0).any(axis=0)}
    for j,vals in enumerate(L):
        for k,z in zip('ame',vals[:3]):
            data[k+str(j+1)]=np.where(np.isfinite(truth[j]),z,np.nan).astype('f4')
    return out,pd.DataFrame(data).assign(name=name)
if __name__=='__main__':
    names=md.load();n=int(sys.argv[1]); names=sys.argv[2:] or names
    records=[];sims=[]
    t=time.time()
    with get_context('fork').Pool(6) as pool:
        for i,(r,s) in enumerate(pool.imap(run,[(k,n) for k in names],chunksize=2)):
            records.append(r);sims.append(s)
            if i%30==0:print(i,round(time.time()-t,2),flush=True)
    d=pd.DataFrame(records)
    sim=pd.concat(sims,ignore_index=True)
    print('summary',d[['nr','ng','nh','cat','null_peaks']].sum(),flush=True)
    print(pd.crosstab(sim.state,sim.recovered))
    print(pd.crosstab(sim.state,sim.rv_only))
    d.to_csv('results/windows.csv',index=False)
    sim.to_parquet('results/trials.parquet',compression='zstd')
