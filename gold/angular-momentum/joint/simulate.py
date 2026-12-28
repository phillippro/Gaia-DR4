import os,sys,inspect
from pathlib import Path
root=Path(__file__).resolve().parent
os.chdir(root.parent.parent/'earth-jupiter')
sys.path.insert(0,os.getcwd())
import inject as I,model as md,fit
import numpy as np,pandas as pd
from multiprocessing import get_context
# Local copies of shared functions, changing only the two window limits.
def extend(module,func,old,new):
    source=inspect.getsource(func)
    assert source.count(old)==1
    ns=vars(module).copy()
    exec(source.replace(old,new),ns)
    return ns[func.__name__]
observations=extend(md,md.observations,'axis_med<8','axis_med<12')
blind=extend(I,I.blind,'x.M/10**3','x.M/15**3')
def j(m,a,e,M=1.):
    q=m/(1047.35*M)
    return q/(1+q)**1.5*np.sqrt(M*a*(1-e**2))*np.sqrt(1.3271244e20*149597870700)
JS=j(1.,5.204,.0489)+j(.2994,9.583,.0565)
def elements(M,r):
    # Stratified by scalar j and max eccentricity. Draw ordered noncrossing pairs.
    bins=[[] for _ in range(8)]
    for cycle in range(100):
        for pair in (0,1):
            if min(map(len,bins[4*pair:4*pair+4]))>=128: continue
            n=5000
            a,b=np.exp(r.uniform(0,np.log(12),(2,n)))
            m,k=np.exp(r.uniform(np.log(.25),np.log(13),(2,n)))
            e,g=r.beta(.867,3.03,(2,n))
            small=r.random(n)<.45
            e[small],g[small]=r.uniform(0,.0565,(2,small.sum()))
            if not pair:b*=0;k*=0;g*=0
            ok=(np.maximum(e,g)<.9)
            if pair:ok&=(a*(1+e)<b*(1-g))&(b-a>np.sqrt(12)*((m+k)/(3*1047.35*M))**(1/3)*(a+b)/2)
            cat=2*(j(m,a,e,M)+j(k,b,g,M)>JS)+(np.maximum(e,g)>.0565)
            for h in range(4):
                z=bins[4*pair+h]
                if len(z)<128:z.extend(np.stack([a,m,e,b,k,g],1)[ok&(cat==h)][:128-len(z)])
        if min(map(len,bins))>=128:break
    assert min(map(len,bins))==128
    return np.array(bins).reshape(-1,6)
def draw(x,r,n):
    global labels,tilt
    E=elements(x.M,r)
    E=np.vstack([np.zeros((n,6)),E,E[512:],E[512:],np.tile([5.204,1,.0489,9.583,.2994,.0565],(n,1))])
    labels=np.repeat(np.arange(18),n)
    st=np.select([labels==0,labels<=4,labels==17],[0,1,4],default=3)
    N=len(st)
    L=[[*E[:,k:k+3].T,r.uniform(-1,1,N),*r.uniform(0,2*np.pi,(3,N))] for k in [0,3]]
    c=L[0][3];O=L[0][5]
    v=r.uniform(0,2*np.pi,N)
    tilt=np.select([labels<5,labels<=8,labels<=12,labels<=16],[0,r.uniform(0,1.25,N),r.uniform(1.25,20,N),np.rad2deg(np.arccos(r.uniform(-1,np.cos(np.deg2rad(20)),N)))],default=1.25)
    d=np.deg2rad(tilt);s=np.sqrt(1-c*c)
    L[1][3]=c*np.cos(d)-s*np.sin(d)*np.cos(v)
    L[1][5]=O+np.arctan2(np.sin(d)*np.sin(v),s*np.cos(d)+c*np.sin(d)*np.cos(v))
    return st,L
I.draw=draw
def proxy(B,y,Q):
    # Simultaneously regress two along-scan templates. Use fitted orientation as a noisy statistic.
    H=B-Q@(Q.T@B)
    b=(np.linalg.pinv(H,rcond=1e-8)@y[...,None])[...,0].reshape(-1,2,4)
    X=b[:,:,0]+1j*b[:,:,1];Y=b[:,:,2]+1j*b[:,:,3]
    p=np.abs(X-1j*Y);m=np.abs(X+1j*Y)
    c=(p-m)/np.maximum(1e-20,p+m);s=np.sqrt(1-c*c)
    return np.rad2deg(np.arccos(np.clip(c.prod(1)+s.prod(1)*np.cos(np.diff(np.angle(X),axis=1)[:,0]),-1,1)))
def run(name):
    x=observations(name);r=np.random.default_rng(53100+int(x.row.hip))
    st,L,P,V,Y=I.simulate(x,128,r)
    out=blind(x,V,Y);rec=I.hits(out,*P);tight=I.hits(out,*P,tol=.10)
    ix=np.where((rec==3)|(tight==3))[0]
    est=np.full(len(st),np.nan)
    A=[]
    for k in (0,1):
        e,w,ph=[L[k][l][ix,None] for l in (2,4,6)]
        p=P[k][ix,None]
        X,Z,_=md.orbit(x.t,p,e,w,-ph*p/(2*np.pi))
        A.extend([x.S*X,x.C*X,x.S*Z,x.C*Z])
    if len(ix):est[ix]=proxy(np.stack(A,axis=-1)/x.err[None,:,None],Y[:,ix+1].T,x.qa)
    rows=[]
    if x.planets:
        good=I.assigned(out,x.planets,.15);strict=I.assigned(out,x.planets,.10)
        angle=proxy(np.column_stack([p.A for p in x.planets])[None,:,:]/x.err[None,:,None],x.ya[None,:],x.qa)[0] if len(x.planets)==2 else np.nan
        for p,h,t in zip(x.planets,good,strict):
            rows.append(dict(name=name,idx=int(p.j),hit=h,tight=t,proxy=angle,axis=p.a,emin=p.orb[1],msini=p.ms))
    data=dict(name=name,cell=labels,rec=rec,tight=tight,angle=tilt,proxy=est,trigger=(out[:,1:,3]>0).any(0))
    for k in (0,1):
        a,m,e=L[k][:3]
        data['j'+str(k)]=j(m,a,e,x.M)/JS
        data['e'+str(k)]=e
        data['m'+str(k)]=m
        data['a'+str(k)]=a
    return pd.DataFrame(data),rows
if __name__=='__main__':
    md.load();observations.__globals__.update({k:v for k,v in vars(md).items() if k!="observations"})
    s=pd.read_csv(root.parent/'observations.csv',dtype={'name':str})
    names=list(s[s.M.between(.9,1.1)&(s.name!='33636')].name)
    assert len(names)==192
    with get_context('fork').Pool(5) as pool:results=list(pool.imap(run,names))
    pd.concat([a for a,b in results],ignore_index=True).to_parquet(root/'trials.parquet')
    pd.DataFrame(sum([b for a,b in results],[])).to_csv(root/'screen.csv',index=False)
