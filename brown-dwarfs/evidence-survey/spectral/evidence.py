"""Evidence of a direct B velocity variation with annual, seasonal and atmospheric controls.
Scrambled Sobol importance integration with a fully normalized broad log-period component.
A flat offset cancels in each comparison, including the prediction of a block of nights.
"""
from disjoint import D,save
import numpy as np,csv,sys,time
from scipy.stats import qmc
from scipy.special import logsumexp
from scipy.linalg import cho_factor,cho_solve
TAU=2*np.pi
def read(name):return list(csv.DictReader(open(D/(name+'.csv'))))
def column(rows,k):return np.array([float(r[k]) for r in rows])
def data(name):
    h=read('epochs')
    if name.startswith('pub'):
        i=23 if name=='pub23' else 21
        t,y,e=np.loadtxt(D/'published.dat').T[:,:i]
        b=column(read('cd_earth'),'bary')[:i]
        if i<23:
            hd=[r for r in h if r['published']=='1']
            assert np.max(abs(t-column(hd,'bjd')))<.005
        else:hd=None
    else:
        q=[r for r in read('velocities') if r['series']==name and h[int(r['index'])]['published']=='1']
        t,y,e=[column(q,k) for k in ['t','y','err']]
        # A common 60 m/s per-night component is an assumption, not another spectrum.
        e=np.hypot(e,60.)
        hd=[h[int(r['index'])] for r in q]
        b=column(hd,'BERV')
    keep=np.isfinite(y+e)
    assert np.all(keep) and np.all(np.diff(t)>0)
    season=np.where(t<2460500,1,np.where(t<2460900,2,3))
    return t-2460230.,y,e,b,season,hd
def nuisance(name,mode,d):
    t,y,e,b,s,h=d;z=[]
    if name.startswith('external'):z+=[(s==1)*500.]
    if mode in ('BERV','atmos','flex','seasons'):z+=[b*20.]
    if mode=='flex':
        z+=[(b/10.)**2*140.,np.cos(TAU*t/365.25)*180.,np.sin(TAU*t/365.25)*180.]
    if mode=='annual':
        z+=[v(TAU*k*t/365.25)*180. for k in [1,2] for v in [np.cos,np.sin]]
    if mode in ('seasons','atmos'):
        if not name.startswith('external'):z+=[(s==1)*200.]
        z+=[(s==3)*200.]
    if mode=='atmos':
        assert h
        for k in ('airmass','water','wave_shift','width','line_rms'):
            u=column(h,k);z+=[100.*(u-u.mean())/u.std()]
    if mode not in ('offset','BERV','atmos','flex','annual','seasons'):raise ValueError(mode)
    return np.array(z).T if z else np.empty((len(y),0))
def orbit(t,p,e,phase):
    u=TAU*(t[None,:]/p[:,None]+phase[:,None])
    a=e[:,None];E=u+.85*a*np.sign(np.sin(u))
    for _ in range(11):
        de=(E-a*np.sin(E)-u)/(1-a*np.cos(E))
        E-=de
        if abs(de).max()<2.e-11:break
    assert np.max(abs(E-a*np.sin(E)-u))<1.e-8
    return np.stack([(1.-a*a)*np.cos(E),np.sqrt(1-a*a)*np.sin(E)],-1)/(1-a*np.cos(E))[:,:,None]
def proposal(x,edges,rates):
    y=np.log(np.array(edges))
    c=np.r_[0.,np.cumsum(rates)];c[-1]=1.
    k=np.searchsorted(c[1:],x)
    return np.exp(np.interp(x,c,y)),np.log(((np.diff(y)/np.diff(c))[k])/(y[-1]-y[0]))
def bank(u,kind):
    a=np.zeros(len(u));p=a;e=a;q=a;phase=a;lj=a
    jit=500.**u[:,0]
    if kind in ('E','CC','EC','C'):
        p,lj=proposal(u[:,1],[10,104,123,150,164,178,194,270,380,800],[.15,.075,.035,.05,.49,.06,.035,.065,.04])
    if kind in ('E','EC'):
        e=.8*u[:,2];phase=u[:,3]
    if kind in ('CC','EC'):
        q,lp=proposal(u[:,4],[60,68,74,82,93,102,120],[.08,.14,.10,.45,.12,.11])
        lj=lj+lp
    if kind=='sixmonth':p=a+365.25/2;e=.8*u[:,2];phase=u[:,3]
    return np.column_stack([jit,p,e,phase,q]),lj
def matrix(t,A,par,kind):
    n=len(par);X=[np.broadcast_to(A[None,:,:],(n,*A.shape))]
    if kind!='null':X.append(orbit(t,*par[:,1:4].T)*300.)
    if kind in ('CC','EC'):X.append(orbit(t,par[:,4],par[:,4]*0.,par[:,4]*0.)*140.)
    return np.concatenate(X,axis=2)
def like(y,sig,jit,X,post=False):
    w=1./(sig[None,:]**2+jit[:,None]**2)
    G=w.sum(1);v=w/G[:,None]
    Z=np.einsum('ij,ijk->ik',v,X)
    loc=v@y;Y=y-loc[:,None]
    U=X-Z[:,None,:]
    T=U.transpose(0,2,1)*w[:,None,:]
    H=T@U+np.eye(X.shape[-1])
    B=np.einsum('ijk,ik->ij',T,Y)
    C=np.linalg.cholesky(H)
    b=np.linalg.solve(C,B[...,None])[...,0]
    det=np.log(G)-np.log(w).sum(1)+2*np.log(np.diagonal(C,axis1=1,axis2=2)).sum(1)
    ll=-.5*((w*Y*Y).sum(1)-np.sum(b*b,axis=1)+det+(len(y)-1)*np.log(TAU))
    if post:return ll,C,b,Z,loc,G
    return ll
def direct(y,sig,jit,X):
    C=X@X.T+np.diag(sig**2+jit**2);V=np.linalg.inv(C)
    B=V.sum();m=(V@y).sum()/B
    return -.5*((y-m)@V@(y-m)+np.log(B)+np.linalg.slogdet(C)[1]+(len(y)-1)*np.log(TAU))
def quant(x,w):
    ix=x.argsort();v=w[ix]
    return np.interp([.16,.5,.84],(v.cumsum()-.5*v)/v.sum(),x[ix])
def tasks():
    ans=[('pub23',x) for x in ('offset','BERV','seasons','annual','flex')]
    for a in ('pub21','refined','external0.9'):
        ans+=[(a,x) for x in ('offset','BERV','atmos','annual')]
    return ans+[('external0.97','atmos'),('external0.78','atmos')]
def bands():
    return [('all',10.,800.),('target',150.,200.),('short_alias',105.,125.),('long_alias',285.,365.),('close',164.,178.)]
def trial(i,rep,lvl):
    name,mode=tasks()[i]
    d=data(name);t,y,e,berv,season,aux=d
    A=nuisance(name,mode,d)
    masks={'full':season>0,'last':season!=3,'first':season!=1,'middle':season!=2}
    if name!='pub23' or mode not in ('offset','BERV','annual'):
        masks={k:v for k,v in masks.items() if k in ['full','last']}
    seed=813700+100*rep+i
    U=qmc.Sobol(d=5,scramble=True,seed=seed).random_base2(lvl)
    out=[];nn=len(U)
    for kind in ['null','E','C','sixmonth','CC','EC']:
        if kind in ['CC','EC'] and not (name=='pub23' or (name=='refined' and mode in ['offset','BERV'])):continue
        par,lj=bank(U,kind);ls={}
        n=nn if kind!='null' else min(16384,nn)
        for k in masks:ls[k]=np.empty(n)
        for st in range(0,n,2048):
            j=slice(st,min(n,st+2048));P=par[j]
            X=matrix(t,A,P,kind)
            for lab,ok in masks.items():
                L=like(y[ok],e[ok],P[:,0],X[:,ok,:])
                if st==0:
                    np.testing.assert_allclose(L[0],direct(y[ok],e[ok],P[0,0],X[0,ok,:]),rtol=1.e-9,atol=1.e-7)
                ls[lab][j]=L+lj[j]
        for cut,lo,hi in bands():
            if cut=='all':hit=np.ones(n,bool);vol=1.
            elif kind not in ('null','sixmonth'):
                hit=(par[:n,1]>=lo)&(par[:n,1]<hi)
                vol=np.log(hi/lo)/np.log(800./10.)
            else:continue
            for lab,ok in masks.items():
                z=ls[lab][hit];lw=logsumexp(z)
                w=np.exp(z-lw);logz=lw-np.log(n*vol)
                r=dict(i=i,series=name,control=mode,kind=kind,period=cut,holdout=lab,rep=rep,seed=seed,n_train=int(ok.sum()),
                       n=n,n_hit=int(hit.sum()),lnz=logz,ess=1./(w@w),largest=w.max())
                for a,key in enumerate(['j','p','e','phase','q']):
                    if key=='phase':continue
                    for p0,v in zip(['16','50','84'],quant(par[:n,a][hit],w)):r[key+p0]=v
                out.append(r)
        print(i,rep,kind,round(out[-len(masks)]['lnz'],3),flush=True)
    save('cd_jobs_%02d_%d.csv'%(i,rep),out)
if __name__=='__main__':
    i=int(sys.argv[1]);n=len(tasks())
    trial(i%n,i//n,int(sys.argv[2]))

