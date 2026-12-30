"""Conditional recovery of the 21.15 d catalogue orbit of HD 221356 D.
Integrate both stellar and secondary jitter. Compare the same observations
under different hypotheses. The fitted catalogue parameters are never
added as independent data. The period, eccentricity and phase came from the
same data. Treat this entire calculation as an internal diagnostic.
"""
from pathlib import Path
import os,sys,math
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'paired'))
import likelihood as ll,extended as ex,check,catalogue
import numpy as np
from scipy.special import logsumexp
from scipy.linalg import solve_triangular
from likelihood import read,write,T
ll.lib=lambda make=ll.lib:make('anchors.so')
tab={v['transit']:v for v in read(here/'windows/hd221356_B_effect.csv')}
cat=next(v for v in read(ll.D/'nss.csv') if v['key']=='hd221356')
assert len(tab)==31
suspects={k for k,s in tab.items() if float(s['abs_asym'])>=3}
assert len(suspects)==5
assert suspects=={k for k,s in tab.items() if abs(float(s['shift']))<2500}
assert all(t['complete']=='1' and t['g_shift'] and t['m_shift'] for t in tab.values())
order=sorted(suspects,key=lambda k:int(tab[k]['rank']))
def select(cut,attrs):
    B=[t['transit_id'] for t in attrs if t['body']=='B']
    if cut=='all':omit=set()
    elif cut=='safe':omit=suspects
    elif cut=='angle':omit={k for k,s in tab.items() if abs(float(s['shift']))<1500}
    elif cut.startswith('omit'):omit={B[int(cut[4:])]}
    elif cut.startswith('back'):omit=suspects-{order[int(cut[4:])]}
    else:raise ValueError(cut)
    return np.array([x['transit_id'] not in omit for x in attrs]),omit
def build(cut='all',harmonics=False,mode='hip'):
    s='hd221356'+('-hip' if mode!='nohip' else '')+('-angle' if harmonics else '')
    if mode=='median':s+='-median'
    if mode=='strict':s+='-strict'
    base=ex.Extended(s,0);nss=ex.Extended(s+'-nss',0)
    p=base.vector(np.full(base.dim,.5)).copy();p[4:6]=0.
    A,y,S=check.design(base,p)
    F=np.vstack((base.cols,np.zeros((len(y)-len(base.data),base.extra))))
    L=np.vstack((nss.cols[:,-4:]/3.,np.zeros((len(y)-len(base.data),4))))
    W=np.zeros((len(y),4))
    for i,r in enumerate(base.attrs):
        if r['body']!='B':continue
        t=tab[r['transit_id']]
        W[i]=[float(t[k]) for k in ['g_shift','m_shift','g_applied','med_asymmetry']]
    X,V=catalogue.ref(cat,base.data[:,0])
    assert abs(np.linalg.norm(V)-np.linalg.norm(V.ravel()))<1.e-8
    J=np.flatnonzero(base.data[:,9])
    keep,omit=select(cut,base.attrs);idx=np.r_[keep,np.ones(len(y)-len(keep),bool)]
    b=base.data[:,7];sj=np.zeros((2,len(y)));sj[0,:base.nGaia]=1-b[:base.nGaia];sj[1,:base.nGaia]=b[:base.nGaia]
    C=np.c_[F,A,L,W,y]
    return dict(C=C[idx],s=np.diag(S)[idx],pa=np.flatnonzero(idx[J]&idx[J-1]),
         pairs=np.cumsum(idx)[J[idx[J]&idx[J-1]]]-1,cm=base.meta[4],sj=sj[:,idx],K=base.K+base.extra,
         A=base.K,base=base,nss=nss,ephem=V.ravel(),cut=cut,omit=' '.join(sorted(omit)),
         nB=int(sj[1,idx].sum()),nA=int(sj[0,idx].sum()),mode=mode,angle=int(harmonics))
def reduce(d,sA,sB):
    C=d['C'];m=d['K'];n=len(C);nf=m-d['A']
    # Whiten all simultaneous measurements together, including their
    # cross-component calibration covariance. Omitting one leaves the
    # marginal variance of its mate intact.
    v=d['s']+np.array([sA*sA,sB*sB])@d['sj']
    x=C.copy()
    j=d['pairs']
    if len(j):
        rho=d['cm']/v[j-1]
        x[j]-=rho[:,None]*C[j-1]
        v[j]-=rho*d['cm']
    u=1./np.sqrt(v);x*=u[:,None]
    if nf:
        x=np.vstack((x,np.eye(nf,x.shape[1])))
    R=np.linalg.qr(x,mode='r')
    K=R[m:,m:]
    logc=-.5*(n-d['A'])*math.log(T)+np.log(u).sum()-np.log(np.abs(np.diag(R)[:m])).sum()
    return logc,K
def compare(d,l,R):
    # Last 9 columns are the 4 Thiele-Innes templates, 4 template
    # corrections to the measurements and the actual data.
    H=R[:,:4];Y=R[:,-1];P=R[:,4:8];E=d['ephem']
    assert len(E)==4
    r=[]
    for name in ('raw','G','M','part','gfit','mfit','rawW'):
        if name in ('G','M','part'):z=Y+P[:,['G','M','part'].index(name)]
        else:z=Y
        U=np.eye(len(Y));base=l
        if name in ('gfit','mfit','rawW'):
            a=-P[:,['gfit','mfit','part','rawW'].index(name)]
            if name=='rawW':a*=-.50
            q=1.+a@a;U-=np.outer(a,a)/q;base-=.5*np.log(q)
            w=a@z/q;ws=1./math.sqrt(q)
        else:w=ws=0.
        B=H.T@U@H;h=H.T@U@z
        ln0=base-.5*z@U@z
        # Four unconstrained coefficients at fixed ephemeris, each
        # Normal(0, 3 mas). Also recover the exact fixed orientation.
        cov=np.linalg.inv(B+np.eye(4)/9.);a0=cov@h
        ln1=ln0+.5*(a0@h+np.linalg.slogdet(cov)[1])-4.*np.log(3.)
        fix=ln0+E@h-.5*E@B@E
        v=1./(1+E@B@E);k=(E@h)*v
        proj=ln0+.5*(k*k/v+math.log(v))
        r.append((ln0,ln1,fix,proj,k,v,w,ws,*a0,*cov.ravel()))
    return r
names=['raw','G','M','part','gfit','mfit','rawW']
def solve(d,ngrid,validate=False):
    nodes,weights=np.polynomial.legendre.leggauss(ngrid)
    s=.012*np.exp(.5*(1+nodes)*math.log(50./.012))
    a,b=map(np.ravel,np.meshgrid(s,s))
    logw=np.log(np.outer(weights,weights).ravel()/4.)
    result=[];err=[]
    for j,(x,y) in enumerate(zip(a,b)):
        c,K=reduce(d,x,y)
        v=compare(d,c,K)
        result.append(v)
        if validate and d['cut']=='all' and j in (0,len(a)//3,len(a)//2+3,len(a)-1):
            for i,h in enumerate([d['base'],d['nss']]):
                p=h.vector(np.full(h.dim,.5)).copy()
                p[4:6]=x,y
                ref=h.direct(p,4)[0]
                err.append(abs(ref-v[0][i]))
    assert max(err,default=0.)<5.e-6,err
    out=[]
    for t,u in zip(names,np.stack(result,axis=1)):
        ln=logsumexp(u[:,:4]+logw[:,None],axis=0)
        w=np.exp(u[:,:4]+logw[:,None]-ln)
        q=w[:,1];coef=q@u[:,8:12]
        cov=(q@u[:,12:]).reshape(4,4)
        cov+=(u[:,8:12].T*q)@u[:,8:12]-np.outer(coef,coef)
        k=w[:,3]@u[:,4];ks=np.sqrt(w[:,3]@(u[:,5]+u[:,4]**2)-k*k)
        gw=w[:,0]@u[:,6];gs=np.sqrt(max(0.,w[:,0]@(u[:,7]**2+u[:,6]**2)-gw*gw))
        m={k:d[k] for k in ['cut','omit','mode','angle','nB','nA']}
        m.update(law=t,grid=ngrid,err=max(err,default=0.),ln0=ln[0],ln1=ln[1],fixed=ln[2],scaled=ln[3],
            delta=ln[1]-ln[0],d_fixed=ln[2]-ln[0],d_scaled=ln[3]-ln[0],
            factor=k,sigma=ks,background=gw,b_sigma=gs,
            alpha_mean_sky=np.linalg.svd(coef.reshape(2,2),compute_uv=False)[0],
            sA0=w[:,0]@a,sB0=w[:,0]@b,sA1=q@a,sB1=q@b)
        for i,l in enumerate('BGA F'.replace(' ','')):
            m[l]=coef[i];m['sig'+l]=math.sqrt(cov[i,i])
        out.append(m)
    return out
def jobs():
    out=[('all',a,m) for a in [0,1] for m in ['hip','strict','median','nohip']]
    out+=[('safe',a,m) for a in [0,1] for m in ['hip','strict','median','nohip']]
    out+=[('back'+str(i),0,'hip') for i in range(5)]
    out+=[('omit'+str(i),0,'hip') for i in range(31)]
    return out
if __name__=='__main__':
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    allcases=jobs()
    a,b=int(sys.argv[1]),int(sys.argv[2]);sel=int(sys.argv[3]) if len(sys.argv)>3 else i
    dest=here/'clock';dest.mkdir(exist_ok=True)
    for j in range(sel,len(allcases),int(sys.argv[4]) if len(sys.argv)>4 else len(allcases)):
        d=build(*allcases[j])
        u=solve(d,a,True);v=solve(d,b)
        for x,y in zip(u,v):
            y.update(check=abs(x['delta']-y['delta']),log_norm_err=abs(x['ln0']-y['ln0']),err=x['err'])
        print(j,d['cut'],max(q['err'] for q in v),max(q['check'] for q in v),flush=True)
        if len(sys.argv)>3:
            for q in v:print(q['law'],*(round(q[k],4) for k in ['delta','d_fixed','factor','sigma','alpha_mean_sky','sB0','sB1','background']))
        else:write(dest/('orbit_%d.csv'%j),v)
