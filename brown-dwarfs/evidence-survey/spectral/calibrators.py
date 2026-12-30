"""CD−35 2722 design. Simulate joint optical calibration and spectroscopy.
Score marginalizes over common precision and one additional bad visit.
Pilot and draws are separate. This file never reads the outcomes of searches
to pick a calendar or an orbit. Test data are simulated, not telescope data.
"""
from resilient import *
from scipy.special import logsumexp
ROOT=D/'profiles'/'precision'
OUT=D.parent/'outputs'/'precision'
SINGLE=(0.,200.,500.,1000.,2700.)
PS=np.array([.8,.05,.05,.05,.05])
SCALE=np.array([0.,100.,200.,400.])
PF=np.array([.55,.2,.15,.1])
LABELS=('legacy','night','free','ref6','ref24','strict24')
# Clean data, calibration grid, interior checks, and two misspecification tests.
SCENS=[(0,x,'one') for x in [0,100,200,350,500,750,1000,1700,2700]]+[
       (x,0,'one') for x in [50,100,150,200,300,400]]+[
       (x,500,'one') for x in [100,200,400]]+[(100,2700,'one'),(200,1000,'one'),
       (0,100,'season'),(0,400,'season'),(0,500,'two')]
def spec(label):
    f,e,t=label
    if t!='one':return 'outside'
    if f==0 and e in SINGLE:return 'single'
    if f in SCALE and e in (0,500):return 'grid'
    return 'interior'
def settings():
    sets=designs()
    out=[]
    # Choose loss using only the training ranks.
    for label in ('worst6','worst7'):
        pr=next(r for r in readrisk('programs') if r['program']==label)
        for loss in (-1,int(pr['lost'])):
            for model in (['100','late','30'] if label=='worst6' and loss==-1 else ['100']):
                i,= [i for i,(r,B,E,sky) in enumerate(sets)
                        if (r['program'],r['lost'],r['model'],r['data'],r['fit'],r['sigv'])==
                           (label,loss,model,'veo','offset',50)]
                out.append((i,*sets[i]))
    assert len(out)==6
    return out
def savep(tag,data):
    ROOT.mkdir(exist_ok=True,parents=True)
    dest=ROOT/(tag+'.csv')
    with dest.with_suffix('.tmp').open('w',newline='') as f:
        w=csv.DictWriter(f,list(data[0]));w.writeheader();w.writerows(data)
    dest.with_suffix('.tmp').replace(dest)
def prep(x,G):
    # Project a 2D calibration excursion separately at each date into
    # whitened contrasts. Diagonalize the 2x2 update before scoring.
    u,C=x;L=np.linalg.cholesky(C)
    A=solve_triangular(L,np.eye(len(L)),lower=True)
    M=(A@G).reshape(len(A),2,-1).transpose(2,0,1)
    eig,R=np.linalg.eigh(M.transpose(0,2,1)@M)
    assert eig.min()>0.
    S=(M@R).transpose(1,0,2).reshape(len(A),-1)
    q=np.asarray(SINGLE[1:])[:,None,None]**2
    z=1+eig[None,:,:]*q
    return u,A,-np.log(L.diagonal()).sum(),S,.5*q/z,-.5*np.log(z).sum(2)
def density(x,coef,previous=False):
    u,A,c,S,wt,k=coef
    w=(x-u)@A.T
    base=c-.5*(w*w).sum(1)
    a=((w@S)**2).reshape(len(x),-1,2)
    q=np.einsum('bij,pij->bpi',a,wt)+k
    p=np.log(PS[1:]/q.shape[-1])
    r=base+np.logaddexp(np.log(PS[0]),logsumexp((q+p[None,:,None]).reshape(len(x),-1),axis=1))
    if not previous:return r
    other=base+np.logaddexp(np.log(.8),np.log(.2/q.shape[-1])+logsumexp(q[:,-1,:],axis=1))
    return r,other
def matrices(m,setting):
    idx,r,B,E,sky=setting
    M,W=data_plan(r,B,E,sky)
    a={}
    for j,v in enumerate(SCALE):
        for k in ('response','steady','target'):
            u,C=measure(m[k],B,E)
            a[j,k]=prep((u,C+v*v*W@W.T),W)
    return a,M,W,np.linalg.eigvalsh(models[r['model']])
def controls(S,E):
    # S[:,q,axis] is the SUM of squared residuals of 6 then 24 independent
    # external positions in the principal axes of the same camera error.
    v=E[None,:]+SCALE[:,None]**2
    return -.5*(np.einsum('nqa,pa->nqp',S,1./v)+np.asarray([6.,24.])[None,:,None]*np.log(v).sum(1)[None,None,:])
def stat(y,S,Z):
    a,_,_,E=Z
    plus=[];minus=[]
    for j in range(len(SCALE)):
        if j==0:
            x,y0,z=[density(y,a[j,k],True) for k in ('response','steady','target')]
            legacy=z[1]-np.logaddexp(x[1],y0[1])+np.log(2.)
            x,y0,z=x[0],y0[0],z[0]
        else:
            x,y0,z=[density(y,a[j,k]) for k in ('response','steady','target')]
        plus.append(z)
        minus.append(np.logaddexp(x,y0)-np.log(2.))
    sat,null=np.stack(plus,1),np.stack(minus,1)
    c=controls(S,E)
    mix=np.log(PF)[None,None,:]+np.concatenate([np.zeros((len(y),1,len(PF))),c],axis=1)
    alt=logsumexp(mix+sat[:,None,:],axis=-1)
    ref=logsumexp(mix+null[:,None,:],axis=-1)
    # Last decision is explicitly restricted to the quoted precision.
    result=np.column_stack([legacy,sat[:,0]-null[:,0],alt-ref,sat[:,0]+c[:,1,0]-ref[:,2]])
    assert np.isfinite(result).all()
    return result
def exact(y,S,m,setting):
    i,r,B,E,sky=setting
    _,W=data_plan(r,B,E,sky)
    high=[]
    for k in ('response','steady','target'):
        u,C=measure(m[k],B,E)
        modes=[]
        for j,f in enumerate(SCALE):
            V=C+W@W.T*f*f
            ll=[score(y,(u,V))+np.log(PS[0])]
            for a,s in enumerate(SINGLE[1:],1):
                for date in range(len(sky)):
                    g=W[:,[date,date+len(sky)]]*s
                    ll.append(score(y,(u,V+g@g.T))+np.log(PS[a]/len(sky)))
            modes.append(logsumexp(ll,axis=0))
        old=train_scores(m,{i:(r,B,E,sky)})[i,k]
        high.append(np.column_stack([fast(y,old)]+modes))
    x,z,t=high;b=logsumexp([x,z],axis=0)-np.log(2.)
    hits=[t[:,0]-b[:,0],t[:,1]-b[:,1]]
    a=np.linalg.eigvalsh(models[r['model']])
    for h,n in enumerate((0,6,24)):
        w=np.zeros((len(S),len(SCALE)))
        if n:
            for j,f in enumerate(SCALE):
                for ax in (0,1):
                    v=f*f+a[ax]
                    w[:,j]-=.5*(S[:,h-1,ax]/v+n*np.log(v))
        p=w+np.log(PF)
        d=logsumexp(p+b[:,1:],axis=1)
        hits.append(logsumexp(p+t[:,1:],axis=1)-d)
    hits.append(w[:,0]+t[:,1]-d)
    return np.array(hits).T
def verify():
    m,_,h=trained()
    rng=np.random.default_rng(193734)
    checks=[]
    for j,s in enumerate(settings()):
        i,r,B,E,sky=s
        Z=matrices(m,s)
        u,C=measure(m['target'],B,E)
        raw=rng.normal(size=(40,len(u)))@np.linalg.cholesky(C).T+u
        raw[20:]+=rng.normal(size=(20,len(u)))*500.
        S=np.cumsum(rng.normal(size=(40,24,2))**2,1)[:,[5,23]]*Z[3]
        d=stat(raw,S,Z)
        ref=exact(raw,S,m,s)
        for h,z in enumerate(LABELS):
            dif=max(abs(d[:,h]-ref[:,h]))
            assert dif<1.e-6,(j,z,dif)
            checks.append(dict(design=j,index=i,score=z,error=dif,**r))
    savep('checks',checks)
    print(len(checks),max(x['error'] for x in checks),flush=True)
if __name__=='__main__' and sys.argv[1]=='verify':verify()

def member(j):
    if isinstance(j,str):j=cases.index(j)
    return cases[j]
def where(z,k,rep):return OUT/f'matrix_{z}_{k}_{rep}.npy'
def compute(design,k):
    # Different noise from the first campaign test. Reuse orbital draws
    # 3 and 4, so this checks the proposed rule on the same fit family.
    m,_,h=trained()
    setting=settings()[design]
    i,r,B,E,sky=setting
    Z=matrices(m,setting);_,M,W,ev=Z
    OUT.mkdir(exist_ok=True,parents=True)
    I=np.array(sky)
    for rep in [3,4]:
        a=load(k,rep)
        N=len(a['mean'])
        tmp=where(design,k,rep).with_suffix('.tmp')
        dest=np.lib.format.open_memmap(tmp,mode='w+',dtype='f4',shape=(len(worlds),len(SCENS),N,len(LABELS)))
        for g,world in enumerate(worlds):
            rng=np.random.default_rng(48803018+rep*19549+317*g+2293*cases.index(k))
            X,L=draw(a,world,h,rng,1)
            L[:,:3*T]=(np.linalg.inv(np.linalg.cholesky(F))@L[:,:3*T].reshape(N,3,T)).reshape(N,3*T)
            y=X@B.T+L@M.T
            common=(rng.normal(size=(N,2*T)))[:,np.r_[I,I+T]]@W.T
            pickup=rng.uniform(size=(N,T))[:,I].argsort(axis=1)[:,:2]
            glitch=rng.normal(size=(N,2*T))[:,np.r_[I,I+T]]
            corrupt=np.tile(np.eye(len(I))[pickup[:,0]],(1,2))
            one=glitch*corrupt@W.T
            two=one+glitch*np.tile(np.eye(len(I))[pickup[:,1]],(1,2))@W.T
            jump=(rng.normal(size=(N,2,1))*(I>=7)[None,None,:]).reshape(N,-1)@W.T
            # The same independent Gaussian deviates set the residuals of
            # the new controls, under the correct overall quoted precision.
            ref=np.cumsum(rng.normal(size=(N,24,2))**2,1)[:,[5,23]]
            for q,(f,e,t) in enumerate(SCENS):
                d=y+common*f+{'one':one,'two':two,'season':jump}[t]*e
                dest[g,q]=stat(d,ref*(ev+f*f),Z)
            print(design,k,rep,world,flush=True)
        assert np.isfinite(dest).all()
        dest.flush();del dest
        tmp.replace(where(design,k,rep))
if __name__=='__main__' and sys.argv[1]=='compute':
    j=int(os.environ['SLURM_ARRAY_TASK_ID'])
    compute(j//len(cases),member(j%len(cases)))
