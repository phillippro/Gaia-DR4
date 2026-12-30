"""Independent measurement of the velocity normalization around Gaia-3 b.

Use a mixture of Student densities trained on independent exploration
paths. Retain the entire rectangular prior in the proposal. Include all
rejected draws in the normalizer, keep the actual proposal in every weight.
The only reported evidence for the short periastron season is conditional.
"""
from velocities21 import *
from scipy.special import gammaln,ndtri,gammaincinv
from scipy.stats import qmc
from scipy.linalg import solve_triangular
SAVE=ROOTV.parent/'vcheck'
SV=HERE/'velcheck'
def train(name,ids,which):
    U=[];W=[]
    for r in ids:
        with np.load(vfile(name,r))as a:
            U.append(a['U']);W.append(a['w'])
    x=np.vstack(U);w=np.concatenate(W)/len(W)
    if name!='core':
        v=RV(name)
        # Map the independent, narrow search onto the broad core cube.
        assert name=='focus'
        p=np.stack([v.decode(z).copy()for z in x])
        x[:,0]=(p[:,0]-270.)/130.
        x[:,1]=p[:,1]/.99
        x[:,2]=p[:,2]/30.+.5
    assert len(x)==len(w) and abs(w.sum()-1)<1.e-9
    if which=='trim':
        close=abs(x[:,0]-(331.53-270)/130)<.5/130
        w*=close;w/=w.sum()
    mean=w@x
    dev=x-mean
    cov=dev.T@(dev*w[:,None])
    return mean,cov
def prior(n,seed,trainer):
    # A scrambled Sobol draw includes random component selection. No
    # data-determined truncation, no clipping of out-of-bounds proposals.
    D=9
    u=qmc.Sobol(D+2,scramble=True,seed=seed).random_base2(n)
    x=u[:,2:].copy()
    mu,S=train(*trainer)
    L=np.linalg.cholesky(S)
    def tgen(df,scale,t):
        Z=ndtri(t[:,2:]);C=np.sqrt(gammaincinv(df/2,t[:,1])*2/df)
        return mu+scale*(Z@L.T)/C[:,None]
    def dens(df,scale,Q):
        norm=gammaln((df+D)*.5)-gammaln(df*.5)-D*.5*math.log(df*np.pi)-D*math.log(scale)-np.log(np.diag(L)).sum()
        return norm-.5*(df+D)*np.log1p(Q/(df*scale**2))
    modes=[(.50,12.,.90),(.32,6.,1.20),(.12,4.,1.9),(.05,3.,4.)]
    lo=0.
    for f,d,s in modes:
        i=(u[:,0]>=lo)&(u[:,0]<lo+f);lo+=f
        x[i]=tgen(d,s,u[i])
    j=(x.min(axis=1)>0.)&(x.max(axis=1)<1.)
    z=x[j]
    r=solve_triangular(L,(z-mu).T,lower=True)
    Q=np.einsum('ij,ij->j',r,r)
    proposal=np.full(len(z),math.log(1.-lo))
    for f,d,s in modes:proposal=np.logaddexp(proposal,math.log(f)+dens(d,s,Q))
    return z,proposal,mu,S
def eval_fast(v,z):
    # This call uses one set of exact normalized velocity residuals per
    # row. The independent, integrated activity correction uses a rank-one
    # expansion at fixed jitter with an offset projected out at every draw.
    active=v.activity
    v.activity=False
    a=np.fromiter((v.eval(q)for q in z),float,len(z))
    v.activity=active
    if active:
        obs=v.x[v.hn]
        i=v.names.index('HN')
        for k in range(0,len(a),4096):
            r=slice(k,k+4096);u=z[r]
            p=np.stack([v.decode(o).copy()for o in u])
            y=obs[None,:,1]-choose(obs[:,0],p)
            w=1./(obs[None,:,2]**2+p[:,5+i,None]**2)
            H=5.*v.a[v.hn]
            x=H[None,:]-(w@H/w.sum(1))[:,None]
            G=1.+(w*x*x).sum(1)
            a[r]+=.5*((w*x*y).sum(1)**2/G-np.log(G))
    return a
def integrate(index,power,trial):
    seed=151861+7281*index+77*int(trial)
    trainer=[('core',[0,2],'trim'),('core',[1,3],'trim'),('focus',[0,2],'all'),('focus',[1,3],'all')][index%4]
    start=time.time()
    n=1<<power
    z,d,mu,S=prior(power,seed,trainer)
    rng=np.random.default_rng(seed+154)
    v=RV('core')
    cols=['core','act','nosec','raw','asjd']
    a=eval_fast(v,z)
    p=np.stack([v.decode(x).copy()for x in z])
    edge=p[:,4]*p[:,0]*np.sqrt(1.-p[:,1]**2)/(1000.*T*KV)
    mass=minimum(.705,edge,np.ones_like(edge),p[:,0])
    out=[];saves={}
    for label in cols:
        h=RV(label);b=a if label=='core' else eval_fast(h,z)
        ww=b-d
        L=logsumexp(ww)-math.log(n)
        wt=np.exp(ww-L-math.log(n))
        assert abs(wt.sum()-1.)<1.e-8
        ess=1./(wt@wt)
        diff=[]
        for j in rng.choice(len(wt),size=12,p=wt):
            diff.append(abs(h.eval(z[j])-b[j]))
            diff.append(h.check(z[j]))
        assert max(diff)<1.e-5
        row=dict(rep=index,model=label,seed=seed,train=trainer[0]+str(trainer[1][0]),proposed=n,used=len(z),logz=L,ess=ess,highest=wt.max(),
            effective_fraction=ess/n,rough_se=np.sqrt(1./ess-1./n),diff=max(diff),peak=b.max(),mass331=wt@(abs(p[:,0]-331.53)<.5))
        for k,val in dict(P=p[:,0],e=p[:,1],t0=V0+p[:,2],omega=p[:,3]*360./T,K=p[:,4],a_sini=edge,m_edge=mass).items():qstats(row,k,wt,val)
        for j,k in enumerate(v.names):qstats(row,'jit'+k,wt,p[:,5+j])
        for k,m in [('focus',((p[:,0]>=320.)&(p[:,0]<=345.)&(abs(p[:,2])<=5)&(p[:,1]>=.5)))]:
            row['logz_'+k]=L+np.log(wt@m)+math.log(130.*.99*30/(25.*.49*10.))
        for k,o in [('phase',130.),('broad',1400.)]:
            row['logz_'+k+'_part']=L+np.log(wt@(30.*130./o/p[:,0]))
        if label in ['core','act']:
            # Equal-weight representatives, independent low-discrepancy
            # point sets for uncertainty propagation. Save no pseudo-data.
            N=min(65536,n)
            shifted=(rng.random()+np.arange(N))/N
            y=np.searchsorted(wt.cumsum(),shifted);rng.shuffle(y)
            saves[label]=p[y]
        row['seconds']=time.time()-start
        out.append(row)
        print(label,L,ess,wt.max(),row['P50'],row['seconds'],flush=True)
    tag=('smoke' if trial else 'independent')+'_'+str(index)
    SAVE.mkdir(exist_ok=True,parents=True);SV.mkdir(exist_ok=True)
    np.savez_compressed(SAVE/(tag+'.npz'),**saves,seed=seed,mean=mu,cov=S)
    write(SV/(tag+'.csv'),out)
if __name__=='__main__':
    integrate(int(os.environ.get('SLURM_ARRAY_TASK_ID',0)),int(sys.argv[1]),'--trial'in sys.argv)
