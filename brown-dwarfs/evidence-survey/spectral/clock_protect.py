"""Learn the velocity response to line shapes without the clock direction.
Use flat marginalization of the entire protected subspace, including the
noise-dependent determinant. Retain within-epoch and temporal covariance.
The ephemerides are retrospective, so no discovery significance follows.
"""
from clock_inject import cl,np,C,spec as pixel_spec
from scipy.linalg import null_space
from scipy.special import logsumexp,ndtr
from numpy.polynomial.legendre import leggauss
from pathlib import Path
import sys,os,csv,time
folder=cl.S/'protected'
def subset(k,held,tag=''):
    if tag!='':
        p=C/f'shift_{tag}_{k}.npz'
        B,M,G=pixel_spec(p,held)
    else:B,M,G=cl.spec(k,held)
    return B,M,G
def make_design(k,mode):
    if mode=='none':return np.empty((0,0))
    if k=='published':t=cl.Y[:,0];Q=cl.helmert(len(t))
    else:
        with np.load(cl.H/f'fit_{k}.npz') as f:t=f['time'];Q=cl.helmert(len(t))
    H=Q@(t-t.mean())[:,None]
    group=((t>2460500.).astype(int)+(t>2460900.).astype(int))
    if mode=='season':H=Q@np.eye(3)[group,:2]
    if mode=='year':
        y=2*np.pi*(t-cl.T0)/365.25
        H=Q@np.column_stack((np.sin(y),np.cos(y)))
    if mode=='earth':
        a=cl.load(cl.D/'epochs.csv')
        Z=np.array([float(v['bjd']) for v in a])
        ix=abs(Z[:,None]-t).argmin(0)
        assert np.max(abs(Z[ix]-t))<1.e-5
        H=Q@np.array([[float(a[i][k]) for k in ['BERV','water']] for i in ix])
    return H
def project_nuisance(B,M,G,k,mode):
    if mode=='none':return B,M,G
    h=make_design(k,mode)
    R=null_space(h.T).T
    A=np.kron(np.eye(len(B)),R)
    assert abs(R@h).max()<1.e-7
    return B@R.T,A@M@A.T,R@G
def integrate(B,M,G,z,q,m,verify):
    # Each first column is the current Doppler vector. The remaining
    # columns are templates. Use their Gram matrix in the current metric.
    y,Cov=cl.project(B,M,z)
    n=G.shape[0];size=len(z)
    jit,h=cl.gl(0.,200.,m)
    d,Q=np.linalg.eigh(Cov);assert d.min()>0.
    s=d[:,None,:]+jit[None,:,None]**2
    total=np.concatenate([y[:,:,None],np.broadcast_to(G,(size,n,3))],-1)
    W=np.einsum('nij,nik->njk',Q,total)
    J=np.einsum('nij,nik->nijk',W,W)
    mat=((1./s)@J.reshape(size,n,16)).reshape(-1,4,4)
    v=mat[:,1:,0]
    full=-.5*(np.log(s).sum(2).ravel()+mat[:,0,0]+n*np.log(2.*np.pi))
    weight=(np.log(q)[:,None]+np.log(h/200.)).ravel()
    latent=np.c_[np.repeat(z,m,0),np.tile(jit,size)]
    result={}
    for name,start,end in [('one',0,1),('two',1,3),('short',2,3)]:
        k=end-start
        H=G[:,start:end]
        norm=np.linalg.slogdet(H.T@H)[1]
        R=mat[:,start+1:end+1,start+1:end+1]
        b=v[:,start:end]
        def gls(prec):
            F=R+prec*np.eye(k)
            if k==1:
                V=1./F
                L=np.log(F[:,0,0])
            else:
                a,r,c=F[:,0,0],F[:,1,0],F[:,1,1]
                d=a*c-r*r
                assert min(d)>0.
                V=np.stack([c,-r,-r,a],axis=1).reshape(-1,2,2)/d[:,None,None]
                L=np.log(d)
            u=(V@b[:,:,None])[:,:,0]
            return V,u,(b*u).sum(1)-L
        V,u,L=gls(0.)
        p=full+.5*(L+k*np.log(2.*np.pi)+norm)
        # The proper amplitude prior and zero-amplitude integrals
        # normalized by p are forecasts of the excised coordinates.
        a,t,x=gls(1./250.**2)
        prop=full+.5*x-k*np.log(250.)
        if verify:
            S=null_space(H.T).T
            for i,j in [(0,0),(size//2,m//2),(size-1,m-1)]:
                l=i*m+j;A=Cov[i]+np.eye(n)*jit[j]**2
                T=S@A@S.T;f=S@y[i]
                w=-.5*(f@np.linalg.solve(T,f)+np.linalg.slogdet(T)[1]+len(f)*np.log(2.*np.pi))
                assert abs(w-p[l])<1.e-6,(w,p[l])
                # Excising an arbitrary multiple of the template leaves
                # both line shape covariates and the fit to S unchanged.
                alt=np.full(k,327.)
                b1=y[i]+H@alt
                np.testing.assert_allclose(S@b1,f,atol=1.e-6)
                t1=np.linalg.solve(H.T@np.linalg.solve(A,H),H.T@np.linalg.solve(A,b1))
                np.testing.assert_allclose(t1,u[l]+alt,atol=1.e-5,rtol=1.e-9)
        ls=logsumexp(p+weight)
        ww=np.exp(p+weight-ls)
        ans=dict(comp=ls,full=logsumexp(full+weight),free=logsumexp(prop+weight))
        for j,a0 in enumerate(('even','odd','jitter')):
            ans[a0]=ww@latent[:,j]
            ans[a0+'2']=ww@latent[:,j]**2
        for j in range(k):
            r=u[:,j];s2=V[:,j,j]
            ans['K'+str(j)]=ww@r
            ans['m2_'+str(j)]=ww@(r*r+s2)
            ans['v_'+str(j)]=ww@s2
            ans['neg'+str(j)]=ww@ndtr(-r/np.sqrt(s2))
        if k==2:ans['xy']=ww@(u[:,0]*u[:,1]+V[:,0,1])
        result[name]=ans
    return result
def solve(k,held,tag,mode,m,n):
    B,M,G=subset(k,held,tag)
    if mode!='none':assert held=='all'
    B,M,G=project_nuisance(B,M,G,k,mode)
    if len(B)==1:n=0
    z,q=cl.normalgrid(n)
    parts=[integrate(B,M,G,z[a:a+256],q[a:a+256],m,a==0) for a in range(0,len(z),256)]
    out=[]
    for label in parts[0]:
        rows=[p[label]for p in parts]
        def field(a):return np.array([r[a]for r in rows])
        norm=logsumexp(field('comp'))
        w=np.exp(field('comp')-norm)
        l0=logsumexp(field('full'));l1=logsumexp(field('free'))
        r=dict(extraction=k,held=held,tag=tag,mode=mode,label=label,shape=int(n>0),rank=len(G),m=m,n=n,
            comp=norm,ln_null=l0-norm,ln_prior=l1-norm,change=l1-l0)
        for col in ('even','odd','jitter'):
            r[col]=w@field(col);r[col+'_sd']=np.sqrt(max(0.,w@field(col+'2')-r[col]**2))
        for j in range(2 if label=='two'else 1):
            v=w@field('K'+str(j));var=w@field('m2_'+str(j))-v*v
            E=w@field('v_'+str(j))
            assert var>=E-1.e-5
            r.update({'K'+str(j+1):v,'sd'+str(j+1):np.sqrt(var),
               'neg'+str(j+1):w@field('neg'+str(j)),'sd_noise'+str(j+1):np.sqrt(E),
               'sd_shape'+str(j+1):np.sqrt(max(0.,var-E))})
        if label=='two':
            r['rho']=(w@field('xy')-r['K1']*r['K2'])/r['sd1']/r['sd2']
        out.append(r)
    return out
def design():
    terms=[]
    for k in cl.sets:
        terms.append((k,'all','','none'))
        if k in cl.core:
            for h in ['same','no_low','no1','no2','no3']:terms.append((k,h,'','none'))
            for m in ['drift','year','season']+(['earth'] if k!='published' else []):
                terms.append((k,'all','',m))
    from clock_inject import names
    for t in names:
        for k in ['standard','d50_s075']:terms.append((k,'all',t,'none'))
    assert len(set(terms))==len(terms)
    return terms
def run(i,trial):
    folder.mkdir(parents=True,exist_ok=True)
    k=design()[i]
    tic=time.time()
    rows=[]
    def diff(new,last):
        return max(abs(x[c]-y[c]) for x,y in zip(new,last) for c in ['change','K1','sd1','even','odd','jitter'])
    for m,n in [(36,12),(60,20),(92,32),(120,44),(156,56)]:
        t=solve(*k,m,n)
        delta=diff(t,rows[-3:]) if rows else 1.e15
        print(i,k,m,t[0]['K1'],t[0]['sd1'],t[0]['odd'],delta,time.time()-tic,flush=True)
        rows+=t
        if delta<.0002:break
    assert delta<.0002,delta
    cl.put(folder/(('test' if trial else 'clock')+'_%03d.csv'%i),rows)
if __name__=='__main__':
    if sys.argv[1]=='plan':print(len(design()),[(i,k)for i,k in enumerate(design())if k[0]in ['d50_s075','published'] and k[1]=='all'and k[2] in ['','zero','podd50','pV']])
    else:run(int(os.environ['SLURM_ARRAY_TASK_ID']),sys.argv[1]=='test')
