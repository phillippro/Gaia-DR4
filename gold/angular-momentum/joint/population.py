import numpy as np,pandas as pd
z=np.load('joint.npz')
def posterior(A,y,seed=90,alpha=.5,tilt=(1.,1.,1.),steps=1700,chains=8):
    # Gibbs updates of the latent class of each star and its population weights.
    rng=np.random.default_rng(seed)
    N=len(y);L=A[np.arange(N),:,y]
    assert np.all(L.sum(1)>0)
    T=np.ones((chains,17))/17
    def dirichlet(a):
        v=rng.gamma(a);return v/v.sum(-1,keepdims=True)
    res=[]
    for step in range(steps):
        c=(L*T[:,None,:]).cumsum(2)
        k=(c<rng.random((chains,N,1))*c[:,:,-1:]).sum(2)
        counts=np.bincount((k+17*np.arange(chains)[:,None]).ravel(),minlength=17*chains).reshape(chains,17)
        n0=counts[:,0];sing=counts[:,1:5];pairs=counts[:,5:].reshape(chains,3,4).transpose(0,2,1)
        h=rng.beta(1+N-n0,1+n0)
        b=rng.beta(1+pairs.sum((1,2)),1+sing.sum(1))
        S=dirichlet(sing+alpha)
        P=dirichlet(pairs.sum(2)+alpha)
        F=dirichlet(pairs+np.array(tilt))
        T=np.column_stack([1-h,h[:,None]*(1-b[:,None])*S,(h*b)[:,None]*(P[:,:,None]*F).transpose(0,2,1).reshape(chains,-1)])
        if step>=steps//4:
            H=S*(1-b[:,None])+P*b[:,None]
            res.append(np.column_stack([h,b,H[:,:2].sum(1),H[:,::2].sum(1),H[:,0],b*P[:,0],b*P[:,0]*F[:,0,0],P[:,0]*F[:,0,0],(F[:,:,0]*P).sum(1),F[:,0,0],*S.T,*P.T,T[:,5:]/h[:,None]]))
    return np.array(res)
cols=['host','pair','lowJ','lowE','lowJE','pairJE','all4','all4_given_pair','flat_given_pair','flat_given_pairJE']+['single'+str(i) for i in range(4)]+['pair'+str(i) for i in range(4)]+['state'+str(i) for i in range(5,17)]
if __name__=='__main__':
 rows=[]
 for i,(label,a,o,alpha,tilt) in enumerate([
    ('base','A','y',.5,[1,1,1]),('few_flat','A','y',.5,[.15,2.1,.75]),('many_flat','A','y',.5,[2.1,.75,.15]),('sparse','A','y',.2,[1,1,1]),('uniform','A','y',1,[1,1,1]),('light','light','y',.5,[1,1,1]),('heavy','heavy','y',.5,[1,1,1]),('strict','strict','yt',.5,[1,1,1]),('m16','A','lo',.5,[1,1,1]),('m84','A','hi',.5,[1,1,1]),('fixed','A','fixed',.5,[1,1,1]),('even','even','y',.5,[1,1,1]),('odd','odd','y',.5,[1,1,1])]):
    v=posterior(z[a],z[o],seed=451+i,alpha=alpha,tilt=tilt)
    rh=np.sqrt(1-1/len(v)+v.mean(0).var(0,ddof=1)/v.var(0,ddof=1).mean(0))
    for key,values,diag in zip(cols,v.transpose(2,0,1),rh):
        rows.append([label,key,*np.quantile(values,[.025,.5,.975]),values.mean(),diag])
 df=pd.DataFrame(rows,columns='model metric lo median hi mean Rhat'.split())
 df.to_csv('posterior.csv',index=False)
 print(df[(df.model=='base')|(df.metric=='all4')].round(5).to_string(index=False))
