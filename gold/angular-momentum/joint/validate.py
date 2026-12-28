from population import *
z=dict(z)
from multiprocessing import Pool
def check(i):
    # Same orbital composition. Change true fraction with mutual inclination <=1.25 deg.
    rng=np.random.default_rng(33291+i);p=[.05,.70][i%2]
    T=np.r_[.8,.15*np.array([.05,.40,.07,.48]),.05*np.outer([p,.8-p,.2],[.1,.15,.2,.55]).ravel()]
    y=(rng.random((192,1))>np.einsum('t,ntk->nk',T,z['odd']).cumsum(1)).sum(1)
    v=posterior(z['even'],y,seed=33921+i,steps=400,chains=2)
    return [p,*[np.median(v[:,:,cols.index(k)]) for k in ['pair','flat_given_pair','all4']]]
if __name__=='__main__':
    with Pool(5) as pool: d=pd.DataFrame(pool.map(check,range(400)),columns=['flat_truth','pair','flat','four'])
    print(d.groupby('flat_truth').median())
    d.to_csv('mock.csv',index=False)
    a=pd.read_csv('clones.csv',dtype={'name':str})
    assert np.array_equal(a.name,z['names'])
    # Conditional sensitivity test. Collapse the orientation statistic for both samples.
    A=z['A'].copy();A[:,:,5:9]+=A[:,:,9:13];A[:,:,9:]=0
    y=z['y'].copy();y[y>=9]-=4
    res=[]
    for tag in ['ordinary','clone']:
        if tag=='clone':
            A[:,5]=0;A[:,5,0]=a.none/512;A[:,5,1]=(a.J+a.S)/512;A[:,5,5]=a.both/512
        v=posterior(A,y,seed=831,steps=3000)
        res.append([tag,*np.quantile(v[:,:,cols.index('all4')],[.025,.5,.975])])
    print(res)
    pd.DataFrame(res,columns=['model','lo','median','hi']).to_csv('sensitivity.csv',index=False)
