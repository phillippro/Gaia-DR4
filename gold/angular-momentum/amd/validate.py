from estimate import *
def trial(i):
    rng=np.random.default_rng(6117+i)
    # Joint draws for all 489 parent stars. Two populations with different cold fractions.
    p=[.03,.35][i%2]
    pair=np.array([p,.2,.3,.5-p])
    tilt=np.array([.5,.4,.1])
    weights=np.outer(tilt,pair).ravel()
    T0=np.r_[.8,.15*np.array([.12,.18,.38,.32]),.05*weights]
    c=z['oddcdf'][1,4:,np.searchsorted(grid,T)]
    y=(rng.random((len(z['names']),1))>np.einsum('t,ntk->nk',T0,z['odd']).cumsum(1)).sum(1)
    V=posterior(z['even'],y,seed=3223+i,steps=420,chains=2)
    samples=V[:,:,18:]@z['evencdf'][1,4:,np.searchsorted(grid,T)]/V[:,:,1]
    return [p,weights@c,*np.quantile(samples,[.025,.5,.975])]
if __name__=='__main__':
    with get_context('fork').Pool(5) as p:
        data=pd.DataFrame(p.map(trial,range(200)),columns='p truth lo median hi'.split())
    data['covered']=(data.lo<=data.truth)&(data.hi>=data.truth)
    print(data.groupby('p').median(),data.groupby('p').covered.mean())
    data.to_csv('validation.csv',index=False)
