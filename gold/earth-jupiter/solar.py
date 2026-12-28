"""Independent two-giant control at precisely one solar mass, plus null searches."""
from inject import *
def one(name):
    x=md.observations(name)
    n=384
    x.M=1.
    rng=np.random.default_rng(93417+int(x.row.hip))
    _,L=draw(x,rng,n)
    # Each twin at the distance, observation times, weights and nuisance
    # projection of one of the matched stars. Random phases and sightlines.
    V=noise(x,x.zr,x.tr,rng,2*n);Y=noise(x,x.za,x.t,rng,2*n)
    Y[-4:]=rng.normal(size=(4,2*n))
    truth=[]
    for k,el in enumerate(L):
        a,m,e,ci,w,O,phase=[q[4*n:5*n,None] for q in el]
        mass=x.M+m/mj
        p=np.sqrt(a**3/mass); alpha=a*(m/mj)/mass
        K=2*pi*AU*alpha*np.sqrt((1-ci**2)/(1-e**2))/p
        tp=-p*phase/(2*pi)
        X,Z,_=orbit(x.t[None,:],p,e,w,tp)
        al=(x.S*np.cos(O)+x.C*np.sin(O))*X+(-x.S*np.sin(O)+x.C*np.cos(O))*Z*ci
        Y[:,n:]+=(al*x.pl*alpha/x.err).T
        V[:,n:]+=(K*orbit(x.tr[None,:],p,e,w,tp)[2]/x.er).T
        truth.append(np.r_[np.full(n,np.nan),p.ravel()])
    ans=[name,1000/x.pl,n]
    for mode in (False,True):
        out=blind(x,np.c_[x.yrv,V],np.c_[x.ya,Y],mode)
        found=hits(out,*truth)[n:]
        ans.extend([int((out[:,1:n+1,3]>0).any(axis=0).sum()),*np.bincount(found,minlength=4)])
    return ans
if __name__=='__main__':
    names=md.load()
    with get_context('fork').Pool(5) as pool:
        d=pd.DataFrame(pool.map(one,names,chunksize=2),columns='name pc n null neither J S both rvnull rvneither rvJ rvS rvboth'.split())
    d.to_csv('results/solar.csv',index=False)
    print(d.iloc[:,2:].sum())
    print(d.groupby(pd.cut(d.pc,[0,15,30,50,1000]),observed=True)[d.columns[2:]].sum())
