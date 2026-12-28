from experiment import *
# Approximate a (au), mass (Jupiter), e. Common pole, independent phases.
solar=np.array([[.387,.000174,.206],[.723,.002564,.0068],[1,.003146,.0167],[1.524,.000338,.0934],[5.204,1,.0489],[9.583,.2994,.0565],[19.2,.0457,.047],[30.07,.05395,.009]])
def test(name):
    x=md.observations(name);x.M=1.
    n=256;r=np.random.default_rng(458100+int(x.row.hip))
    V=I.noise(x,x.zr,x.tr,r,n);Y=I.noise(x,x.za,x.t,r,n)
    Y[-4:]=r.normal(size=(4,n))
    ci=r.uniform(-1,1,(n,1));O=r.uniform(0,2*np.pi,(n,1));P=[]
    for a,m,e in solar:
        p=(a**3/(1+m/md.mj))**.5;P.append(p)
        w=r.uniform(0,2*np.pi,(n,1));tp=r.uniform(-p,0,(n,1))
        alpha=a*m/(md.mj+m)
        K=2*np.pi*md.AU*alpha*np.sqrt((1-ci**2)/(1-e**2))/p
        X,Z,_=md.orbit(x.t,p,e,w,tp)
        Y+=(((x.S*np.cos(O)+x.C*np.sin(O))*X+(-x.S*np.sin(O)+x.C*np.cos(O))*Z*ci)*x.pl*alpha/x.err).T
        V+=(K*md.orbit(x.tr,p,e,w,tp)[2]/x.er).T
    row=dict(name=name,n=n)
    for key,mode in [('joint',False),('rv',True)]:
        out=I.blind(x,np.c_[x.yrv,V],np.c_[x.ya,Y],mode)
        hits=I.hits(out,np.repeat(P[4],n),np.repeat(P[5],n))
        for j in range(4):row[key+str(j)]=sum(hits==j)
    return row
if __name__=='__main__':
    names=md.load()
    with get_context('fork').Pool(6) as pool:
        pd.DataFrame(pool.map(test,names)).to_csv(here/'solar8.csv',index=False)
