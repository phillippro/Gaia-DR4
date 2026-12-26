from photometry import *
def main():
    out=[]
    for n in SNe:
        d=visits(n)
        t,f,e=d.t.values,d.f.values,d.e.values
        W=weights(t,T)
        F=W@f
        rng=np.random.default_rng(31415)
        trials=F[:,None]+(W*np.hypot(e,.10*np.log(10)/2.5*f))@rng.normal(size=(len(f),40000))
        R=F[2]/F[0]
        rlo,rhi=np.percentile(trials[2]/trials[0],[16,84])
        for alpha in [1/3,.6,1.5]:
            normalized=W@(t**(-alpha))
            floor=normalized[2]/normalized[0]
            out.append(dict(name=n,alpha=alpha,R=R,low=rlo,high=rhi,min_ratio=floor,
                 max_efficiency_ratio=R/floor,required_host=(F[2]-floor*F[0])/(1-floor),
                 endpoint_exponent=-np.log(R)/np.log(T[2]/T[0]),
                 max_leave_out=max((weights(t,T,k)@f)[2]/(weights(t,T,k)@f)[0]
                                   for k in np.nonzero(W.sum(0))[0])))
    d=pd.DataFrame(out)
    d.to_csv('results/bounds.csv',index=False)
    print(d.round(4).to_string(index=False))
if __name__=='__main__': main()
