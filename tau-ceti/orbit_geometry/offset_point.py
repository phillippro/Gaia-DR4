"""Quick independent point estimate. This command does not need the bootstrap."""
from offset_training import *
def main():
    lock()
    from positive import held
    p=st.original()
    out=[]
    for m,key in enumerate(st.METHODS):
        weights=[]
        for j in p.train:
            s=p.stars[j]
            other=p.train[p.train!=j]
            b=st.fit(p,m,'visits',other,excluded=[j])
            y=s.y[:,m]-s.corr(b)
            e0=held(s,m,y,s.X)
            e1=held(s,m,y,np.c_[s.X,np.ones(len(y))])
            diff=e1-e0
            weights.append(np.array([e0@e0,e0@diff,diff@diff])/(e0@e0+e1@e1))
        for sel in ['all','no_orbit','screened']:
            keep=eligible(p,sel)[p.train].astype(bool)
            m0,m1,m2=np.array(weights)[keep].mean(0)
            raw=-m1/m2
            fraction=float(np.clip(raw,0.,1.))
            out.append(dict(method=key,loss_stars=sel,n=keep.sum(),unrestricted=raw,fraction=fraction))
    eg.save('offset_point',out)
    print(pd.DataFrame(out).round(6).to_string(index=False))
if __name__=='__main__':main()
