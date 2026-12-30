"""Repeat selected resolved-host fits directly under a common amplitude law.

In the free wide-orbit layout the mass ratio is a parameter. The allowed
interval depends on the wide mass scale and parallax, hence an explicit
normalized importance restriction on the joint draw. In the local layout
the two masses are known and all seven coordinates have uniform priors.
"""
from same_amplitude import *
search.ROOT=P.parent/'outputs'/'tied'
search.S=P/'tied'
class Identical(Extended):
    def __init__(self,which,j):
        super().__init__(which,j)
        if not j:return
        assert self.Aband==self.period==(10.,300.) and self.u[29]==.1
        if self.close:
            lo=.001*(self.meta[0]/2.)**(1./3.)
            hi=.10*200.*(self.meta[1]/2.)**(1./3.)
        else:
            a,b=self.meta[2:4]
            lo=.001*max(a,b)**(1./3.)
            hi=.10*min(a,b)**(1./3.)
        width=math.log(hi/lo)
        self.bound=[(14+7*k,lo,width) for k in self.planets]
        if self.close:self.u[28]=len(self.planets)*math.log(width/math.log(100.))
    def __call__(self,z):
        ll=super().__call__(z)
        if not self.close or not self.model or ll<-1.e70:return ll
        rat=self.u[3]**(1./3.)
        lo=.001*max(1.,rat);hi=.1*min(1.,rat)
        fa=self.o[50];fb=self.o[51]*rat
        if self.model&1 and not lo<=fa<=hi:return -1.e98
        if self.model&2 and not lo<=fb<=hi:return -1.e98
        return ll+len(self.planets)*math.log(math.log(100.)/math.log(hi/lo))
def validate(cases):
    rng=np.random.default_rng(17249797);rows=[]
    for c in cases:
        for j in [1,2,3]:
            old=Extended(c,j)
            h=Identical(c,j)
            dif=[];diag=[]
            with np.load(P.parent/'outputs'/'duals'/(c+'_'+str(j)+'_0.npz')) as d:
                U=d['U'];w=d['w'];v=volume(d['p'],d['meta'],j);wt=w*v
            for idx in rng.choice(len(wt),size=250,p=wt/wt.sum()):
                x=U[idx]
                y=x.copy()
                k=h.iSig
                jac=0.
                for (_,p,u),(_,q,s) in zip(old.bound,h.bound):
                    y[k+3]=(math.log(p/q)+u*x[k+3])/s
                    jac+=math.log(u/s);k+=7
                assert np.all((y>=0.)&(y<=1.))
                L,a,b=old.get(x)
                M,r,t=h.get(y)
                dif.append(abs(L+math.log(v[idx])-M-jac))
                for w0 in h.planets:
                    l=14+7*w0
                    np.testing.assert_allclose(a[l:l+7],r[l:l+7],atol=1.e-10,rtol=1.e-10)
                assert M>-1.e80
            assert max(dif)<.00002,(c,j,max(dif))
            rows.append(dict(case=c,j=j,n=len(dif),err=max(dif)))
        print(c,max(t['err'] for t in rows),flush=True)
    write(P/'identical_check.csv',rows)
def add(c,r,n):
    search.bridge(c,r,n)
    data={}
    for j in [1,2]:
        with np.load(search.root(c,j,r)) as g:
            data[j]=Identical(c,j),g['U'],g['ll'],g['w']
    write(search.S/('cross_'+c+'_'+str(r)+'.csv'),[direct(c,r,data,n)])
if __name__=='__main__':
    search.Likelihood=Identical
    if sys.argv[1]=='check':validate(targets('core')+['j1707-nss','2m0219-nss','hd221356-ground-hip-nss'])
    elif sys.argv[1]=='bridge':
        a=sys.argv[2].split(',');i,j=divmod(int(sys.argv[3]),len(a))
        add(a[j],i+int(sys.argv[4]),int(sys.argv[5]))
    else:search.main()

