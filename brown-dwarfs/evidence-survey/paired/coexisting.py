"""Match A and B after fitting HD 89744 b and optionally c throughout.

These are sign and sensitivity tests. An extra inner orbit on A at the upper
end of the search can cross b and is not a claim of a stable architecture.
"""
from accelerate_b import *
from same_amplitude import direct
import check
search.ROOT=P.parent/'outputs'/'coexisting'
search.S=P/'coexisting'
@lru_cache(None)
def engine2():
    lib=ct.CDLL(str(P.parent/'lib'/'coexisting.so'))
    lib.ps_withc.argtypes=engine().ps_planet.argtypes
    lib.ps_withc.restype=ct.c_double
    return lib
class Matched(Improved):
    def __init__(self,which,model=0):
        super().__init__(which,model)
        self.plus='withc' in self.tags
        self.Aband=self.period=(10.,25. if 'inside' in self.tags else 300.)
        self.lb=math.log(self.period[1]/self.period[0])
        # At fixed period, both hosts have the same normalized reflex
        # length prior. Use the intersection of the original two supports.
        A,B=self.meta[2:4]
        lo=.001*max(A,B)**(1./3.)
        hi=.10*min(A,B)**(1./3.)
        self.bound=[(14+7*k,lo,math.log(hi/lo)) for k in self.planets]
        self.iExtra=self.iSig+7+7*int(self.plus)
        if self.plus:
            self.dim+=7
            self.u=np.pad(self.u,(0,7));self.up=self.u.ctypes.data
            self.compute=engine2().ps_withc
        assert self.u[87]==0.
    def vector(self,z):
        # Keep all of b under its normalized mixture. c has the physical
        # 0.1–30 MJ, 1,800–20,000 d prior. The last blocks are A and B.
        j=self.iSig+7
        p=super().vector(np.r_[z[:j],z[j+7:]] if self.plus else z)
        if self.plus:
            a=z[j:j+7];M=self.meta[2]
            P0=self.crange[0]*(self.crange[1]/self.crange[0])**a[0]
            m=.1*300.**a[3]
            p[88:95]=P0,.8*a[1],a[2],(M*(P0/Y)**2)**(1./3.)*m/(M*J),2*a[4]-1.,T*a[5],T*a[6]
        j=self.iExtra
        for pos,lo,width in self.bound:
            p[pos]=self.period[0]*np.exp(self.lb*z[j])
            p[pos+3]=lo*(p[pos]/Y)**(2./3.)*np.exp(width*z[j+3])
            j+=7
        assert j==self.dim
        return p
    def summarize(self,x,p,m,w,q):
        Extended.summarize(self,x,p,m,w,q)
        x['proposal']='matched'
        A=self.meta[2]
        for t,label in [(80,'b')]+([(88,'c')] if self.plus else []):
            a=p[:,t:t+7];P0=a[:,0]
            s=T*KV*a[:,3]/P0*np.sqrt((1.-a[:,4]**2)/(1.-a[:,1]**2))
            vals={'P':P0,'K':s*1.e3,'m':a[:,3]/(A*(P0/Y)**2)**(1./3.)*A*J,'e':a[:,1]}
            for j,k in vals.items():
                for name,val in zip(['05','16','50','84','95'],q(k,w)):x[j+label+name]=val
        if self.model&1:
            b=p[:,80:87];u=p[:,14:21]
            peri=lambda block: (1.-block[:,1])*block[:,0]**(2./3.)
            apo=lambda block: (1.+block[:,1])*block[:,0]**(2./3.)
            x['radial_overlap']=w@((apo(u)>peri(b))&(apo(b)>peri(u)))
def validate():
    rng=np.random.default_rng(18373561);rows=[]
    for suffix in ('','-withc','-withc-angle','-withc-inside','-withc-afoe'):
        c='hd89744-ground-hip-matched'+suffix
        objs=[Matched(c,j) for j in range(4)]
        control=Improved(c,int(objs[0].plus))
        for j,h in enumerate(objs):
            errors=[];matched=[]
            for _ in range(64):
                z=rng.uniform(.02,.98,h.dim)
                v,ld=h.draw(z)
                if v is None:continue
                L,p,o=h.get(z)
                assert abs(h.jac-ld)<1.e-10
                orig=check.displacement
                def predictions(t,x,k,i):
                    X,Z=orig(t,x,k,i)
                    if i==1:return X,Z
                    for b in ([80,88] if h.plus else [80]):
                        u=x.copy();u[14:21]=p[b:b+7]
                        r,s=orig(t,u,1,0)
                        X=X+r;Z=Z+s
                    return X,Z
                with patch.object(check,'displacement',predictions),patch.object(check_extended,'displacement',predictions):
                    mean=check_extended.reference(h,p[:60+h.extra])
                pieces=[o[0],o[1],o[10:10+h.K],o[30:30+h.K],o[62:],o[49],o[9],o[8],L-ld]
                errors.append(max(np.max(abs(x-y),initial=0.) for x,y in zip(mean,pieces)))
                if j==0:np.testing.assert_allclose(L,control(z),atol=1.e-6,rtol=1.e-9)
                if j==1:
                    u=z.copy();u[-1]=(u[-1]+.5)%1.
                    _,t,_=objs[2].get(u)
                    matched.append(np.max(abs(check.matrix(t[21:28])+check.matrix(p[14:21]))))
                    assert abs(t[21]-p[14])<1.e-9
                if j:
                    k=h.iExtra if j&1 else h.dim-7
                    znew=np.r_[z[:k],z[k+7:]]
                    q=objs[j&~(1 if j&1 else 2)]
                    _,t,_=q.get(znew)
                    col=14 if j&1 else 21;t[col:col+7]=p[col:col+7]
                    np.testing.assert_allclose(t,p)
            assert len(errors)>15 and max(errors)<5.e-5 and max(matched,default=0.)<1.e-12
            rows.append(dict(case=c,j=j,n=len(errors),max_diff=max(errors),clone_max=max(matched,default=0.)))
        print(c,rows[-1],flush=True)
    write(P/'coexisting_check.csv',rows)
def bridge(c,r,n):
    search.bridge(c,r,n)
    data={}
    for j in (1,2):
        with np.load(search.root(c,j,r)) as d:
            data[j]=Matched(c,j),d['U'],d['ll'],d['w']
    write(search.S/('cross_'+c+'_'+str(r)+'.csv'),[direct(c,r,data,n)])
if __name__=='__main__':
    search.Likelihood=Matched
    if sys.argv[1]=='check':validate()
    elif sys.argv[1]=='bridge':
        cases=sys.argv[2].split(',');r,i=divmod(int(sys.argv[3]),len(cases))
        bridge(cases[i],r+int(sys.argv[4]),int(sys.argv[5]))
    else:search.main()

