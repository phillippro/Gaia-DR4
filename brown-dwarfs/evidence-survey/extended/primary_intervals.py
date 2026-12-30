"""Direct stellar planet fits over candidate frequency intervals.
The same intervals are used in A and A+B. Include the probability
of the interval under the original period law exactly once.
"""
import anchors
from anchors import *
prior=sr.ROOT
out=HERE/'primary_intervals'
sr.ROOT=prior.parent/'primary_intervals'
sr.S=out
bands={'G30':(29.84,30.34),'G121':(120.4,122.8),'G40':(40.25,40.95),'G241':(235.,247.),
       'D10':(10.855,10.94),'D54':(53.7,55.1),'D16':(16.58,16.85),'D143':(142.,145.),
       'K46':(45.,47.),'K39':(39.,40.3),'K20':(19.7,20.3)}
def root(c,j,r):
    a,k=c.split('+')
    assert k in bands
    return (sr.ROOT if j&1 else prior)/(sr.stamp(c if j&1 else a,j,r)+'.npz')
sr.root=root
class Band(Anchored):
    def __init__(self,which,j):
        self.case,self.reg=which.split('+')
        super().__init__(self.case,j)
        assert 'smallA' in self.tags and self.Aband==(10.,300.)
        assert self.reg[0]==dict(hd107692='D',hd37216='K',g239='G')[self.key]
        self.l,self.h=bands[self.reg]
        self.frac=math.log(self.h/self.l)/math.log(30.)
    def vector(self,z):
        p=super().vector(z)
        if self.model&1:
            period=self.l*(self.h/self.l)**z[self.iSig]
            p[17]*=(period/p[14])**(2./3.)
            p[14]=period
        return p
    def summarize(self,x,p,m,w,q):
        super().summarize(x,p,m,w,q)
        x.update(Plo=self.l,Phi=self.h,prior_fraction=self.frac,origin=self.case,region=self.reg)
        assert p[:,14].min()>=self.l and p[:,14].max()<=self.h
        # Rectangular orbital summary at the common epoch rather than an
        # ordinary mean of a phase angle.
        for v,a in [('omega',p[:,20]),('mean',T*p[:,16]),('sum',T*p[:,16]+p[:,20])]:
            h=w@np.exp(1j*a)
            x[v]=np.angle(h)/T;x[v+'_strength']=abs(h)
        x['K50_ms']=x['KA50']*1.e3
        x['mass_edge']=w@(m[:,6]<.05)
        x['high_ecc']=w@(p[:,15]>.72)
sr.Likelihood=Band
def proof(c):
    records=[]
    for j in (1,3):
        a=Band(c,j);b=Anchored(a.case,j)
        z=np.random.default_rng(sr.seed(c,j,0,605901)).uniform(.10,.90,(16000,a.dim))
        err=[];frac=[]
        for u in z:
            v=u.copy()
            p=a.vector(u).copy()
            v[a.iSig]=np.log(p[14]/10.)/np.log(30.)
            q=b.vector(v).copy()
            np.testing.assert_allclose(q,p,rtol=1.e-12,atol=1.e-12)
            f,p,o=a.get(u)
            if f<-1.e80:continue
            w=b(v);t=reference(a,p)[-1]
            val=max(abs(t-f),abs(f-w))
            assert val<1.e-5+2.e-9*abs(f)
            err.append(val);frac.append(val/max(1.,abs(f)))
            if len(err)==5:break
        assert len(err)==5
        records.append(dict(case=c,j=j,n=len(err),err=max(err),fractional=max(frac)))
    return records
def parent(c,j,r):
    assert j in (0,2)
    base=c.split('+')[0]
    q,=read(O/('fit_'+sr.stamp(base,j,r)+'.csv'))
    h=Band(c,j)
    with np.load(root(c,j,r)) as f:
        assert abs(float(q['logz'])-float(f['logz']))<1.e-8
        assert max(abs(sr.logvalues(h,f['U'][:24])-f['ll'][:24]))<2.e-6
    return {**q,'origin':base,'case':c,'region':h.reg,'prior_fraction':h.frac}
def control(c,r):
    tests=[]
    for j in (1,3):
        h=Band(c,j)
        with np.load(root(c,j,r)) as f:
            ix=np.random.default_rng(sr.seed(c,j,r,589144)).choice(len(f['w']),8,p=f['w'])
            e=[]
            for i in ix:
                w,p,o=h.get(f['U'][i])
                e.append(max(abs(w-f['ll'][i]),abs(w-reference(h,p)[-1])))
            assert max(e)<1.e-5
        tests.append(dict(case=c,j=j,n=len(e),rep=r,err=max(e)))
    write(out/('verify_'+c+'_'+str(r)+'.csv'),tests)
if __name__=='__main__':
    action=sys.argv[1];cases=sys.argv[2].split(',')
    ix=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    if action=='check':
        u=sum([proof(c) for c in cases],[])
        write(HERE/sys.argv[3],u);print(len(u),max(t['err'] for t in u))
    elif action=='estimate':
        r,i=divmod(ix//2,len(cases));sr.one(cases[i],1+2*(ix%2),r,int(sys.argv[3]))
    elif action=='bridge':
        r,i=divmod(ix,len(cases));c=cases[i]
        a=[parent(c,j,r) for j in (0,2)]
        write(out/('parent_'+c+'_'+str(r)+'.csv'),a)
        control(c,r);sr.bridge(c,r,int(sys.argv[3]))
