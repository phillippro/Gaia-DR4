"""Direct high-mass tests for CD−35 2722 B.

Use the same normalized log mass-fraction prior as F conditional on q
in each interval. The narrow period law is log-uniform over 150–200 d.
The full period law retains the original proposal and Jacobian.
"""
import multibody as mb
from unittest.mock import patch
from multibody import np,sys,bg,main,H,laws,cases
# Intervals in m_sat / M_total, not the satellite-to-primary mass ratio.
regions={'target':(.015,1./11.,True),'heavy':(.03,1./11.,True),'allheavy':(.015,1./11.,False),
         'giant':(.03,1./11.,False),'intermediate':(.015,.03,True),'allfraction':(.001,1./11.,False),
         'peakfraction':(.001,1./11.,True)}
for tag in ('joint','fixed','vel','nl5X','nl5V','extX','extR'):
    cases[tag+'F']=cases[tag]
    for name in regions:cases[tag+'_'+name]=cases[tag]
def identity(x):return np.log(x/.001)/np.log(1000./11.)
class Conditional(mb.Modified):
    def __init__(self,case,law,j):
        self.tag,self.region=case.split('_')
        self.low,self.high,self.local=regions[self.region]
        super().__init__(self.tag+'F',law,j)
        assert self.h.flag==4+j and self.typ=='F' and not self.mult
        if self.local:self.h.flag=j
        self.left=identity(self.low)
        self.span=identity(self.high)-self.left
    def unpack(self,x):
        u=super().unpack(x)
        u[14]=self.left+self.span*u[14]
        return u
def slow(m,x):
    if not m.local:return mb.reference(m,x)
    def replace(_flag,u):return 150.*(4./3.)**u,0.
    with patch.object(mb.fc,'period',replace):
        return mb.reference(m,x)
def check():
    rng=np.random.default_rng(1363798)
    out=[]
    for tg in ['joint','nl5X','fixed']:
        for name in regions:
            for c,law in enumerate(laws):
                j=2+c%2
                case=tg+'_'+name
                p=Conditional(case,law,j)
                err=[]
                for _ in range(2500):
                    x=p.transform(rng.uniform(.01,.99,p.dim))
                    a,y=p.call(x)
                    if a<-1.e80:continue
                    rec=dict(zip(p.labels,y));u,b=slow(p,x)
                    g=max(abs(a-b),max(abs(z-rec[k]) for k,z in u.items()))
                    desired=p.low*(p.high/p.low)**x[14]
                    assert abs(rec['frac']-desired)<1.e-8
                    assert not p.local or (150.<rec['Pb']<200.)
                    assert g<.00002,(case,law,g)
                    err.append(g)
                    if len(err)==4:break
                assert len(err)==4
                out.append(dict(case=case,law=law,j=j,n=len(err),maxerr=max(err)))
    bg.save(H/'check_direct.csv',out)
    print('checked',len(out),max(t['maxerr'] for t in out),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    else:
        main.Shape=Conditional;main.slow=slow
        t,l=divmod(int(sys.argv[1]),len(laws))
        opts=sys.argv[2].split(',');r,k=divmod(t,len(opts))
        for rep in range(int(sys.argv[4])):
            for j in [2,3]:main.trial(opts[k],laws[l],j,rep+r*int(sys.argv[4]),int(sys.argv[3]))

