"""HD 89744 b always free. Cross the long A candidate with a B orbit.

All paths read the same audited measurements as extended.py. Four models
mean b only, b+c, b and a satellite, b+c and a satellite. Labels use lower
case b for the known short-period planet and upper case B for a satellite.
"""
from extended import *
import check,check_extended
import sys,os
from unittest.mock import patch
from functools import lru_cache
search.ROOT=P.parent/'outputs'/'planetary'
search.S=P/'planetary'
@lru_cache(None)
def engine():
    a=ct.CDLL(str(P.parent/'lib'/'planetary.so'))
    a.ps_planet.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_void_p]
    a.ps_planet.restype=ct.c_double
    return a
class Planetary(Extended):
    def __init__(self,which,model=0):
        super().__init__(which,model)
        assert self.key=='hd89744' and not self.close and not self.law and self.ni==0
        self.u=np.pad(self.u,(0,88-len(self.u)))
        self.up=self.u.ctypes.data
        self.dim+=7;self.compute=engine().ps_planet
        self.crange=(1800.,20000.)
        if 'narrowc' in self.tags:self.crange=(4000.,10000.)
        if 'broadc' in self.tags:self.crange=(900.,5.e4)
        self.u[87]=1 if 'cRV' in self.tags else 2 if 'csky' in self.tags else 0
        self.Aband=self.crange
    def vector(self,z):
        # Put the mandatory b parameters immediately before optional A/B
        # orbits so that the generic paired bridge uses the correct edges.
        j=self.iSig
        p=super().vector(np.concatenate((z[:j],z[j+7:])))
        a=z[j:j+7];period=250.*(264./250.)**a[0]
        f=.001*100.**a[3]
        p[80:87]=period,.80*a[1],a[2],f*(self.meta[2]*(period/Y)**2)**(1./3.),2*a[4]-1,T*a[5],T*a[6]
        if self.model&1:
            # One foreground A planet in the range 0.1 to 30 MJ.
            outer=.1*300.**z[j+10]
            p[17]=(self.meta[2]*(p[14]/Y)**2)**(1./3.)*(outer/J/self.meta[2])
        return p
    def __call__(self,z):
        self.vector(z)
        return self.compute(self.ptr,self.up,self.model,self.op)
    def summarize(self,x,p,m,w,q):
        super().summarize(x,p,m,w,q)
        s=p[:,80:87];T0=s[:,0]
        M=self.meta[2];a=(M*(T0/Y)**2)**(1./3)
        speed=T*KV*s[:,3]/T0*np.sqrt((1.-s[:,4]**2)/(1.-s[:,1]**2))
        d=dict(Pb=T0,eb=s[:,1],Kb=speed*1.e3,mb=s[:,3]/a*M*J,incb=np.rad2deg(np.arccos(s[:,4])),
               alphab=s[:,3]*m[:,36])
        if self.model&1:
            aC=(M*(p[:,14]/Y)**2)**(1./3.)
            x['overlap_radial']=w@((1.+s[:,1])*a>=(1.-p[:,15])*aC)
            x['inc_c_sign']=w@(p[:,18]>0)
            x['cplanet']=w@(m[:,6]<13.)
            x['c_in_band']=w@((p[:,14]>4813.)&(p[:,14]<9135.))
            x['c_upper_edge']=w@(p[:,14]>.90*self.crange[1])
            d.update(sini_c=m[:,6]*np.sqrt(1.-p[:,18]**2),Kc=p[:,17]*T*KV/p[:,14]*np.sqrt((1.-p[:,18]**2)/(1.-p[:,15]**2))*1.e3)
        for k,v in d.items():
            for tag,z in zip(['05','16','50','84','95'],q(v,w)):x[k+tag]=z
def validate():
    rng=np.random.default_rng(985322)
    rows=[]
    for suffix in ('','-angle','-csky','-cRV','-wideFrame','-nasa','-older','-jerk','-broadc','-afoe','-afoe-cut1'):
        for j in range(4):
            h=Planetary('hd89744-ground-hip'+suffix,j);a=[]
            for i in range(12):
                z=rng.uniform(.02,.98,h.dim)
                ll,p,o=h.get(z)
                # Use the short array for the nuisance solve only.
                f=check.displacement
                s=p.copy();s[14:21]=p[80:87]
                def independent(t,p0,m,k):
                    X,Z=f(t,p0,m,k)
                    if k==1:return X,Z
                    g,b=f(t,s,1,0)
                    return (g if p[87]==1 else X+g),(b if p[87]==2 else Z+b)
                with patch.object(check,'displacement',independent),patch.object(check_extended,'displacement',independent):
                    result=check_extended.reference(h,p[:60+h.extra])
                v=[o[0],o[1],o[10:10+h.K],o[30:30+h.K],o[62:],o[49],o[9],o[8],ll]
                e=max(np.max(abs(l-r),initial=0.) for l,r in zip(result,v))
                assert e<.00005,(suffix,i,j,e)
                a.append(e)
                if j==0 and suffix=='':
                    b=Extended('hd89744-ground-hip-known',1)
                    np.testing.assert_allclose(ll,b(z),rtol=1.e-10,atol=1.e-6)
                if j:
                    k=j&~1 if j&1 else j&~2
                    j0=h.iSig+7 if j&1 else h.dim-7
                    g=Planetary(h.which,k)
                    q=np.r_[z[:j0],z[j0+7:]]
                    p0=g.vector(q).copy();d=14 if j&1 else 21;p0[d:d+7]=p[d:d+7]
                    np.testing.assert_allclose(p,p0)
            rows.append(dict(case=h.which,model=j,ntest=len(a),max_diff=max(a)))
            print(h.which,j,max(a),flush=True)
    write(P/'planetary_check.csv',rows)
if __name__=='__main__':
    if sys.argv[1]=='check':validate()
    else:
        search.Likelihood=Planetary
        search.main()

