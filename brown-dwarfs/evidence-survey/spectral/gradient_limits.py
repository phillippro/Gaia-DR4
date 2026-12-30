"""Conditional velocity sets under smooth changes of surface contrast.

The velocity is supplied externally, or profiled on the whole real
line. Test whether *any* allowed mean vector intersects the joint
ellipse in the measured response coordinates. Use no fitted likelihood
gain as a period significance or a planet model probability.
"""
import strip_gradient as sg
import strip_patterns as sp
from scipy.optimize import brentq
import numpy as np
import sys
from functools import lru_cache
from strip_insert import bg, A,K,TEMP
MODES=['emp','external','hard','soft','limb0','limb9','vs8','vs11']
CHANNELS={'three':[0,7,2],'four':[0,7,2,4],'all':[1,2,3,4,5,6,7],
          'noWidth':[1,2,3,4,5,7],'kinematic':[0,7]}
def load_gradient(mode):
    return bg.read(sg.ROOT/mode/'waves_gray0.csv')
def setup(mode,records,j,sub):
    t,g,Y,D,G,T,mask=sp.measured(mode,j)
    def curve(name):
        z=[q for q in records if q['name']==name and q['mask']==mask]
        assert len(z)==22 and np.max(abs(t-bg.col(z,'bjd')))<1.e-5
        return np.stack([sp.row(r)for r in z])
    v=np.stack([curve('gray'+str(i))/A for i in range(4)],axis=2)
    w=np.stack([curve('thermal'+str(i))*TEMP/A for i in range(4)],axis=2)
    b,V,d,grid,heat=sp.operators(g,Y,D,G,T,sub)
    a,c,e,slope,diff=sp.operators(g,Y,D,v,w,sub)
    assert max(abs(b-a))<1.e-5
    L=sp.matrix(grid,heat,'patch')[0]
    R=sp.matrix(slope,diff,'patch')[0]
    return b,V,d,L,R,max(abs(g)),dict(source=mode,mask=mask,subset=sub,n=22-(4 if sub=='no_low'else 0))
def selected(state,choice,alpha,fn):
    b,V,d,L,R,p,meta=state
    idx=CHANNELS[choice];W=np.linalg.inv(np.linalg.cholesky(V[idx][:,idx]))
    M=np.c_[L-alpha*R,L+alpha*R]*.5 if alpha>0 else L
    X=W@M[idx];u=W@d[idx];y=W@b[idx]
    crit=sp.ellipse(meta['n'],len(idx))
    lab=dict(**meta,channels=choice,gradient=alpha,critical=crit,pmax=p)
    def at(x,k):
        if alpha==0.:m=x;s=np.zeros_like(m)
        else:m=.5*(x[8:]+x[:8]);s=.5*alpha*(x[8:]-x[:8])
        abc=lambda z:np.r_[.5*(z[:4]+z[4:]),.5*(z[:4]-z[4:])]
        hcoef=abc(m);a=abc(s)
        q=np.r_[hcoef,a];keys=[c+str(j)for c in ['g','t','u','v']for j in range(4)]
        delta=b-M@x-d*k
        return dict(**lab,velocity=k*1000.,endpoint=p*max(abs(x)),actual=p*max(abs(m)+abs(s)),
                 trend=p*max(abs(s)),**dict(zip(keys,q)),
                 **{'diff_'+j:t for j,t in zip(sp.KEYS,delta)})
    if fn=='central':
        out=[]
        for kind,vel in [('zero',0.),('published',K)]:
            z=sp.least(X,y-u*vel)
            if z is None:continue
            x,v,c,l,e=z
            out.append(dict(**at(x,vel),model=kind,dual=l,error=e))
        return out
    out=[];limits=[]
    for cap in ([.1,.2,.3,.4,.5,.6,.7,.85,.999]if fn=='main'else [.5,.7,.999]):
        limit=cap/p
        x,v,s,gap=sp.approximate(X,y,limit,u)
        def fit(vel):
            sol,k,h,r=sp.approximate(X,y-u*vel,limit,None)
            assert h>=s-2.e-4*(1.+s)
            return sol,h,r
        # The projection of a convex intersection onto K is an interval.
        # A scalar bound follows from the triangle inequality along u.
        right=(u@y+limit*sum(abs(u@X))+np.linalg.norm(u)*np.sqrt(crit))/(u@u)+.01
        left=2.*(u@y)/(u@u)-right
        assert left<v<right,(left,v,right)
        low=high=''
        if s<crit-1.e-5:
            def loss(vel):return fit(vel)[1]-crit
            low=1000.*brentq(loss,left,v,xtol=1.e-7)
            high=1000.*brentq(loss,v,right,xtol=1.e-7)
        r=dict(**lab,cap=cap,err=gap,minimum=s,zero=fit(0.)[1],published=fit(K)[1],
               rigid=fit(.22181057637046)[1],best=v*1000.,lower=low,upper=high)
        if low!='':
            for value,key in [(0.,'zero'),(1000.*K,'published')]:
                assert (low<value<high)==(r[key]<crit)or abs(r[key]-crit)<.0001
        limits.append(r)
        if fn=='main':
            for kind,k in [('zero',0.),('published',K)]:
                sol,h,z=fit(k)
                row=at(sol,k)
                assert row['actual']<=cap+.00001
                out.append(dict(**row,model=kind,cap=cap,loss=h,gap=z))
    return out,limits
def solve(mode):
    c=load_gradient(mode);out=[];limits=[];cases=[]
    for j in range(6):
        for sub in (['full','no_low']if not j else ['full']):
            main=j==0 and sub=='full'
            s=setup(mode,c,j,sub)
            for name in CHANNELS if main else ('four','all'):
                for r in ([0.,.1,.25,.5,1.]if main else [0.,1.]):
                    out.extend(selected(s,name,r,'central'))
                    a,b=selected(s,name,r,'main'if main else 'sensitivity')
                    cases+=a;limits+=b
            print(mode,j,sub,len(out),len(limits),flush=True)
    root=sg.ROOT/mode
    for key,rows in [('central',out),('amplitude',limits),('predictions',cases)]:bg.save(root/(key+'.csv'),rows)
if __name__=='__main__':solve(MODES[int(sys.argv[1])])
