"""Independent pressure test of paired detections. Move more sampling
density to narrow modes, retaining full prior support and restoring
its original measure. 'faint' changes only the prior on the unknown A
planet while leaving both known orbits and the matched B prior intact.
"""
from renew_path import *
def chart(knots):
    """Add normalized uniform windows to a flat proposal on (0,1)."""
    x=np.unique([0.,1.]+[u for a,b,w in knots for u in (a,b)])
    assert x[0]==0. and x[-1]==1.
    c=.5*(x[1:]+x[:-1]);rho=np.ones_like(c)*(1.-sum(z[2] for z in knots))
    for a,b,w in knots:rho+=w/(b-a)*((c>a)&(c<b))
    y=np.r_[0.,np.cumsum(rho*np.diff(x))]
    assert abs(y[-1]-1.)<1.e-12 and min(rho)>.02
    y[-1]=1.
    return x,y,-np.log(rho)
def transform(x,map0,undo):
    a,b,l=map0
    if not undo:a,b=b,a
    return np.interp(x,a,b),l[np.searchsorted(a[1:-1],x)]
def pole(v,eps,undo):
    # v and the physical unit cosine both run from 0 to 1.
    # y=1-|cos(i)| is uniform under the physical prior.
    u=2.*v-1.;y=1.-abs(u)
    if undo:
        jac=2.*np.log(y+eps)-np.log(eps)-np.log1p(eps)
        z=y*(1.+eps)/(eps+y)
    else:
        jac=np.log(eps)+np.log1p(eps)-2.*np.log(1.+eps-y)
        z=eps*y/(1.+eps-y)
    return .5*np.where(u<0.,z,2.-z),jac
class Precision(Move):
    def __init__(self,key,edge,kind):
        super().__init__('bc' if key=='faint' else key,edge,kind)
        self.kind=kind
        if key=='faint':
            for par in [self.n,self.m]:
                par.key='faint'
                if par.j&1:
                    M=par.h.meta[2]
                    assert par.h.bound[0][0]==14
                    par.h.bound[0]=(14,.03/(J*M**(2./3.)),np.log(13./.03))
        self.key=key
        self.incl=self.q=0.
        if self.host==1:return
        br=self.m.h.period
        self.pmin,self.pspan=br[0],np.log(br[1]/br[0])
        def f(v):return np.log(v/br[0])/self.pspan
        self.dec=self.m.h.bound[0][1:];w=[.76,1.,1.16][kind]
        # Every proposal includes the flat density on the full prior.
        # All below intervals are in days unless indicated otherwise.
        camp={'j15':[(52.15,53.85,.22),(48.,56.,.1),(161.,182.,.27),(142.,206.,.08)],
              'bc':[(110.,120.,.18),(113.9,116.4,.26),(248.,265.,.08),(80.,136.,.11)],
              'faint':[(110.,120.,.11),(113.9,116.4,.20),(248.,265.,.05),(80.,136.,.07)],
              'cir':[(35.,53.,.10),(74.,98.,.08)],
              'hy':[(31.,54.,.10),(130.,168.,.10),(238.,300.,.21)]}
        self.Pfit=chart([(f(a),f(b),w*z) for a,b,z in camp.get(key,[])])
        # In J1520 the prior variable is angular amplitude scaled by P^(-2/3).
        # The full mass, parallax and fraction cuts in model.cpp still apply.
        self.light=chart({'j15':[(.375,.91,.33),(.687,.861,.46)],
                        'bc':[(0.,.40,.39),(0.,.125,.29)],
                        'inner':[(0.,.4,.39),(0.,.125,.29)],
                        'faint':[(0.,.40,.46)],'hy':[(0.,.31,.29)],
                        'cir':[(0.,.31,.27)]}.get(key,[]))
        # Parameter (m/s) for the inclination proposal only.
        if self.m.bc:self.incl=[6.,12.,21.][kind] if key!='faint' else [8.,18.,44.][kind]
    def warp(self,U,undo=False):
        if self.host==1:return U.copy(),np.zeros(len(U))
        V=U.copy();k=self.c
        V[:,k],a=transform(U[:,k],self.Pfit,undo)
        V[:,k+3],b=transform(U[:,k+3],self.light,undo)
        if self.incl:
            # The determinant remains triangular when conditioning on
            # the physical period, eccentricity and amplitude.
            W=U if undo else V
            P=self.pmin*np.exp(self.pspan*W[:,k])
            K=1.e3*T*ll.KV*self.dec[0]*(P/Y)**(2./3.)*np.exp(self.dec[1]*W[:,k+3])/(P*np.sqrt(1.-(.8*W[:,k+1])**2))
            eps=np.maximum(.5*(self.incl/K)**2,2.e-7)
            V[:,k+4],g=pole(U[:,k+4],eps,undo);b+=g
        return V,a+b
    def extra(self,V,P,M):
        pa=P[:,14]
        x={'case':self.m.case+'-faintA'} if self.key=='faint' else {}
        for label,a,b in [('p53',52.15,53.85),('p55',54.,56.),('p172',161.,182.),('p115',113.9,116.4),
                          ('p110_120',110.,120.),('p257',248.,265.),('p240',240.,300.)]:
            ok=(pa>=a)&(pa<b);x[label]=ok.mean()
            if ok.sum()>20:
                for k,F in zip(['P','mass','cos','e','f','axis'],[pa,M[:,2],P[:,18],P[:,15],M[:,9],P[:,17]*(1. if self.m.h.close else M[:,4])]):
                    for r,g in zip([16,50,84],np.percentile(F[ok],[16,50,84])):x[label+'_'+k+str(r)]=g
        if self.m.bc:
            x['mA_below_1']=(M[:,2]<1.).mean()
            x['mA_below_013']=(M[:,2]<.13).mean()
            x['inside']=(pa**(2./3.)*(1.+P[:,15])<P[:,80]**(2./3.)*(1.-P[:,81])).mean()
        return x
def check(key):
    rng=np.random.default_rng(288007)
    res=[]
    for kind in range(3):
        p=Precision(key,'A0',kind)
        n=12000
        U=rng.random((n,p.m.d));err=p.prior_check(U)
        V,w=p.warp(U)
        # Direct determinant on diagonal entries at interior points.
        z=np.zeros(4096);step=2.e-6
        for k in (0,3,4):
            i=p.c+k;A=U[:len(z)].copy();B=A.copy()
            A[:,i]-=step;B[:,i]+=step
            d=(p.warp(B)[0][:,i]-p.warp(A)[0][:,i])/(2.*step)
            z+=np.log(d)
        dev=np.abs(z-w[:len(z)])
        # Finite differences may span a density jump.
        assert np.quantile(dev,.998)<.001,(key,kind,dev.max())
        inv=p.warp(V,True)[0]
        if key=='faint':
            a,W=p.m.vector(V[:400]);ix=p.c
            check_m=a[:,17]*(J*p.m.h.meta[2])/(p.m.h.meta[2]*(a[:,14]/Y)**2)**(1./3.)
            assert abs(check_m-.03*(13./.03)**V[:400,ix+3]).max()<1.e-9
        for grid in [p.Pfit,p.light]:
            u,c,r=grid
            assert max(abs(np.diff(c)*np.exp(r)-np.diff(u)))<1.e-12
        r=dict(key=key,kind=kind,n=n,inv=err,u=abs(inv-U).max(),diff=np.median(dev),q998=np.quantile(dev,.998))
        print(r,flush=True);res.append(r)
    D.mkdir(parents=True,exist_ok=True)
    ll.write(D/('proposal_'+key+'.csv'),res)
if __name__=='__main__':
    if sys.argv[1]=='check':check(sys.argv[2])
    else:
        mode,run,keys,edges,count,moves,offset,source=sys.argv[1:9]
        slots=[(a,b)for a in keys.split(',')for b in edges.split(',')]
        i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
        key,edge=slots[i%len(slots)]
        fit(key,edge,i//len(slots)+int(offset),int(count),int(moves),run,source,mode=='test',Precision)

