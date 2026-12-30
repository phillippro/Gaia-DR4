"""Matched short-orbit tests for the three image-resolved binaries.

Condition on draws of the long orbit. Compare a signed signal on the
first component with its exact mirror on the second. The two cases
carry identical relative displacements and differ in absolute motion.
A third comparison samples the second under its own mass prior.

A high-precision conditional calculation uses the linear response and
integrates all jitter scales. A smaller, independent calculation uses
the actual nonlinear detector intensities, with per-visit Gaussian
quadrature and shared samples of the noise and calibration.
"""
from visit_exact import *
RJ=71492./149597870.7

class Series:
    def __init__(self,source,code,form,rep,count):
        self.m,x,d,self.plx=load_state(source,code,form,count,rep)
        c=self.c=self.m.C;self.n=n=c.n
        self.X=x;self.data=d
        assert len(x)==count
        self.z=self.m.solve(x)
        self.chk=max(abs(self.z-d['ln']));assert self.chk<2.e-6
        self.t=c.t;self.photo=code in ('bc','vc')
        if self.photo:
            t,y,s=prepare('hold')
            self.t=np.r_[c.t,t]
            self.res=y[None]-predict(d['h'],t)
            self.inverse=np.linalg.inv(s)
        self.R=Spectrum(c,'rel',88)
        self.err=0.
    def scenes(self,u,law,two=True):
        d=self.data;n=self.n;c=self.c;h=d['h'];m=d['mass'];F=d['frac']
        # trial reflex fractions in the two unresolved subsystems.
        a=m*(1.-F);b=m*F
        P=.5*600.**u[:,1]
        q=.001*100.**u[:,0]
        frac=q/(1.+q);high=law=='high'
        mp=13.**u[:,0]if high else a*frac
        mp2=13.**u[:,0]if high else b*frac
        same=mp*(b/a)**(2./3.)
        v=u[:,2:7]
        base,_,gb,amp=inner(h,m,F,P,mp/a,'B',v)
        mirror,_,gm,am=inner(h,m,F,P,same/b,'C',v)
        actual,_,gc,ac=inner(h,m,F,P,mp2/b,'C',v)
        # Copy eccentricity, accounting for different size cutoffs.
        gm*=(1.+mirror[:,1])/(1.+base[:,1])
        mirror[:,1]=base[:,1]
        reach=(b/J*(P/Y)**2)**(1./3.)*(1.-base[:,1])
        mirror[:,3:]*=-1.
        for par in (base,mirror,actual):par[:,3:]*=self.plx/pi
        dy=predict(base,self.t)
        e=max(np.max(abs(predict(mirror[:32],self.t)+dy[:32])),max(abs(am-amp)))
        self.err=max(self.err,e)
        assert self.err<1.e-7
        r=c.project(dy[:,:n])
        a1=np.c_[r,-r];a2=np.c_[r*0.,-r]
        assert np.array_equal(a1[:,n:],a2[:,n:])
        s=adjustment(self.res,self.inverse,-dy[:,n:])if self.photo else np.zeros(len(dy))
        out={'B':(a1,s),'mirror':(a2,s)}
        if two:
            dc=predict(actual,self.t)
            z=c.project(dc[:,:n])
            sc=adjustment(self.res,self.inverse,dc[:,n:])if self.photo else np.zeros(len(dc))
            out['C']=(np.c_[0.*z,z],sc)
        # Match the physical support for all requested labels in each
        # draw. The mirror uses the prior induced by the first label.
        good=(reach>=3.*RJ)&(mp<a*.5)&(same<b*.5)
        guard=np.minimum(gb,gm)
        if two:
            good&=mp2<b*.5
            guard=np.minimum(guard,gc)
        params=dict(P=P,m=mp,mC=mp2,mCopy=same,amp=amp*self.plx/pi,ampC=ac*self.plx/pi,
                    guard=guard,ok=good,host=a,hostC=b)
        return out,params
    def prepare(self,seed,q):
        self.q=q
        self.I=I=VisitIntegral(self.m)
        self.B,_,self.j=conditional(self.m,self.X,seed)
        self.mu,self.l=I.center(self.X,self.j)
        m=self.m
        b=np.searchsorted(m.j,self.j)
        l=m.terms(self.X)[np.arange(len(self.X)),b]-m.norm[b]
        e=max(abs(l-self.l))
        assert e<1.e-6,e
        self.delta,er=I.solve2(self.B,self.X,self.j,q)
        self.ver=max(er,e)
    def evaluate(self,scenes,exact):
        out={}
        out['local']={'none':np.zeros(len(self.X))}
        if exact:out['detector']={'none':self.delta}
        for k,(dx,image)in scenes.items():
            x=self.X+dx
            out['local'][k]=self.m.solve(x)-self.z+image
            if k=='mirror':
                X=self.X[:60];Y=scenes['B'][0][:60]+X
                self.err=max(self.err,max(abs(self.R.solve(x[:60])-self.R.solve(Y))))
                assert self.err<1.e-7
            if exact:
                mu,l=self.I.center(x,self.j)
                # The conditional Gaussian covariance is independent
                # of the orbital signal at a fixed noise scale.
                B=self.B+mu-self.mu
                z,e=self.I.solve2(B,x,self.j,self.q)
                self.ver=max(self.ver,e)
                out['detector'][k]=l-self.l+image+z
        return out
def report(label,U,A,rows,bins):
    for kind,t in U.items():
        h=dict(**label,score=kind)
        y=A['ok']&(A['guard']>=5.)
        for lo,hi in ((0.,301.),(.5,10.),(10.,40.),(40.,100.),(100.,300.)):
            for ma,mb in ([(0.,999.)]if lo==0. else[(0.,1.),(1.,5.),(5.,9.),(9.,13.01),(13.01,999.)]):
                use=y&(A['P']>=lo)&(A['P']<hi)&(A['m']>=ma)&(A['m']<mb)
                if sum(use)<4:continue
                r=dict(**h,n=sum(use),lo=lo,hi=hi,mlo=ma,mhi=mb,pass5=np.mean(y),pass8=np.mean(A['ok']&(A['guard']>=8.)))
                ele=np.flatnonzero(use)
                for k,z in t.items():
                    l=z[use]
                    g=logsumexp(l)
                    if not np.isfinite(g):break
                    w=np.exp(l-g)
                    r[k]=g-np.log(len(l))
                    r[k+'_ess']=1./(w@w)
                    r[k+'_peak']=max(w)
                    r[k+'_n']=sum(w>0.)
                    if not lo:
                        ok8=y&(A['guard']>=8.)
                        r[k+'_8']=meanlog(z[ok8])
                        hh=ele<len(z)//2
                        r[k+'_half']=logsumexp(l[hh])-logsumexp(l[~hh])
                        for p in ('m','P','amp','host','hostC','mCopy'):
                            qstats(r,k+'_'+p,A[p][use],w)
                if not all(k in r for k in t):continue
                if not lo:rows.append(r)
                else:bins.append(r)
        print(h['code'],kind,h['law'],*[round(rows[-1][k],5)for k in ('none','B','mirror','B_ess','B_peak')],flush=True)
def run(tag,code,form,count,rep,repeat,rules,laws,two):
    source='hold'if code in ('bc','vc')else 'stateMain'
    a=Series(source,code,form,rep,count)
    seed=zlib.crc32(f'pixsignal_{tag}_{code}_{rep}_{count}'.encode())
    u=qmc.Sobol(7,seed=seed).random_base2(int(np.log2(count*repeat)))
    assert len(u)==count*repeat
    exact=rules>0
    a.ver=0.
    if exact:a.prepare((seed+2389)%2**32,rules)
    rows=[];bins=[]
    for name in laws.split(','):
        m=defaultdict(lambda:defaultdict(list));v=defaultdict(list)
        for x in u.reshape(repeat,count,7):
            scenes,e=a.scenes(x,name,two)
            L=a.evaluate(scenes,exact)
            for key,d in L.items():
                for k,y in d.items():m[key][k].append(y)
            for k,val in e.items():v[k].append(val)
        d={k:records(x)for k,x in m.items()};par=records(v)
        label=dict(tag=tag,code=code,form=form,rep=rep,seed=seed,law=name,count=count,repeat=repeat,rule=rules,
                    match=a.err,verify=a.ver,stored=a.chk,nvisit=a.n,plx=a.plx)
        report(label,d,par,rows,bins)
    path=WIN/tag;path.mkdir(exist_ok=True)
    save(path/f'trial_{code}_{rep}.csv',rows)
    save(path/f'bands_{code}_{rep}.csv',bins)
if __name__=='__main__':
    tag,codes,form,count,repeat,rules,laws,labels=sys.argv[1:9]
    a=codes.split(',');r,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(a))
    run(tag,a[i],form,int(count),r,int(repeat),int(rules),laws,labels=='all')

