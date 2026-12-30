"""Conditional velocity information for the five companion repeats.

With no existing velocity on B, reflection of its sky orbit leaves its
posterior density invariant. Marginalize both signs. Bound the multiplicative
update for every possible phase, including arbitrary convex combinations of
the velocity during each exposure or sequence. Only for a single moving
spectrum B, with one free constant (or separate instrument constants).
"""
from sloan_joint import *
from scipy.optimize import brentq
from itertools import product
from math import cosh,tanh,exp,sqrt
OPT=('lp216','w12','w26','w32','w33')
NREP=(2,2,2,2,6)
def upper(r,z):
    if r<=1. or z<=0.:return 1.
    def slope(v):return r*tanh(r*v)-v
    t=z if slope(z)>=0 else brentq(slope,1.e-12,max(z,r+1.))
    return exp(-.5*t*t)*cosh(r*t)
def amp(M,mp,per,e):
    return T*KV*(M/J)**(1./3.)*mp/M/(Y**(2./3.)*per**(1./3.)*np.sqrt(1.-e*e))
class Optical:
    def __init__(self,k):
        self.k=k
        e=read(k,'op_exposures')
        c=read(k,'op_calibration')
        weights=read(k,'op_weight')
        self.info={r['method']:r for r in weights}
        self.n=n=len(c);self.count=len(e)
        self.t=np.array([float(r['t'])for r in e])
        # Exposure gates have TAI-BEG and TAI-END. Their centers set the
        # effective time. Gate widths are compared with the midpoints.
        self.span=np.array([(float(r['end'])-float(r['start']))/86400. for r in e])
        self.center=[];self.W={}
        for m in ('w','time_weight','equal'):
            H=np.zeros((len(e),n))
            for j,r in enumerate(e):H[j,int(r['i'])]=float(r[m])if m!='equal'else 1.
            assert min(H.sum(axis=0))>0.
            self.W[m]=H/H.sum(axis=0)
        self.center=self.t@self.W['w']
        col=lambda name:np.array([float(x[name])for x in c])
        self.y=col('calibrated');self.raw=col('velocity')
        D=np.diag(col('formal')**2)
        cov=D+np.diag(col('added')**2)+np.outer(col('common'),col('common'))
        self.V={};self.cap={};self.status=[]
        for mode,y,C in [('cal',self.y,cov),('formal',self.raw,D),('split',self.y,cov),('twice',self.y,4.*cov)]:
            R=np.eye(n)[1:]-np.eye(n)[0]
            if mode=='split'and c[0]['cross']=='1':R=np.eye(n)[2:]-np.eye(n)[1]
            Q=R.T@np.linalg.inv(R@C@R.T)@R
            u=np.array(list(product([-1.,1.],repeat=n)))
            cap=sqrt(max(np.sum((u@Q)*u,1)))
            R0=sqrt(max(0.,y@Q@y))
            assert abs(R0-float(self.info[mode]['norm']))<1.e-7 and abs(cap-float(self.info[mode]['cap']))<1.e-7
            assert np.max(abs(Q.sum(1)))<1.e-8
            self.V[mode]=(Q,y)
            self.cap[mode]=(R0,cap)
        self.maxerr=0.;self.ge=0.;self.motion=0.
    def test(self,name,v,kmax):
        Q,y=self.V[name]
        m=v@Q;pair=-.5*(v*m).sum(1)
        r=m@y
        sign=np.column_stack((pair+r,pair-r))
        lr=both(sign)
        R,c=self.cap[name];z=c*kmax
        assert max(-.5*z*z-lr)<1.e-9 and max(lr)<=np.log(upper(R,z))+1.e-9
        bound=R*np.sqrt(np.maximum(0.,-2.*pair))
        self.ge=max(self.ge,float(max(abs(r)-bound)))
        assert self.ge<1.e-7
        for j,x in enumerate((v[:80],-v[:80])):
            n=y-x
            val=-.5*(np.sum(n*(n@Q),1)-y@Q@y)
            self.maxerr=max(self.maxerr,max(abs(val-sign[:len(x),j])))
        assert self.maxerr<1.e-7
        return lr,sign
    def methods(self,p,K):
        base=exposure(p,self.t,self.span)
        u=base@self.W['w']
        self.motion=max(self.motion,max(np.ptp(u,axis=1)))
        q,pn=self.test('cal',u,K)
        # The velocity is a constant plus K cos(nu + omega).
        # The constant is projected out. Validate the data-independent
        # bound for arbitrary mixtures at the actual orbital speeds.
        Q=self.V['cal'][0];z=self.cap['cal'][1]
        Kp=T*KV*p[:,3]/p[:,0]*np.sqrt((1.-p[:,4]**2)/(1.-p[:,1]**2))
        assert max(Kp)<=K+1.e-8
        assert max(np.sum((u@Q)*u,axis=1)-(z*Kp)**2)<1.e-8
        res={'cal':q}
        for k in ('time_weight','equal'):
            res[k]=self.test('cal',base@self.W[k],K)[0]
        res['inst']=self.test('cal',exposure(p,self.t)@self.W['w'],K)[0]
        res['single']=self.test('cal',exposure(p,self.center),K)[0]
        for k in ('split','formal','twice'):res[k]=self.test(k,u,K)[0]
        return res,np.ptp(u,axis=1)
    def bounds(self,M):
        vals=[]
        for name,(r,c) in self.cap.items():
            for tag,m,p,e in [('unit',1.,10.,.8),('ratio',.1*M,10.,.8),('giant',13.,10.,.8),
                ('unit_circular',1.,10.,0.),('medium',1.,100.,.5)]:
                K=amp(M,m,p,e)
                z=c*K
                vals.append(dict(key=self.k,method=name,law=tag,host=M,mass=m,minimum=p,e=e,v=K,
                    dof=self.info[name]['dof'],R=r,cap=c,z=z,low=exp(-z*z/2.),high=upper(r,z),
                    signed_high=exp(.5*r*r-.5*max(0.,r-z)**2)))
        return vals
def allfits(tag,k,rep):
    if k=='lp216':
        case=k;folder=S/'outputs'/'extended'
    else:
        case=next(r['case']for r in rd(P/'targets.csv')if r['key']==k)
        folder=S/'outputs'/'cold'
    opt=Optical(k)
    result=[];checks=[];nights=[]
    for j in (2,3):
        d=loadbank(folder,case,j,rep)
        z=d['p'];M=d['meta'][:,5];m=d['meta'][:,7]
        assert np.ptp(M)<1.e-8 and min(z[:,21])>=10.-1.e-6 and max(z[:,21])<=300.00001
        assert max(z[:,22])<=.8 and max(m/M)<=.10000001
        b=z[:,21:28];mass=M[0]
        assert max(abs(b[:,3]/((M/J)*(b[:,0]/Y)**2)**(1./3.)-m/M))<1.e-8
        K=amp(mass,mass*.1,10.,.8)
        methods,span=opt.methods(b,K)
        priors={'original':np.log(d['w'])}
        if k=='w32'and j==3:
            c,fit,gal,source=system(k)
            h=fit(c,3)
            assert c==case
            ir=Velocity(k,gal)
            V=gaia(h,z)
            ext,w=ir.predict(z[:,14:21])
            for pv in ('cal','free','pixel_width'):
                priors[pv]=priors['original']+both(V+ext[pv])-both(V)
        for host,logw in priors.items():
            logw=logw-logsumexp(logw)
            for typ,q in methods.items():
                row=dict(key=k,case=case,rep=rep,model=j,primary=host,method=typ,host_mass=mass,
                          visits=opt.n,red_exposures=opt.count,n=len(logw))
                w=np.exp(logw)
                ll=logsumexp(logw+q)
                v=np.exp(logw+q-ll)
                result.append(dict(**row,delta=ll,factor=np.exp(ll),prior=1./(w@w),ess=1./(v@v),peak=max(v),
                    m_before=w@m,m_after=v@m,mean_before=w@span,gt1_before=w@(m>1.),gt1_after=v@(m>1.),
                    max_dlog=max(abs(q-methods['cal'])),maximum=max(q),minimum=min(q)))
    checks.append(dict(key=k,case=case,rep=rep,use_qualified=int(k in ('w12','lp216','w32','w33')),
             mass=mass,span=opt.motion,algebra=opt.maxerr,schwarz=opt.ge))
    root=P/'windows'/tag;root.mkdir(exist_ok=True,parents=True)
    for category,rows in [('terms',result),('checks',checks)]+([('bounds',opt.bounds(mass))] if rep==0 else []):
        wr(root/(category+'_'+k+'_'+str(rep)+'.csv'),rows)
    print(checks,len(result),flush=True)
if __name__=='__main__':
    j=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    grid=[(k,r)for r in range(max(NREP))for k,n in zip(OPT,NREP)if r<n]
    allfits(sys.argv[1],*grid[j])
