"""Broad-maximum sensitivity, post hoc constrained fits and extrapolation audit."""
from scipy.optimize import minimize
from likelihood import *
from host_groups import subset

class Broad(Likelihood):
    def __init__(self,data,alpha=None,allow_period=True):
        self.alpha=alpha
        self.allow_period=allow_period
        super().__init__(data,'period' if allow_period else 'broad')
        self.bend=self.columns.index('bend')
        self.cross=self.columns.index('host_tilt')
        self.prepare()
    def prepare(self):
        c=self.data
        self.X=self.alter(self.X,np.log(np.r_[c.event.m,c.selection.m]))
    def alter(self,X,h):
        if self.alpha is None:return X
        a=self.alpha
        Z=X.copy()
        Z[:,self.bend]=X[:,self.bend]-2*a*X[:,self.cross]+a**2*h*h
        Z[:,self.cross]=0.
        return Z
    def sub(self,fold):
        return Broad(self.data.sub(fold),self.alpha,self.allow_period).template(self.shape,self.band,self.width)
    def fit(self,amp=0.,initial=None):
        a=float(amp)
        if a in self.cache and initial is None:return self.cache[a]
        if initial is None:initial=min(self.cache.items(),key=lambda x:abs(x[0]-a))[1].b if self.cache else self.start
        # A nonpositive quadratic excludes minima. A nearly zero curvature does not localize a maximum.
        k=self.ne
        if self.transform is None:
            sel=self.X[k:]
            diag=(sel**2).T@self.base(self.start)[k:]+self.invvar
            self.transform=np.sqrt(1./diag)
        T=self.transform
        bounds=[(None,None)]*len(T)
        bounds[self.bend]=(None,0.)
        def f(z):
            val=self.calc(T*z,a)
            return -val[0],-T*val[1]
        opt=minimize(f,initial/T,jac=True,method='L-BFGS-B',bounds=bounds,
          options={'gtol':2.e-6,'ftol':1e-13,'maxiter':200,'maxls':40})
        b=opt.x*T
        val,g,s,lk=self.calc(b,a)
        if abs(b[self.bend])<1.e-7:g[self.bend]=min(0,g[self.bend])
        err=max(abs(g*T))
        if not np.isfinite(val) or err>.003:raise RuntimeError((opt.message,err))
        result=Fit(b,val,lk,s,opt.nfev,err)
        self.cache[a]=result
        if a==0.:self.zero=result
        return result

def extrapolate(t,b):
    """Audit extrapolations under the smooth model. These totals are not occurrence estimates."""
    rows=[]
    for m in [.65,.75,.9,1.,1.2,1.35]:
        field=t.data.name=='Gaia'
        low,high=(2.,50.) if field else (.3,40.)
        nq,nx=80,100
        q=np.exp(np.log(low)+np.log(high/low)*(np.arange(nq)+.5)/nq)
        if field:
            p=np.exp(np.log(100)+np.log(80)*(np.arange(nx)+.5)/nx)
            p,q=np.meshgrid(p,q)
            a=axis(p,m,q)
            normal=(2/3)*np.log(80.)*np.log(25.)
        else:
            a=np.exp(np.log(10)*(np.arange(nx)+.5)/nx)
            a,q=np.meshgrid(a,q)
            p=period(a,m,q);normal=np.log(10)*np.log(high/low)
        h=np.full(p.size,m);z=np.zeros(len(h))
        cloud=Cloud(q.ravel(),a.ravel(),p.ravel(),z,h,z,z,z,z,z)
        X=matrix(cloud,t.data.name,t.smooth,t.fe)[0]
        if isinstance(t,Broad):X=t.alter(X,np.log(h))
        density=np.exp(X@b)
        rows.append(dict(survey=t.data.name,msun=m,full_domain=normal*np.mean(density),
                    restricted=normal*np.mean(density*((cloud.a>=1)&(cloud.a<4)&(cloud.q>=5)&(cloud.q<20))),
                    max_density=max(density)))
    return rows

def run():
    groups=[gdata(draws=128),rdata(blocks=2,draws=128)]
    compare=[];peaks=[];extrap=[]
    for data in groups:
        for with_period in [True,False]:
            for alpha in [None,-2.,-1.,-.5,0.,1/3,2/3,1.,1.5,2.,2.5,3.]:
                t=Broad(data,alpha,with_period).template()
                sol=t.fit()
                x=sol.b[t.columns.index('tilt')];c=sol.b[t.bend]
                scale=8 if t.data.name=='Gaia' else 2.
                center=2.45*np.exp(np.clip(-x/(2*c),-12.,12.)) if c<-.02 else np.nan
                peaks.append(dict(survey=data.name,period_feature=int(with_period),alpha=alpha if alpha is not None else 'free',
                   score=sol.score,loglike=sol.loglike,bend=c,tilt=x,ref_q=scale,interior_radius_at_one=center if 1<=center<=8 else '',
                   localized=int(1<=center<=8),gradient=sol.error))
                print(data.name,int(with_period),alpha,round(sol.score,3),round(c,3),round(center,3),flush=True)
                if with_period and alpha in [None,0.,1/3,1.]:
                    for feat in ('fixed','small_grains'):
                        compare.append(dict(model=str(alpha),**Joint(t).template(feat).report()))
            save(R/'broad_peaks.csv',peaks)
        for model in [Likelihood(data),Likelihood(data,'flex'),Broad(data),Broad(data,1.)]:
            label='shape_'+str(model.alpha) if isinstance(model,Broad) else model.smooth
            extrap.extend(dict(model=label,**v) for v in extrapolate(model,model.fit().b))
        save(R/'extrapolations.csv',extrap)
        save(R/'constrained.csv',compare)
    # Stress the unstable cell using smooth shape constraints and inspect out-of-sample behavior.
    check=[]
    for noise in ['residual','intact']:
        sample=subset(gdata(noise=noise,draws=128),0)
        for label,model in [('free',Likelihood(sample)),('concave',Broad(sample)),('common_shape',Broad(sample,1.))]:
            model.template('fixed')
            for fold in [0,1]:
                t=model.sub(fold);v=model.sub(1-fold)
                own=Joint(t).best()
                def evaluate(a):
                    sol=t.fit(a)
                    return v.calc(sol.b,a,True)
                ref=evaluate(0.)
                pred=evaluate(own)
                check.append(dict(noise=noise,model=label,train=fold,A=own,n=v.n,
                 null_expected=ref['selection'].sum()+sum(v.data.const),additional_expected=pred['selection'].sum()+sum(v.data.const),
                 gain=pred['loglike']-ref['loglike'],slope=t.fit().slope))
    save(R/'unstable_fold.csv',check)
if __name__=='__main__':run()
