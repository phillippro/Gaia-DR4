"""HD 206893. Simultaneous Gaia, interferometry, earlier positions and stellar velocity model."""
import json, csv
import numpy as np
from numpy import sin,cos,pi
from scipy.optimize import least_squares
from model import DATA,OUT,table,Fit,kepler,signal,initial,P0,REF,YR,AU,MJ,BASE_LO,BASE_HI,DEG

SID=6843672087120107264
meta=json.loads((DATA/'source.json').read_text())
BEFORE=json.loads((DATA/'before.json').read_text())['main']
G=table('gaia_al.csv')
V=table('gaia_rv.csv')
AUYR=AU/(YR*86400*1000)
RAD_MAS=206264806.247
def write(file,rows):
    with (OUT/file).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
        w.writeheader();w.writerows(rows)

def offsets(t,s,c,pf):
    # Perspective correction. Proper motion and radial velocity only set this small correction.
    vr=np.median(V['rv'])
    pl=float(meta['parallax'])
    return vr*t*pl/(AUYR*RAD_MAS)*(t*(float(meta['pmra'])*s+float(meta['pmdec'])*c)+pl*pf)

def projection(cov,cols):
    W=np.linalg.inv(np.linalg.cholesky(cov))
    Q,R=np.linalg.qr(W@cols,mode='complete')
    k=cols.shape[1]
    assert np.linalg.matrix_rank(R)==k
    return Q[:,k:].T@W, np.linalg.solve(R[:k],Q[:,:k].T@W)

def times(g):
    return g['mjd_tcb']

class Joint:
    def __init__(self,*,gaia=True,rvs=False,al_floor=0.,group=0.,al_scale=1.,
                 al_drop=None,color=True,free_gaia_plx=False,rv_floor=375.,**kwargs):
        self.base=base=Fit(**kwargs)
        assert not base.fixed
        self.gaia,self.rvs,self.free_plx=gaia,rvs,free_gaia_plx
        self.ni,self.nh=len(base.g),len(base.s)
        self.n=self.ni
        self.b=base.b
        self.c=base.c
        self.g=g=G if gaia else G[:0]
        if al_drop is not None:
            self.g=g=g[~np.isin(g['transit_id'],np.atleast_1d(al_drop))]
        self.v=v=V if rvs else V[:0]
        self.t=np.r_[base.t,times(g),times(v)]
        n=self.ni
        self.ia=slice(n+self.nh,n+self.nh+len(g))
        self.iv=slice(self.ia.stop,None)
        self.W=base.W
        self.WR=base.WR
        self.epochs=g['t']
        self.s,self.c0,self.pf=sin(g['psi']),cos(g['psi']),g['pf']
        self.gaia_obs=g['y']+offsets(g['t'],self.s,self.c0,self.pf)
        if gaia:
            self.groups=np.cumsum(np.r_[0,np.diff(times(g))>4])
            dt=g['t']
            nuisance=np.column_stack([self.s,self.c0,self.s*dt,self.c0*dt])
            if color:nuisance=np.c_[nuisance,g['tmpl']]
            if free_gaia_plx:nuisance=np.c_[nuisance,self.pf]
            cov=np.diag((g['sig']*al_scale)**2+al_floor**2)+group**2*(self.groups[:,None]==self.groups[None,:])
            self.alop,self.alm=projection(cov,nuisance)
            self.cov=cov
            self.nuisance=nuisance
        else:self.alop=np.empty((0,0))
        if rvs:
            sigv=np.hypot(1000*v['err'],rv_floor)
            self.vop,self.vm=projection(np.diag(sigv**2),np.ones((len(v),1)))
        else:self.vop=np.empty((0,0))
        self.prior=1 if gaia else 2
        self.blocks=[2*n,self.nh,self.alop.shape[0],self.vop.shape[0],self.prior]
        k=np.cumsum([0]+self.blocks)
        self.blockslices=[slice(a,b) for a,b in zip(k[:-1],k[1:])]
        self.nobs=k[-1]
        self.adjust=np.zeros(self.nobs)

    def predict(self,p,hosts='',period=P0):
        # The A subsystem carries all inner planetary mass, the B side any satellite.
        ma,mb,mc,plx,gamma=p[12:17]
        mb,mc=mb/MJ,mc/MJ
        q=mc/(ma+mc);Q=mb/(ma+mc+mb)
        xb,yb,vb=kepler(self.t,p[:6],ma+mc+mb)
        xc,yc,vc=kepler(self.t,p[6:12],ma+mc)
        I=slice(0,self.n)
        x=plx*np.where(self.b,xb[...,I]+q*xc[...,I],xc[...,I])
        y=plx*np.where(self.b,yb[...,I]+q*yc[...,I],yc[...,I])
        east=-plx*(Q*xb[...,self.ia]+q*xc[...,self.ia])
        north=-plx*(Q*yb[...,self.ia]+q*yc[...,self.ia])
        va=gamma-Q*vb-q*vc
        for j,h in enumerate(hosts):
            per=period[j] if isinstance(period,(list,tuple)) else period
            dx,dy,dv=signal(self.t,p[17+4*j:21+4*j],per,plx)
            if h=='A':
                # Positive apparent motion in B-A and c-A means negative motion of A.
                x=x+dx[...,I]; y=y+dy[...,I]
                east=east-dx[...,self.ia]; north=north-dy[...,self.ia]
                va=va-dv
            elif h=='B':
                x=x+dx[...,I]*self.b; y=y+dy[...,I]*self.b
            else:raise ValueError(h)
        al=east*self.s+north*self.c0+plx*self.pf
        return x,y,va[...,self.n:self.n+self.nh],al,va[...,self.iv]

    def resid(self,p,hosts='',period=P0):
        x,y,v,a,r=self.predict(p,hosts,period)
        dx=x-self.base.xy[:,0]; dy=y-self.base.xy[:,1]
        out=np.empty((*x.shape[:-1],self.nobs))
        img,hr,ast,gr,pr=self.blockslices
        out[...,0:2*self.n:2]=self.W[:,0,0]*dx
        out[...,1:2*self.n:2]=self.W[:,1,0]*dx+self.W[:,1,1]*dy
        out[...,hr]=(v-self.base.s[:,1])@self.WR.T
        if self.gaia:out[...,ast]=(a-self.gaia_obs)@self.alop.T
        if self.rvs:out[...,gr]=(r-1000*self.v['rv'])@self.vop.T
        out[...,pr.start:pr.start+1]=(p[12]-1.29)/.10
        if not self.gaia:out[...,-1:]=(p[15]-24.5275)/.0354
        return out+self.adjust

    def jac(self,p,hosts='',period=P0):
        # Simultaneous forward differences with no finite differences of fitted offsets.
        steps=2.e-8*np.maximum(np.abs(p),1.)
        pars=np.vstack([p,p+np.diag(steps)]).T[...,None]
        z=self.resid(pars,hosts,period)
        return ((z[1:]-z[:1])/steps[:,None]).T

    def fit(self,p,hosts='',period=P0,window=None,maxeval=350):
        lo=BASE_LO+[-1.,-10.,-30.,-30.]*len(hosts)
        hi=BASE_HI+[1.,10.,30.,30.]*len(hosts)
        if window is None:
            args=(hosts,period)
            x=p
            fun,jac=self.resid,self.jac
        else:
            lo=lo+[window[0]];hi=hi+[window[1]]
            x=np.r_[p,period]
            args=()
            def which(z):
                return [z,P0] if hosts=='AB' else z
            def fun(x):
                return self.resid(x[:-1],hosts,which(x[-1]))
            def jac(x):
                a=self.jac(x[:-1],hosts,which(x[-1]))
                dp=1e-7*x[-1]
                d=(self.resid(x[:-1],hosts,which(x[-1]+dp))-fun(x))/dp
                return np.c_[a,d]
        res=least_squares(fun,np.clip(x,lo,hi),jac=jac,args=args,bounds=(lo,hi),x_scale='jac',
                          ftol=3.e-9,xtol=2.e-11,max_nfev=maxeval)
        return res

    def summary(self,res,host,tag,period=P0):
        p=res.x
        r=dict(case=tag,host=host or 'none',period_d=period if host else '',score=2*res.cost,
               n_effective=self.nobs,n_fit=len(p),converged=bool(res.success),iterations=res.nfev)
        for k,sl in zip(['imaging','harps','along_scan','rvs','constraints'],self.blockslices):
            r[k]=res.fun[sl]@res.fun[sl]
        r.update(star_mass_solar=p[12],B_total_mj=p[13],c_total_mj=p[14],plx_mas=p[15])
        for i,h in enumerate(host):
            alpha,inc=abs(p[17+4*i]),p[18+4*i]
            per=period if i==0 else P0
            mass=p[12] if h=='A' else p[13]/MJ
            r[h+'_axis_mas']=alpha
            r[h+'_mass_mj']=alpha/p[15]*mass**(2/3)*(YR/per)**(2/3)*MJ
            r[h+'_K_mps']=alpha/p[15]*2*pi*AU/86400/per*abs(sin(inc))
            r[h+'_i_deg']=np.arccos(cos(inc))/DEG
        r['parameters']=json.dumps(p.tolist())
        return r

if __name__=='__main__':
    for tag,kw in [('old',dict(gaia=False)),('gaia',{}),('plus_rvs',dict(rvs=True))]:
        m=Joint(**kw)
        for h in ['','B','A','AB']:
            p=np.array(BEFORE[h or 'none'])
            v=m.fit(p,h)
            r=m.summary(v,h,tag)
            print(tag,h,round(2*v.cost,2),[round(r[k],3) for k in ['imaging','harps','along_scan','rvs','constraints','plx_mas','B_total_mj','c_total_mj']],v.nfev,v.success,flush=True)
