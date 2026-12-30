"""Conditional Kepler fits of GRAVITY relative positions and HARPS velocities for HD 206893."""
from pathlib import Path
from math import pi
import numpy as np
from numpy import sin, cos, sqrt, arctan2
from scipy.optimize import least_squares
ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT/'input', ROOT/'output'
AU = 149597870700.
YR = 365.25
MJ = 1047.35
REF = 59500.
P0 = 0.76*YR
PLX = 24.5275
DEG = pi/180

def table(filename):
    return np.genfromtxt(DATA/filename, delimiter=',',names=True,dtype=None,encoding='utf8')

def nightly():
    s=table('harps.csv')
    assert len(set(s['exposure']))==len(s)==155
    result=[]
    for night in np.unique(s['rjd'].astype(int)):
        a=s[s['rjd'].astype(int)==night]
        w=a['err_mps']**-2
        result.append([np.average(a['rjd'],weights=w)-.5,np.average(a['rv_mps'],weights=w),
                       w.sum()**-.5,len(a),np.std(a['rv_mps'])])
    return np.array(result)

def imaging(mode='drop'):
    g=table('gravity.csv')
    a=table('reductions.csv')
    bad=g['mjd']==59454.125
    if mode=='drop':
        return g[~bad]
    if mode=='table1':return g
    for j,row in enumerate(g):
        if mode.startswith('first') and not bad[j]:continue
        order=int(mode[-1])
        alt=a[(a['mjd']==row['mjd']) & (a['order']==order)]
        assert len(alt)==1
        for col in ['east','north','err_e','err_n','rho']:
            g[col][j]=alt[col][0]
    return g

def kepler(t,p,total):
    # Input [a,e,i,w,node,M] in au/radians and total mass in solar units.
    a,e,i,w,O,M=p
    n=2*pi/YR*sqrt(total/a**3)
    m=M+n*(t-REF)
    E=m+e*sin(m)
    for _ in range(6):
        E-=(E-e*sin(E)-m)/(1-e*cos(E))
    X=a*(cos(E)-e)
    Y=a*sqrt(1-e*e)*sin(E)
    along=cos(w)*X-sin(w)*Y
    cross=sin(w)*X+cos(w)*Y
    east=sin(O)*along+cos(O)*cos(i)*cross
    north=cos(O)*along-sin(O)*cos(i)*cross
    vz=a*n*AU/86400*sin(i)*(-sin(w)*sin(E)+cos(w)*sqrt(1-e*e)*cos(E))/(1-e*cos(E))
    return east,north,vz

def signal(t,par,period,plx):
    # Apparent perturbation in B-A. For A the physical reflex is minus this vector.
    alpha,i,O,phase=par
    x=2*pi/period*(t-REF)+phase
    u,v=alpha*cos(x),alpha*sin(x)*cos(i)
    return (sin(O)*u+cos(O)*v, cos(O)*u-sin(O)*v,
            2*pi*AU/86400/period*alpha/plx*sin(i)*cos(x))

def initial():
    def orbit(a,e,i,w,O,x,y,date,total):
        i,w,O=np.deg2rad([i,w,O])
        f=arctan2((x*cos(O)-y*sin(O))/cos(i),x*sin(O)+y*cos(O))-w
        E=arctan2(sqrt(1-e*e)*sin(f),e+cos(f))
        M=E-e*sin(E)-2*pi/YR*sqrt(total/a**3)*(date-REF)
        return [a,e,i,w,O,M]
    return np.array(orbit(10.75,.069,142,102,63.8,20,206,59453,1.34)+
                    orbit(3.74,.283,142.5,27,65.4,-69,-87,59504,1.32)+
                    [1.31,19.5,11.1,PLX,-12250.])

BASE_LO=[7.,0.,80*DEG,-20,-20,-20,2.3,0.,80*DEG,-20,-20,-20,.8,1.,1.,24.,-15000.]
BASE_HI=[17.,.65,pi,20,20,20,6.,.7,pi,20,20,20,1.8,75.,40.,25.,-9000.]

def legacy():
    from datetime import date
    g=np.empty(11,dtype=table('gravity.csv').dtype)
    for j,r in enumerate(table('legacy.csv')):
        t=(date.fromisoformat(r['date'])-date(1858,11,17)).days+0.5
        th=r['pa_deg']*DEG
        d=r['sep_mas']
        J=np.array([[sin(th),cos(th)],[cos(th),-sin(th)]])
        V=J@np.diag([r['err_sep']**2,(d*DEG*r['err_pa'])**2])@J.T
        ex,ey=np.sqrt(V.diagonal())
        g[j]=('B',t,d*sin(th),ex,d*cos(th),ey,V[0,1]/(ex*ey))
    return g

class Fit:
    def __init__(self,mode='drop',jitter=65.,floor=0.,corr=0.,omit=None,rv=True,dropyear=None,old=True,fixed=False):
        g=imaging(mode)
        if old:g=np.r_[g,legacy()]
        if omit is not None:g=g[g['mjd']!=omit]
        self.g=g
        s=nightly()
        if dropyear is not None:s=s[((s[:,0]-51544.5)/YR+2000).astype(int)!=dropyear]
        if not rv:s=s[:0]
        self.s=s
        self.b=(g['body']=='B')
        self.c=~self.b
        self.t=np.r_[g['mjd'],s[:,0]]
        self.n=n=len(g)
        self.xy=np.array([g['east'],g['north']]).T
        x,y=g['err_e'],g['err_n']
        v=g['rho']*x*y
        cov=np.array([[x*x+floor**2,v],[v,y*y+floor**2]]).transpose(2,0,1)
        self.W=np.linalg.inv(np.linalg.cholesky(cov))
        dt=s[:,0,None]-s[:,0]
        rv_cov=np.diag(s[:,2]**2+jitter**2)+corr**2*np.exp(-.5*(dt/10)**2)
        self.WR=np.linalg.inv(np.linalg.cholesky(rv_cov))
        self.rv=rv
        self.fixed=fixed or not rv
    def predict(self,p,hosts='',period=P0,t=None):
        # Jacobi coordinates. B surrounds the barycentre of A and c.
        if t is None:t=self.t
        ma,mb,mc,plx,gamma=p[12:17]
        mc,mb=mc/MJ,mb/MJ
        q=mc/(ma+mc)
        Q=mb/(ma+mc+mb)
        xb,yb,vb=kepler(t,p[:6],ma+mc+mb)
        xc,yc,vc=kepler(t,p[6:12],ma+mc)
        Bx,By=(xb+q*xc)*plx,(yb+q*yc)*plx
        Cx,Cy=xc*plx,yc*plx
        va=gamma-q*vc-Q*vb
        for k,h in enumerate(hosts):
            dx,dy,dv=signal(t,p[17+4*k:21+4*k],period,plx)
            Bx=Bx+dx
            By=By+dy
            if h=='A':
                Cx=Cx+dx
                Cy=Cy+dy
                va=va-dv
        return Bx,By,Cx,Cy,va
    def resid(self,p,hosts='',period=P0):
        bx,by,cx,cy,v=self.predict(p,hosts,period)
        n=self.n
        dx=np.where(self.b,bx[:n],cx[:n])-self.xy[:,0]
        dy=np.where(self.b,by[:n],cy[:n])-self.xy[:,1]
        r=np.empty(2*n+len(self.s)+2)
        r[:2*n:2]=self.W[:,0,0]*dx
        r[1:2*n:2]=self.W[:,1,0]*dx+self.W[:,1,1]*dy
        r[2*n:-2]=self.WR@(v[n:]-self.s[:,1])
        r[-2:]=[(p[12]-1.29)/.10,(p[15]-PLX)/.0354]
        return r
    def jac(self,p,hosts='',period=P0):
        # Batch all forward differences, using metres/s and mas in the same fit.
        steps=2e-8*np.maximum(np.abs(p),1)
        pp=(p+np.diag(steps)).T[:,:,None]
        pp=np.concatenate((p[:,None,None],pp),axis=1)
        bx,by,cx,cy,v=self.predict(pp,hosts,period)
        n=self.n
        dx=np.where(self.b,bx[:,:n],cx[:,:n])
        dy=np.where(self.b,by[:,:n],cy[:,:n])
        r=np.zeros((len(p)+1,2*n+len(self.s)+2))
        r[:,:2*n:2]=self.W[:,0,0]*dx
        r[:,1:2*n:2]=self.W[:,1,0]*dx+self.W[:,1,1]*dy
        r[:,2*n:-2]=v[:,n:]@self.WR.T
        r[:,-2]=pp[12,:,0]/.10
        r[:,-1]=pp[15,:,0]/.0354
        return ((r[1:]-r[:1])/steps[:,None]).T
    def fit(self,p,hosts='',period=P0,maxeval=350):
        lo,hi=BASE_LO+[-1.,-10.,-30.,-30.]*len(hosts),BASE_HI+[1.,10.,30.,30.]*len(hosts)
        if self.fixed:
            # Hold B-side mass fixed in both comparison fits. Remove unmeasured RV offset.
            p=np.array(p,dtype=float)
            p[13]=19.5
            if not self.rv:p[16]=-12250.
            mask=np.ones(len(p),dtype=bool)
            mask[13]=False
            if not self.rv:mask[16]=False
            def expand(x):
                q=p.copy()
                q[mask]=x
                return q
            r=least_squares(lambda x:self.resid(expand(x),hosts,period),np.clip(p,lo,hi)[mask],
                  jac=lambda x:self.jac(expand(x),hosts,period)[:,mask],
                  bounds=(np.array(lo)[mask],np.array(hi)[mask]),x_scale='jac',
                  max_nfev=maxeval,ftol=2e-9,xtol=2e-11)
            r.x=expand(r.x)
            return r
        return least_squares(self.resid,np.clip(p,lo,hi),jac=self.jac,args=(hosts,period),
                     bounds=(lo,hi),x_scale='jac',max_nfev=maxeval,ftol=2e-9,xtol=2e-11)
    def parts(self,res):
        a=(res.fun[:2*self.n]**2).reshape(-1,2)
        return np.round([a[self.b].sum(),a[self.c].sum(),np.sum(res.fun[2*self.n:-2]**2),
                  np.sum(res.fun[-2:]**2),2*res.cost],3)

if __name__=='__main__':
    m=Fit()
    a=initial()
    print('initial',a)
    for b in [0,1]:
        for c in [0,1]:
            p=a.copy()
            p[3:5]+=b*pi
            p[9:11]+=c*pi
            r=m.fit(p)
            print(b,c,m.parts(r),r.nfev,r.optimality,np.round(r.x,4),flush=True)
