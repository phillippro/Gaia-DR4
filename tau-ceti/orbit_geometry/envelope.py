"""Bound the best error of a common dark circular orbit subject to K <= ceiling.

This is an exploratory comparison of scores on the observed data. It is not an
estimate of the prediction error of a newly optimized orbit. All positions are
in microarcseconds, times in days and velocities in m/s except where labelled.
"""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parent
META=json.loads((R/'provenance.json').read_text())
PLX=META['parallax_mas']
AU=META['au_m']
PAR=['east','north','mu_e','mu_n','pf']
DAYS=385.2
GRID=np.arange(3736,3969)/10.
Y=365.25
KFACTOR=86400.*1e3*PLX/(2*np.pi*AU)
NPHI=2048
V0=np.arange(NPHI)*2*np.pi/NPHI
C0,S0=np.cos(V0),np.sin(V0)
TAGS=('median_visits','weighted_visits')
def read(k):
    return pd.read_csv(R/(k+'.tsv'),sep='\t',dtype={'source_id':str,'transit_id':str},float_precision='round_trip')
def save(k,a):
    pd.DataFrame(a).to_csv(R/(k+'.tsv'),sep='\t',index=False,float_format='%.15g')
def rms(x):
    return np.sqrt(np.mean(np.asarray(x)**2))
def check(a,b,tol=1.e-6):
    np.testing.assert_allclose(a,b,atol=tol,rtol=1.e-10)
def design(d,variant='base'):
    X=d[PAR].values
    if variant=='K35':X=np.c_[X,d[['harmonic'+str(k) for k in range(4)]].values]
    elif variant=='freeAL':X=np.c_[X,np.ones(len(d))]
    else:assert variant=='base'
    return X
def cross_operator(X,g):
    """(L v)_i = v_i - X_i X_train^+ v_train, with whole-group exclusion."""
    L=np.eye(len(g))
    for group in np.unique(g):
        keep=g!=group
        assert np.linalg.matrix_rank(X[keep])==X.shape[1]
        L[np.ix_(~keep,keep)]=-X[~keep]@np.linalg.pinv(X[keep])
    check(L@X,0.,1.e-10)
    return L
def operator(d,variant):
    return cross_operator(design(d,variant),d.group.to_numpy())
def wave(d,periods):
    phi=2*np.pi*(Y*d.year_offset.to_numpy())[None,:]/np.atleast_1d(periods)[:,None]
    xy=d[['east','north']].values
    return np.concatenate([z[:,:,None]*xy[None,:,:] for z in (np.cos(phi),np.sin(phi))],axis=-1)
def circle(A,s):
    """At epoch, east and north are cos(phi), sin(phi). s is the sense."""
    return np.stack([A[...,0]+s*A[...,3],A[...,1]-s*A[...,2]],axis=-1)
def projected(inc,node,phase):
    i,o,u=np.deg2rad([inc,node,phase])
    a,b=np.sin(o),np.cos(o)
    c,h=np.cos(u),np.sin(u)
    k=np.cos(i)
    return np.array([a*c+b*k*h,b*c-a*k*h,-a*h+b*k*c,-b*h-a*k*c])
def hcap(p,alpha,k):
    # A projected circle has singular values alpha and alpha-2h.
    s=np.minimum(1.,p*k*KFACTOR/alpha)
    return .5*alpha*s*s/(1.+np.sqrt(np.maximum(0.,1.-s*s)))
def get():
    for name,h in META['inputs'].items():
        assert hashlib.sha256((R/name).read_bytes()).hexdigest()==h,name
    assert hashlib.sha256((R/'Plan.md').read_bytes()).hexdigest()==(R/'Plan.sha256').read_text().split()[0]
    a=read('scans')
    c=read('calibrations')
    assert len(a)==59 and a.group.nunique()==30 and len(c)==16
    assert set(a.source_id)=={META['source_id']}
    return a,c

class Geometry:
    def __init__(self,d,variant,grid=GRID,custom=None):
        self.grid=grid
        self.L=L=operator(d,variant) if custom is None else custom
        self.N=len(d)
        self.norm=np.linalg.norm(L,ord=2)
        # Normalize every dot product to a mean over visits.
        A=L@wave(d,grid)/np.sqrt(self.N)
        self.D={s:circle(A,s) for s in (-1,1)}
        self.pad={}
        t=np.abs(d.year_offset.to_numpy()*Y)
        rho=np.linalg.norm(d[['east','north']].values,axis=1)
        pmin=grid[0]
        self.step=np.diff(grid).max() if len(grid)>1 else 0.
        speed=2*np.pi*t/pmin**2
        self.d0=self.norm*rms(rho)
        self.d1=self.norm*rms(rho*speed)
        self.d2=self.norm*rms(rho*(speed**2+2*speed/pmin))
        self.mats={}
        for s in (-1,1):
            D,F=self.D[s],self.D[-s]
            Dt=D.swapaxes(1,2)
            self.mats[s]=(Dt@D,F.swapaxes(1,2)@D)
    def period_allowance(self,r0,alpha):
        # Max error of linear interpolation of a squared RMS. Bound for the
        # second P derivative holds with phase, h and both angles held fixed.
        second=2*((alpha*self.d1)**2+(r0+alpha*self.d0)*alpha*self.d2)
        return self.step**2/8*second
def evaluate(g,r,alpha,ks):
    """Bracket the true optimum. Lower bounds ignore only a nonnegative square.
    Upper bounds are feasible orbits, with no statistical interpretation."""
    p=g.grid
    ix=np.arange(len(p))
    r=r/np.sqrt(len(r))
    r2=r@r
    period_error=g.period_allowance(np.sqrt(r2),alpha)
    ans={k:[] for k in ks}
    for s in (-1,1):
        D,F=g.D[s],g.D[-s]
        C,U=g.mats[s] # U=F^T D
        b=D.swapaxes(1,2)@r
        a=F.swapaxes(1,2)@r
        # Q0 = ||r-alpha Dv||^2. v=(cos phi,sin phi).
        m=C[:,0,0,None]*C0**2+C[:,1,1,None]*S0**2+2*C[:,0,1,None]*(S0*C0)
        lin=b[:,0,None]*C0+b[:,1,None]*S0
        q0=r2-2*alpha*lin+alpha**2*m
        w0=a[:,0,None]-alpha*(U[:,0,0,None]*C0+U[:,0,1,None]*S0)
        w1=a[:,1,None]-alpha*(U[:,1,0,None]*C0+U[:,1,1,None]*S0)
        # z=r-alpha*Dv. Minimizing the linear part over the opposite unit
        # circle replaces z^T F w by ||F^T z||. Quadratic part >= 0.
        inner=lin-alpha*m-np.hypot(w0,w1)
        neg=2*np.minimum(inner,0.)
        diff=np.hypot(C[:,0,0]-C[:,1,1],2*C[:,0,1])
        cross=np.linalg.norm(U,ord=2,axis=(1,2))
        bn=np.linalg.norm(b,axis=1)
        for k in ks:
            H=hcap(p,alpha,k)
            # The endpoint grid has to allow all h in either adjacent period cell.
            Hlo=hcap(np.minimum(p+g.step,p[-1]),alpha,k)
            q=q0+H[:,None]*neg
            j=q.argmin(1)
            phase_pad=(alpha**2*diff+alpha*(bn+Hlo*cross))*(np.pi/NPHI)**2
            qlo=(q0+Hlo[:,None]*neg).min(axis=1)-phase_pad-period_error
            qfixed=q[ix,j]-phase_pad
            # At one phase take the feasible opposite direction maximizing the
            # linear gain. Minimize the actual quadratic w.r.t. h on [0,H].
            w=np.column_stack([w0[ix,j],w1[ix,j]])
            lengths=np.linalg.norm(w,axis=1)
            w/=np.where(lengths>0,lengths,1.)[:,None]
            w[lengths==0]=[1.,0.]
            ang=V0[j]
            v=np.column_stack([C0[j],S0[j]])
            dv=(D@v[...,None])[...,0]
            fw=(F@w[...,None])[...,0]
            dx=dv-fw
            z=r-alpha*dv
            h=np.clip(-np.sum(z*dx,axis=1)/np.maximum(np.sum(dx*dx,axis=1),1.e-25),0.,H)
            check(np.sum(z*dx,axis=1),inner[ix,j],1.e-7)
            achieved=np.sum((z+h[:,None]*dx)**2,axis=1)
            assert np.all(qlo<=qfixed+1.e-6) and np.all(qfixed<=achieved+1.e-6)
            ans[k].append(dict(sense=np.full(len(p),s),low_sq=qlo,fixed_low_sq=qfixed,upper_sq=achieved,
                    phase=ang,opposite=np.arctan2(w[:,1],w[:,0]),h=h,phase_pad_sq=phase_pad,
                    period_pad_sq=np.full(len(p),period_error)))
    curves={}
    for k,(a,b) in ans.items():
        mask=a['upper_sq']<b['upper_sq']
        d={z:np.where(mask,a[z],b[z]) for z in a}
        for z in ['low_sq','fixed_low_sq']:d[z]=np.minimum(a[z],b[z])
        d['phase_pad_sq']=np.maximum(a['phase_pad_sq'],b['phase_pad_sq'])
        for z in ['low','fixed_low','upper']:d[z]=np.sqrt(np.maximum(0.,d.pop(z+'_sq')))
        d['days']=p
        d['K_example']=np.sqrt(np.maximum(0.,4*d['h']*(alpha-d['h'])))/(KFACTOR*p)
        assert np.all(d['K_example']<=k+1.e-6)
        curves[k]=pd.DataFrame(d)
    return curves


def template(A,row,alpha):
    v=np.array([np.cos(row.phase),np.sin(row.phase)])
    w=np.array([np.cos(row.opposite),np.sin(row.opposite)])
    return (alpha-row.h)*(circle(A,row.sense)@v)+row.h*(circle(A,-row.sense)@w)

def main():
    d,c=get()
    mats={k:Geometry(d,k) for k in c.nuisance.unique()}
    out=[];curves=[]
    w=wave(d,DAYS)[0]@projected(48,60,311)
    for info in c.itertuples():
        g=mats[info.nuisance]
        r=d[info.tag+'_held'].to_numpy()
        check(rms(r),info.no_orbit)
        check(rms(r-590*g.L@w),info.reported)
        for alpha in [590.,350.]:
            for k,df in evaluate(g,r,alpha,[0.,5.,10.]).items():
                tag=dict(tag=info.tag,alpha=alpha,K_limit=k)
                if info.tag in TAGS:curves.append(df.assign(**tag))
                for half in (0.,5.8,11.6):
                    dd=df[np.abs(df.days-DAYS)<half+1.e-8]
                    assert len(dd)==1+int(round(half*20))
                    ex=dd.loc[dd.upper.idxmin()]
                    low=dd.low.min() if half>0 else dd.fixed_low.min()
                    pred=template(wave(d,ex.days)[0],ex,alpha)
                    check(rms(r-g.L@pred),ex.upper)
                    assert low<=ex.upper+1.e-8
                    out.append(dict(**tag,half_width=half,reference=info.no_orbit,lower=low,upper=ex.upper,
                        lower_excess=low-info.no_orbit,upper_excess=ex.upper-info.no_orbit,
                        day_example=ex.days,K_example=ex.K_example,sense=int(ex.sense),h=ex.h,
                        phase=ex.phase,opposite=ex.opposite,period_pad_sq=ex.period_pad_sq,
                        phase_pad_sq=dd.phase_pad_sq.max()))
        print(info.tag,'finished',flush=True)
    y=pd.DataFrame(out)
    save('bounds',y)
    save('profiles',pd.concat(curves,ignore_index=True))
    print(y.query("tag in @TAGS and K_limit==5")[['tag','alpha','half_width','reference','lower','upper','day_example','K_example']].round(4).to_string(index=False))
if __name__=='__main__':main()

