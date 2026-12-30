"""Audit published short astrometric solutions without counting the scans twice.

The table coefficients are *diagnostic* transforms of the Gaia data. Recover
their signals from the original epochs; do not attach a second likelihood.
"""
from check import *
import hashlib
SELECT={'j1707':('A','inner_multiple','OrbitalAlternativeJerk',.080),
        '2m0219':('A','counterpart_nss_two_body_orbit','OrbitalAlternative',.11),
        'hd221356':('B','inner_orbits','OrbitalAlternative',.075)}
def copy_data():
    out=[]
    for k,(b,f,s,m) in SELECT.items():
        sid=SYSTEMS[k][b.lower()+'_id']
        a=P.parents[1]/'moons'/'observed'/(f+'.csv')
        r,=[r for r in read(a) if r['source_id']==sid and r['solution_type']==s]
        cols='period period_error eccentricity t_periastron inclination pos_ascending_node arg_periastron semi_major_axis semi_major_axis_error a_thiele_innes b_thiele_innes f_thiele_innes g_thiele_innes significance flags parallax parallax_error astrometric_jitter'.split()
        out.append(dict(key=k,body=b,sid=sid,source=f,sha256=hashlib.sha256(a.read_bytes()).hexdigest(),solution=s,**{c:r[c] for c in cols}))
    write(D/'nss.csv',out)
def ref(r,t):
    p,e,t0=qrow(r,'period','eccentricity','t_periastron')
    x,_=orbit(t,p,e,-t0/p)
    W=np.array([qrow(r,'b_thiele_innes','g_thiele_innes'),qrow(r,'a_thiele_innes','f_thiele_innes')])
    assert abs(np.linalg.svd(W,compute_uv=False)[0]-float(r['semi_major_axis']))<.0001
    return x,W
def minimum(period,axis,pi,M):
    # Dark secondary; nonzero flux may dilute the photocentre. q=m2/m1.
    from scipy.optimize import brentq
    value=(axis/pi)**3/(period/Y)**2
    z=brentq(lambda q:q**3/(M+q)**2-value,0.,10.)
    return value,z
def solve(A,y,weight):
    b=np.linalg.lstsq(A*weight[:,None],y*weight,rcond=None)[0]
    v=weight*(y-A@b)
    return b,v,v@v
def diagnostic(key,b,c,degree,method,angle=False):
    r=next(t for t in read(D/'nss.csv') if t['key']==key)
    raw=[t for t in read(D/(key+'.csv')) if t['body']==b and t['mode']==c]
    x=np.array([qrow(t,'t','u','v','y','pf','colour','scaled','formal') for t in raw])
    t,u,v,y,pf,col,s,f=x.T;yr=t/Y
    err=np.hypot(s,.2)
    if method=='nominal':err=np.hypot(f,.2)
    if method=='broad':err=np.hypot(s,.42)
    A=np.c_[u,v,yr*u,yr*v,pf,col]
    for d in range(2,degree+1):A=np.c_[A,yr**d*u,yr**d*v]
    if angle:
        a=np.arctan2(u,v);A=np.c_[A,np.sin(3*a),np.cos(3*a),np.sin(5*a),np.cos(5*a)]
    O,T0=ref(r,t);z=np.c_[u*O[:,0],u*O[:,1],v*O[:,0],v*O[:,1]]
    # Identical relative orbit on the other component would require opposite sign.
    signal=z@T0.ravel()*(1 if r['body']==b else -1)
    w=1./err
    beta,h0,q0=solve(A,y,w)
    fixed,res,qf=solve(A,y-signal,w)
    free,res2,q2=solve(np.c_[A,z],y,w)
    hh=np.c_[A,signal]
    bd,_,qp=solve(hh,y,w)
    e=np.sqrt(np.linalg.inv((hh*w[:,None]).T@(hh*w[:,None]))[-1,-1])
    # Predict each group without fitting that group's positions. This is conditional
    # on the published ephemeris and cannot serve as prospective confirmation.
    d1=[];d2=[]
    for i in np.unique(np.floor((t-t.min())/7)):
        m=np.floor((t-t.min())/7)==i;tot=[]
        for data in [A,np.c_[A,z]]:
            B=data[~m]*w[~m,None];F=data[m]*w[m,None]
            mu=np.linalg.lstsq(B,y[~m]*w[~m],rcond=None)[0]
            C=np.eye(sum(m))+F@np.linalg.inv(B.T@B)@F.T
            L=np.linalg.cholesky(C);delta=np.linalg.solve(L,y[m]*w[m]-F@mu)
            tot.append(-np.log(np.diag(L)).sum()-.5*(delta@delta))
        d1.append(tot[1]-tot[0])
    amp=np.linalg.svd(free[-4:].reshape(2,2),compute_uv=False)[0]
    M=SELECT[key][-1]
    dyn,dark=minimum(float(r['period']),float(r['semi_major_axis']),float(r['parallax']),M)
    return dict(key=key,body=b,catalog_body=r['body'],mode=c,degree=degree,noise=method,scan_angle=int(angle),
        n=len(t),dof_free=len(t)-len(free),period=r['period'],cat_alpha=r['semi_major_axis'],rms0=np.std(h0*err),rms1=np.std(res*err),
        chi0=q0,fix=q0-qf,gain=q0-q2,gain1=q0-qp,factor=bd[-1],factor_sigma=e,alpha=amp,pi=free[4],
        nbin=len(d1),loo=sum(d1),loo_best=max(d1),loo_worst=min(d1),
        mass_function_solar=dyn,min_dark_Mj=dark*J,adopt_primary_solar=M,
        max_fraction_10_mas=.10*float(r['parallax'])*(M/.90*(float(r['period'])/Y)**2)**(1./3))
if __name__=='__main__':
    if '--update' in sys.argv:copy_data()
    out=[]
    for k,(b,*_) in SELECT.items():
        for label in 'AB':
            l='standard'
            for m in ['standard','strict','all','agis','median']:
                for d in [1,2,3]:
                    for noise in ['scaled','nominal','broad'] if m=='standard' else ['scaled']:
                        for angle in ([False,True] if m=='standard' else [False]):
                            x=diagnostic(k,label,m,d,noise,angle)
                            if m=='standard' and d==2 and noise=='scaled' and not angle:print(k,label,*[round(float(x[a]),3) for a in ['fix','gain','factor','factor_sigma','alpha','pi','loo','min_dark_Mj']])
                            out.append(x)
    write(P/'catalogue_check.csv',out)
