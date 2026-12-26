"""What eccentricity traces the *direction* of the Sun?

Check the explanation of Holl et al. (2023), A&A 674 A25, p. 19.
The numerical targets are constants. The observed AL data play no role.
"""
from paths import *
from kepler import pal,Esolve
from scipy.optimize import minimize_scalar,least_squares
import erfa

ET=0.0167
TAU=2*np.pi
def planar():
    M=TAU*np.arange(8192)/8192.
    def orbit(e):
        E=Esolve(M,e)
        return np.cos(E)-e+1j*np.sqrt(1.-e*e)*np.sin(E)
    rows=[]
    for k in range(6):
        e=ET/2**k
        s=orbit(e)
        s=s/np.abs(s)
        def distance(j):
            d=orbit(j*e)-s
            return np.mean(np.abs(d-d.mean())**2)**.5
        rows.append(dict(e=e,circular=distance(0),earth=distance(1),twice=distance(2)))
    a=save('plane_harmonics',rows,16)
    for name,power in [('circular',1),('earth',1),('twice',2)]:
        slope=np.polyfit(np.log(a.e),np.log(a[name]),1)[0]
        print(name,slope)
        assert abs(slope-power)<.005
def peri():
    def hel(t):
        return erfa.epv00(EPOCH,t)[0]['p']
    z=minimize_scalar(lambda d:np.linalg.norm(hel(d)),bounds=(-190.,-161.),method='bounded',options={'xatol':1.e-6})
    assert z.success and -187<z.x<-167
    ecl=erfa.ecm06(2451545.,0.)
    s=-hel(z.x);a=np.arctan2(ecl[1]@s,ecl[0]@s)
    cs=np.cos(a);sn=np.sin(a)
    return z.x,np.array([[cs,sn],[-sn,cs]])@ecl[:2]
def projection(ra,dec,S):
    a,d=np.deg2rad([ra,dec])
    u=np.array([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
    east=np.array([-np.sin(a),np.cos(a),0.])
    H=np.stack([east,np.cross(u,east)])
    return np.sqrt(2)*(np.cross(u,S)@H.T).ravel()

def fit(sid,d,field,t0,expected):
    t=d.year_offset.to_numpy()*Y
    X=d[['east','north','mu_e','mu_n','pf']].to_numpy()
    if len(t)<15 or np.linalg.matrix_rank(X)!=5:return
    Q=np.linalg.qr(X)[0]
    def project(y):return y-Q@(Q.T@y)
    u=project(-np.ones(len(X)));s=np.linalg.norm(u)
    if s<1.e-9:return
    y=u/s
    def matrix(e,epoch):
        return project(pal(t,X,Y,e,epoch))/s
    row=dict(source_id=sid,field=field,n=len(X),peri_jd=t0+EPOCH)
    def loss(A):return y-A@np.linalg.lstsq(A,y,rcond=None)[0]
    for k,e,dt in [('circular',0.,0.),('earth',ET,0.),('twice',2*ET,0.),('opposite',2*ET,Y*.5)]:
        A=matrix(e,t0+dt)
        if np.linalg.matrix_rank(A)!=4:return
        b=expected if dt==0 else -expected
        row[k]=np.linalg.norm(loss(A))**2
        row[k+'_fixed']=np.linalg.norm(y-A@b)**2
        row[k+'_cond']=np.linalg.cond(A)
    # Local variable projection in e*(cos(delta),sin(delta)).
    # No local fit is needed for the specified-epoch comparison.
    def theta(v):return np.linalg.norm(v),Y/TAU*np.arctan2(v[1],v[0])
    def residual(v):
        e,phase=theta(v)
        return loss(matrix(e,t0+phase))
    sol=least_squares(residual,[2*ET,0.],bounds=(-.07,.07),
                      ftol=3.e-10,xtol=3.e-10,gtol=1.e-10,max_nfev=55)
    e,phase=theta(sol.x)
    row.update(free=2*sol.cost,success=bool(sol.success),e=e,phase_days=phase,max_component=max(abs(sol.x)))
    return row

def main():
    planar()
    t0,S=peri()
    print('Terrestrial perihelion JD',EPOCH+t0)
    stars=inp('bright6').set_index('source_id')
    scans=out('scans')[['source_id','fov','year_offset','east','north','mu_e','mu_n','pf']]
    rows=[]
    for sid,d in scans.groupby('source_id'):
        star=stars.loc[sid]
        expected=projection(star.ra,star.dec,S)
        for f,b in [(0,d),(1,d[d.fov==1]),(2,d[d.fov==2])]:
            result=fit(sid,b,f,t0,expected)
            if result is not None:rows.append(result)
    v=save('annual_harmonics',rows,16)
    assert (v.field==0).sum()==226
    for k,g in v.groupby('field'):
        print('field',k,len(g),'converged',g.success.sum(),'boundary',(g.max_component>.0699).sum(),
              'improved',(g.twice<g.circular).sum(),'fixed improved',(g.twice_fixed<g.circular_fixed).sum())
        print(g[['circular','earth','twice','opposite','circular_fixed','earth_fixed','twice_fixed','opposite_fixed','free','e','phase_days']].quantile([0,.05,.5,.95,1]).T.to_string(float_format=lambda x:'%.6g'%x))
if __name__=='__main__':main()
