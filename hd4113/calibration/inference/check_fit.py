"""Independent measurement prediction by numerical orbital integration and dense GLS."""
from setup_fit import *
from model import Model, GM, MASS_RATIO
from joint import Orbit, sky, mass
from scipy.integrate import solve_ivp
from scipy.linalg import solve_triangular

def predict(model,p):
    rows=model.rows
    typ=rows[:,1]
    rv=typ==0;gaia=typ==1;hip=typ==2;im=typ==3
    t=rows[:,0]
    b=Orbit(p[0],p[1]+2451145,p[2],np.rad2deg(p[3]),p[4])
    inc=np.rad2deg(np.arccos(p[5]))
    mb=mass(b,inc,p[14]);mc=p[13]/MASS_RATIO; mt=p[14]+mb+mc
    phase=b.coordinates(t)
    inner=sky(phase*b.scale(1.),inc,np.rad2deg(p[6]))
    z0=p[7]*np.exp(1j*p[8]);zd=(p[10]+1j*p[11])*np.exp(1j*p[8])
    state=[z0.real,z0.imag,p[9],zd.real,zd.imag,p[12]]
    def rhs(_,r):
        return np.r_[r[3:],-GM*mt*r[:3]/np.linalg.norm(r[:3])**3]
    years=(t-model.state_jd)/365.25
    result=np.zeros((6,len(years)))
    for test in (years<0,years>=0):
        if not test.any():continue
        end=years[test][np.argmax(abs(years[test]))]
        if end==0:result[:,test]=np.array(state)[:,None];continue
        sol=solve_ivp(rhs,(0,end),state,method='DOP853',dense_output=True,rtol=1.2e-13,atol=1.e-14)
        assert sol.success
        result[:,test]=sol.sol(years[test])
    outer=result[0]+1j*result[1]
    delta=inner-mc/mt*outer
    if model.gaia_reflex!=1.:delta[gaia]+=(model.gaia_reflex-1.)*inner[gaia]
    y=rows[:,2].copy()
    y[rv]-=b.rv(t[rv])-mc/mt*result[5,rv]*4740.470463533348
    X=rows[:,5:].copy()
    proj=gaia|hip
    X[proj,4]+=X[proj,0]*delta[proj].imag+X[proj,1]*delta[proj].real
    pos=(outer-inner)[im]
    X[im,4]=X[im,0]*pos.imag+X[im,1]*pos.real;X[im,:2]=0.
    groups=rows[rv,4].astype(int)
    err=np.hypot(rows[rv,3],p[15+groups])
    B=np.eye(model.nr)[groups]/err[:,None]
    vel=y[rv]/err
    offset=np.linalg.lstsq(B,vel,rcond=None)[0]
    rvchi=np.sum((vel-B@offset)**2)
    det=np.linalg.slogdet(B.T@B)[1]+2*np.log(err).sum()
    cov=np.diag(rows[:,3]**2)
    cov[hip,hip]+=p[15+model.nr]**2
    g=rows[gaia,4]
    if model.fit_ccd:cov[gaia,gaia]+=(.001*p[17+model.nr])**2
    floor=p[16+model.nr]*.001 if model.fixed_gaia_mas is None else model.fixed_gaia_mas
    if model.shared:cov[np.ix_(gaia,gaia)]+=(g==g[:,None])*floor**2
    else:cov[gaia,gaia]+=floor**2
    if model.image_covariance is not None:cov[np.ix_(im,im)]=model.image_covariance
    L=np.linalg.cholesky(cov[~rv][:,~rv])
    A=solve_triangular(L,X[~rv],lower=True)
    z=solve_triangular(L,y[~rv],lower=True)
    pri=np.r_[model.colour_sigma,model.sd]
    A=np.vstack([A,np.c_[np.zeros((6,5)),np.diag(1/pri)]])
    z=np.r_[z,np.zeros(6)]
    beta=np.linalg.lstsq(A,z,rcond=1.e-15)[0]
    chi=np.sum((z-A@beta)**2)
    det+=np.linalg.slogdet(A.T@A)[1]+2*np.log(np.diag(L)).sum()
    return np.array([rvchi,chi,det]),offset,beta,np.linalg.inv(A.T@A)
def main():
    with np.load(WORK/'dynamics/nosp/production0.npz') as f:states=f['p'][[0,13,95,100],[2,3,1,4]]
    report={}
    for case in ['main','thin','period','fixed60','nohip','nogravity','independent','joint','joint_period','joint_nightly']:
        m=make(case); outcomes=[]
        for j,p in enumerate(states[:4 if case in ('main','joint') else 1]):
            if m.fit_ccd:p=np.r_[p, [0.,40.,82.,130.][j] if case=='joint' else 80.]
            stat,offset,beta,cov=predict(m,p)
            v,aux=m(p,True);r=aux[0]
            L=r[35:156].reshape(11,11)
            solved=np.linalg.solve(L.T,r[24:35])
            delta=stat-r[6:9]
            print(case,'stats',delta,'linear',max(abs(solved-beta)),flush=True)
            np.testing.assert_allclose(stat,r[6:9],atol=8.e-5,rtol=1.e-9)
            np.testing.assert_allclose(solved,beta,atol=1.e-5,rtol=1.e-8)
            np.testing.assert_allclose(offset,r[10:17],atol=1.e-5)
            np.testing.assert_allclose(np.linalg.inv(L@L.T),cov,atol=1.e-7,rtol=1.e-7)
            outcomes.append(dict(stats_err=delta.tolist(),max_linear_diff=float(max(abs(solved-beta)))))
        report[case]=outcomes
    # Regression for the original likelihood and argument checks.
    x=arrays('global')
    before=Model(x,state_jd=JD)(states)
    after=Model(x,state_jd=JD,library=LIB)(states)
    np.testing.assert_allclose(before,after,rtol=0,atol=1.e-8)
    report['legacy_difference']=float(max(abs(before-after)))
    (OUTPUT/'gls_validation.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
