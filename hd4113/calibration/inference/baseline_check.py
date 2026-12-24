"""Map the fitted constant ephemeris into osculating elements before testing 3-body errors.
This local projection is not a replacement for a fit of dynamical trajectories.
"""
import json,csv
import numpy as np
from predictions import make,read,OUTPUT,WORK,orbit,JD,q,take
from orbits import check_conversion,barycentric
from secular import subset,SPEED,GM
from baseline import trajectory
from sensitivity import unthinned
from report import reconstruct
from setup_fit import fitted

def measure(d,rows,extra,keys=None):
    day=np.r_[rows[:,0],extra]
    td,order=np.unique(day,return_inverse=True)
    fixed=barycentric(d,td)[0][order]
    rv=np.flatnonzero(rows[:,1]==0)
    g=np.flatnonzero(rows[:,1]==1)
    h=np.flatnonzero(rows[:,1]==2)
    img=np.flatnonzero(rows[:,1]==3)
    era=rows[rv,4].astype(int)
    sigma2=rows[rv,3]**2+np.array([d['J_'+x][0] for x in (keys or ['C98','C07','MIKE','Keck1','Keck2','PFS1','PFS2'])])[era]**2
    # Linearized, velocity-only adjustment of the osculating phase and period.
    # The semimajor axis and velocity amplitude change at fixed masses.
    def adjust(v):
        dp,dt=v
        z=d.copy()
        z['P_b']=d['P_b']+dp;z['Tp_b']=d['Tp_b']+dt
        z['a_b']=d['a_b']*(z['P_b']/d['P_b'])**(2/3)
        z['K_b']=d['K_b']*(z['P_b']/d['P_b'])**(-1/3)
        return z
    def direct(v):
        return trajectory(adjust(v),td,JD)[order]-fixed
    v0=np.zeros(2)
    D=np.column_stack([(orbit(adjust(dx),'b',day[rv])[1]-orbit(adjust(-dx),'b',day[rv])[1])[0]/(2.e-5) for dx in np.eye(2)*1.e-5])
    W=np.linalg.pinv(D/np.sqrt(sigma2)[:,None])/np.sqrt(sigma2)[None,:]
    x=direct(v0)
    rms=lambda z:float(np.mean(z*z)**.5)
    before=x[rv,0,5]*SPEED
    v=v0-W@before
    y=direct(v)
    v-=W@(y[rv,0,5]*SPEED)
    delta=direct(v)
    after=delta[rv,0,5]*SPEED
    rel=(delta[img,2,:2]-delta[img,0,:2])*d['parallax'][0]
    los=np.sum(rows[:,5:7]*delta[:len(rows),0][:,[1,0]],axis=1)*d['parallax'][0]
    # Time of next local minimum separation via the zero in r dot v.
    t=d['Tp_b'][0]+20*d['P_b'][0];time=t
    for _ in range(4):
        state=trajectory(adjust(v),np.array([time]),JD)[0]
        z=state[1]-state[0]
        mu=GM*(d['star'][0]+d['m_b'][0]/1047.5655146604772)
        step=(z[:3]@z[3:])/(z[3:]@z[3:]-mu/np.linalg.norm(z[:3]))
        time-=step*365.25
        if abs(step)<1.e-9:break
    assert abs(step)<1.e-7 and np.linalg.norm(z[:3])<.25
    return dict(before_rv_rms_mps=rms(before),before_rv_max_mps=max(abs(before)),rv_rms_mps=rms(after),
       rv_max_mps=max(abs(after)),rv_noise_dist2=float(np.sum(after**2/sigma2)),dp_day=v[0],dt_day=v[1],
       gaia_max_uas=max(np.abs(los[g]))*1000,hip_max_uas=max(np.abs(los[h]))*1000,
       image_max_uas=max(np.linalg.norm(rel,axis=1))*1000,sep2027_rv_max_mps=max(abs(delta[len(rows):,0,5]*SPEED)),
       time_2027_shift_hours=24*(time-t))
def run(n=240,case='joint'):
    model=fitted(case)
    p,lp=unthinned(case,20)
    nstep=p.shape[1]
    ix=subset(dict(chain=np.repeat(np.arange(24),nstep),star=p[:,:,14].ravel()),n,seed=787)
    d=take(read(case),ix)
    np.testing.assert_allclose(d['P_b'],p.reshape(-1,p.shape[-1])[ix,0])
    convert=check_conversion(d)
    t=np.array([float(r['BJD_TDB']) for r in csv.DictReader((OUTPUT/'visibility.csv').open()) if r['site']=='LCO'])
    vals=[]
    for i in range(n):
        vals.append(measure(take(d,i),model.rows,t,model.meta.get('rv_keys')))
        if (i+1)%48==0:print('trajectories',i+1,flush=True)
    summary={k:q([r[k] for r in vals]) for k in vals[0]}
    result=dict(case=case,n=n,quantiles=[.025,.16,.50,.84,.975],summary=summary,checks=convert,
          wide_companion_approx_mas=.5*GM*.55/2000**2*26.25**2*23.84,idx=ix.tolist())
    (OUTPUT/(case+'_direct.json')).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(summary,flush=True)
if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser()
    cli.add_argument('--case',default='joint');cli.add_argument('--n',type=int,default=240)
    run(**vars(cli.parse_args()))
