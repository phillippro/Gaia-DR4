"""Independent direct tests against the supplied transit data.

Subtract the example at the actual CCD time and position BEFORE the first
five-parameter fit. Visit times are the reference for the main envelope.
"""
from envelope import *
import sys,os
UP=Path(os.environ.get('TAU_STUDY',R.parent/'independent_validation')).resolve()
sys.path.insert(0,str(UP))
import study as st
from data import Epochs
from positive import held

def angles(row):
    # Expanding the east+i*north sky displacement splits it into two rotations.
    # sin(Omega)+i*cos(Omega) prefactor multiplies cos(u)-i*cos(i)*sin(u).
    node=(90-np.rad2deg(.5*(row.phase+row.opposite)))%360
    u=(np.rad2deg(.5*row.sense*(row.phase-row.opposite)))%360
    incl=np.rad2deg(np.arccos(np.clip(-row.sense*(1-2*row.h/row.alpha),-1,1)))
    return incl,node,u
def al(t,axes,row):
    i,o,u=np.deg2rad(angles(row))
    a=u+2*np.pi*Y*t/row.day_example
    x=row.alpha*np.cos(a)
    y=row.alpha*np.sin(a)*np.cos(i)
    east=x*np.sin(o)+y*np.cos(o)
    north=x*np.cos(o)-y*np.sin(o)
    return axes[...,0]*east+axes[...,1]*north

def uniform_bound(obs,d,variant):
    # The difference in fitted CCD coefficients multiplies X at visit level
    # and therefore cancels. Bound the remaining within-visit departures.
    m=obs.mask
    L=operator(d,variant)
    x=obs.x
    delta=x-obs.h[:,None,:]
    rho=np.linalg.norm(x[...,:2],axis=-1)
    pos=np.linalg.norm(delta[...,:2],axis=-1)
    phase=np.linalg.norm(obs.h[:,:2],axis=1)[:,None]*(2*np.pi*Y/GRID[0])*abs(obs.time[:,None]-obs.t)
    individual=np.zeros(len(obs.time))
    for g in np.unique(obs.groups):
        off=obs.groups==g
        keep=m&(~off)[:,None]
        # ||row @ pinv(X)||_2 via the thin QR factor, to avoid a large product.
        q,r=np.linalg.qr(x[keep],mode='reduced')
        factor=np.linalg.norm(delta@np.linalg.inv(r),axis=-1)*np.linalg.norm(rho[keep])
        j=np.max(np.where(m,pos+phase+factor,0.),axis=1)
        individual[off]=abs(L[off])@j
    return rms(individual),individual.max()

def pixel_refit(obs,X,w,bias,key):
    after=np.zeros(len(obs.time))
    old=obs.y
    try:
        obs.y=old-w/1000.
        for g in np.unique(obs.groups):
            keep=obs.groups!=g
            y=1000.*obs.reduce(keep)[-1][key]-bias
            a=np.linalg.lstsq(X[keep],y[keep],rcond=None)[0]
            after[~keep]=y[~keep]-X[~keep]@a
    finally:obs.y=old
    return after
def main():
    d,c=get()
    s=st.tau_star()
    obs=Epochs(UP/'mirror/esa_tau.csv')
    check(obs.time,d.year_offset)
    check(obs.h,s.X)
    assert obs.mask.sum()==522
    uniform={k:uniform_bound(obs,d,k) for k in c.nuisance.unique()}
    out=[];ex=[];summary=[]
    b=read('bounds')
    for row in b.itertuples():
        info=c[c.tag==row.tag].iloc[0]
        X=design(d,info.nuisance)
        y=d[row.tag+'_y'].to_numpy()
        m=['median','weighted'].index(info.method)
        v=al(obs.time,obs.h,row)
        check(v,template(wave(d,row.day_example)[0],row,row.alpha))
        i,o,u=angles(row)
        K=row.alpha*np.sin(np.deg2rad(i))/(KFACTOR*row.day_example)
        check(K,row.K_example)
        assert K<=row.K_limit+1.e-7
        e=held(s,m,y-v,X)
        check(rms(e),row.upper)
        check(e,d[row.tag+'_held'].to_numpy()-operator(d,info.nuisance)@v)
        ex.append(dict(tag=row.tag,alpha=row.alpha,K_limit=row.K_limit,half_width=row.half_width,
                    period=row.day_example,i_deg=i,node_deg=o,u_deg=u,K=K,rms=rms(e),max_difference=abs(rms(e)-row.upper)))
        if row.half_width==11.6 and row.K_limit==5:
            rate,worst=uniform[info.nuisance]
            w=al(obs.t,obs.x,row)
            actual=pixel_refit(obs,X,w,s.y[:,m]-y,info.method)
            diff=abs(actual-e)
            assert diff.max()<=row.alpha*worst+1.e-5 and rms(diff)<=row.alpha*rate+1.e-5
            out.append(dict(tag=row.tag,alpha=row.alpha,K_limit=row.K_limit,actual=rms(actual),
                   example_visit=rms(e),observed_difference=rms(diff),worst_change=row.alpha*rate,
                   all_tracks_lower=row.lower-row.alpha*rate,reference=row.reference,
                   excess_lower=row.lower-row.alpha*rate-row.reference))
    for tag,(rate,point) in uniform.items():
        summary.append(dict(nuisance=tag,rms_per_uas=rate,max_per_uas=point,
                         T_min_days=GRID[0],nccd=int(obs.mask.sum()),nvisit=len(obs.time)))
    save('ccd_bound',summary)
    save('ccd_examples',out)
    save('witnesses',ex)
    print(len(ex),'complete direct group re-fits. Largest score difference',max(x['max_difference'] for x in ex))
    print(pd.DataFrame(out).query('tag in @TAGS').round(6).to_string(index=False))
    print(summary)
if __name__=='__main__':main()

