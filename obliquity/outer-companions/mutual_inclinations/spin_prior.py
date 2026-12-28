"""Fit a working spin prior on the other obliquity hosts.
This describes the observed comparison set and is not an occurrence estimate.
"""
from common import *
from geometry import normal_nodes,gl
from scipy.special import logsumexp,ndtri
import json
def train():
    gaia=by(E/'gaia_hosts.csv');sel=by(E/'selection.csv');incl=by(RAW/'transit.csv','pl_name')
    omit={r['host'] for r in build_joint()+build_gaia()}
    out=[]
    for h,r in gaia.items():
        if not int(sel[h]['use']) or h in omit:continue
        t=incl.get(r['planet'])
        if t is None or not t['pl_orbincl'] or t['pl_orbincllim'] not in ('0',''):continue
        assert h==t['hostname']
        out.append(dict(host=h,inner=r['planet'],in_i=float(t['pl_orbincl']),lambda_deg=float(r['lambda_deg']),
                        lambda_err=float(r['err_deg'])))
    return out
def spin_ratio(c,k):
    # Ratio to an isotropic pole in solid angle.
    return (2*k/(-np.expm1(-2*k)))*np.exp(k*(c-1))
def fit(rs,npol=48,nlam=56):
    # Integrate the aligned pole component within 9 widths of the inner i
    # and 12 widths of lambda=0, down to angle errors much smaller than a degree.
    x,w=gl(npol)
    i=np.deg2rad(col(rs,'in_i'))
    assert np.min(np.sin(i))>.93
    u,wu=gl(nlam)
    obs=col(rs,'lambda_deg')
    sd=col(rs,'lambda_err')/ndtri(.84)
    k_grid=np.geomspace(.8,12.,80)
    f_grid=np.linspace(.01,.99,99)
    loglike=[]
    for width in k_grid:
        low=np.maximum(0,i-9*np.deg2rad(width));high=np.minimum(np.pi,i+9*np.deg2rad(width))
        th=(low+high)[:,None]*.5+(high-low)[:,None]*.5*x
        # isotropic spin axis measure sin(theta) dtheta / 2
        wt=w*np.sin(th)*(high-low)[:,None]*.25
        small=np.cos(i)[:,None]*np.cos(th);big=np.sin(i)[:,None]*np.sin(th)
        l=np.zeros(len(rs))
        for shift in (0,-360,360):
            ll=np.maximum(-9,(-12*width+shift-obs)/sd)
            hh=np.minimum(9,(12*width+shift-obs)/sd)
            ok=hh>ll
            if not np.any(ok):continue
            off=(ll[ok]+hh[ok])[:,None]*.5+(hh[ok]-ll[ok])[:,None]*.5*u
            r=np.cos(np.deg2rad(obs[ok,None]+off*sd[ok,None]))
            wr=wu*(hh[ok]-ll[ok])[:,None]*.5*np.exp(-.5*off**2)/np.sqrt(2*np.pi)
            c=small[ok,:,None]+big[ok,:,None]*r[:,None,:]
            l[ok]+=np.einsum('hij,hi,hj->h',spin_ratio(c,np.deg2rad(width)**-2),wt[ok],wr)
        loglike.append(np.log(1+(l[:,None]-1)*f_grid).sum(axis=0))
    loglike=np.array(loglike)
    ii,jj=np.unravel_index(np.argmax(loglike),loglike.shape)
    assert 0<ii<len(k_grid)-1 and 0<jj<len(f_grid)-1
    w=np.exp(loglike-logsumexp(loglike))
    def interval(vals,prob):
        return np.interp([.16,.5,.84],np.cumsum(prob)-.5*prob,vals).tolist()
    return dict(n=len(rs),f_ML=f_grid[jj],sigma_ML_deg=k_grid[ii],f_16_50_84=interval(f_grid,w.sum(axis=0)),
                sigma_deg_16_50_84=interval(k_grid,w.sum(axis=1)))
if __name__=='__main__':
    a=train();write('spin_training.csv',a)
    out=fit(a)
    print(out,flush=True)
    check=fit(a,npol=74,nlam=88)
    print(check,flush=True)
    assert abs(out['f_ML']-check['f_ML'])<.05 and abs(out['sigma_ML_deg']/check['sigma_ML_deg']-1)<.1
    (R/'spin_calibration.json').write_text(json.dumps(dict(working=out,check=check),indent=2)+'\n')
