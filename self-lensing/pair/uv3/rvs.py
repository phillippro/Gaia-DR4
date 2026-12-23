"""Re-stack Gaia RVS at the estimated primary velocity and look for anti-phase calcium lines.
All amplitudes refer to the assumed narrow Ca profile, not generic companion flux."""
import numpy as np,pandas as pd
from astropy.io import fits
from fetch import targets
C=299792.458
centers=np.array([850.035,854.444,866.452])
depth=np.array([.25,.50,.42])
wave=846+.025*np.arange(961)
def solve(tic):
    m=pd.read_csv('raw/nss_masses.csv').set_index('source_id').loc[targets[tic][0]]
    P={52869343:16.618989,63082902:10.2992}[tic]
    with fits.open(f'raw/{tic}_timespec.fits') as f:
        sp={int(row['transit_id']):{k:row[k] for k in ('flux','flux_error','normalisation_method','is_contaminated')} for row in f[1].data}
    with fits.open(f'raw/{tic}_rv.fits') as f:
        rv=f[1].data.copy()
    with fits.open(f'raw/{tic}_rvs.fits') as f:
        mean=f[1].data[0]
        archive=mean['flux'].astype(float)
        method=mean['combination_method']

    use=rv['rv_validity_flag']&np.isfinite(rv['radial_velocity'])&(rv['radial_velocity_error']>0)
    rv=rv[use]
    spec={k:np.array([sp[int(row['transit_id'])][k] for row in rv]) for k in next(iter(sp.values()))}
    sigma=np.nanmedian(spec['flux_error'],axis=1)
    use=(~spec['is_contaminated'])&(spec['normalisation_method']==3)&np.isfinite(sigma)&(sigma>0)
    spec,rv,sigma={k:v[use] for k,v in spec.items()},rv[use],sigma[use]
    # Velocity approximation for diagnostic only, no orbital parameter inference.
    theta=2*np.pi*rv['obs_time_rv']/P
    X=np.column_stack([np.ones(len(rv)),np.sin(theta),np.cos(theta),np.sin(2*theta),np.cos(2*theta)])
    w=1/np.hypot(rv['radial_velocity_error'],2)
    coef=np.linalg.lstsq(X*w[:,None],rv['radial_velocity']*w,rcond=None)[0]
    gamma=coef[0]
    v1=X@coef
    v2=gamma-(v1-gamma)*m.m1/m.m2
    def shift(data):
        return np.array([np.interp(wave*(1+v/C),wave,row,left=np.nan,right=np.nan) for row,v in zip(data,v1)])
    primary=shift(spec['flux'])
    valid=np.isfinite(primary)&(np.abs(primary-1)<2.)
    wt=valid/sigma[:,None]**2
    good=(wt>0).sum(axis=0)
    obs=np.nan_to_num(primary)
    def avg(matrix):
        return (wt*matrix).sum(axis=0)/np.maximum(wt.sum(axis=0),1e-12)
    coadd=avg(obs)
    coadd[good==0]=np.nan
    pd.DataFrame(dict(wavelength_nm=wave,archive=archive,restacked=coadd,n_valid=good)).to_csv(f'{tic}_rvs.csv',index=False)
    summary=[]
    for lam in centers:
        mask=np.abs(wave-lam)<.5
        core=np.abs(wave-lam)<.075
        summary.append(dict(tic=tic,n_transits=len(rv),archive_method=method,lambda_nm=lam,
            archive_ew_A=.25*np.nansum(1-archive[mask]),restacked_ew_A=.25*np.nansum(1-coadd[mask]),
            archive_core_flux=np.nanmean(archive[core]),restacked_core_flux=np.nanmean(coadd[core])))
    # Remove the primary spectrum as a free constant at each rest-frame wavelength.
    # For each trial line width estimate anti-phase amplitude and cluster jackknife error.
    out=[]
    for sig in [20,35,55]:
        u=(wave[None,:,None]/centers[None,None,:]-1)*C-v2[:,None,None]
        template=shift(-np.sum(depth*np.exp(-.5*(u/sig)**2),axis=-1))
        mask=(np.min(np.abs(wave[:,None]-centers),axis=1)<.72)&(good>len(rv)*.6)
        D=np.nan_to_num(template[:,mask])
        Y=obs[:,mask]
        W=wt[:,mask]
        def est(y,w):
            d=D-np.sum(w*D,axis=0)/np.maximum(np.sum(w,axis=0),1e-12)
            return (w*d*y).sum()/(w*d*d).sum()
        val=est(Y,W)
        delete=np.array([est(Y,W*(np.arange(len(rv))!=j)[:,None]) for j in range(len(rv))])
        err=delete.std()*np.sqrt(len(rv)-1)
        out.append(dict(tic=tic,n_transits=len(rv),sigma_kms=sig,amplitude=val,err_jackknife=err,
                        amplitude_over_error=val/err))
    return summary,out
if __name__=='__main__':
    results=[solve(t) for t in targets]
    for j,name in enumerate(['rvs_lines','rvs_secondary']):
        data=pd.DataFrame(sum([row[j] for row in results],[]))
        data.to_csv(name+'.csv',index=False)
        print(data.to_string(index=False))
