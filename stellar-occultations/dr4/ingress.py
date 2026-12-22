"""Contact timing for the gate 8 window. Use the direct Horizons trajectory,
not the 12 h spline, for the crossing. Errors are conditional on SBDB size
and a circular projected limb. Epoch is Gaia-local TCB."""
import numpy as np,pandas as pd
from astropy.time import Time
from pathlib import Path
from scipy.special import ndtr
def run():
    src=pd.read_csv('results/external.csv',dtype={'transit_id':str})
    c=pd.read_csv('results/contact.csv')
    c=c.loc[c.number_mp==10]
    e=src[src.star==int(c.star.iloc[0])].iloc[0]
    cover=c[c.af.isin([8,9])]
    assert len(cover)==2
    first=(cover.tdelta-cover.E/2).min()
    last=(cover.tdelta+cover.E/2).max()
    v=np.array([e.jpl_vx_mas_s,e.jpl_vy_mas_s])
    speed=np.linalg.norm(v)
    a=np.deg2rad(e.theta_east_to_north_deg)
    rot=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
    cov=rot@np.diag((np.array([e.axis_a_3sigma_mas,e.axis_b_3sigma_mas])/3)**2)@rot.T
    n=200000
    rng=np.random.default_rng(10)
    err=rng.normal(size=(2,n))
    rs=rng.standard_normal(n)
    rows=[]
    for dd in [0.,5.,15.]:
        dz=np.linalg.cholesky(cov+np.eye(2)*(dd**2+e.star_sigma_mas**2))@err
        b=e.b_signed_mas+np.array([v[1],-v[0]])@dz/speed
        tc=e.tca_offset_s-v@dz/speed**2
        rad=e.radius_mas_ext*(1+rs*float(e.diameter_err_km)/e.diameter_km)
        half=np.sqrt(np.maximum(rad**2-b**2,0))/speed
        start=tc-half
        print('floor / ingress / P(AF8, AF9 both covered)',dd,np.quantile(start,[.16,.5,.84]),np.mean((start<first)&(tc+half>last)))
        for j in c.itertuples():
            t=j.tdelta
            overlap=np.maximum(0,(np.minimum(tc+half,t+j.E/2)-np.maximum(start,t-j.E/2)))/j.E
            rows.append(dict(floor_mas=dd,af=j.af,p_any=np.mean(overlap>0),mean_fraction=np.mean(overlap)))
    pd.DataFrame(rows).to_csv('results/gated_overlap.csv',index=False)
    for r in src[src.nominal_chord_s>0].itertuples():
        dt=r.tca_offset_s+r.nominal_chord_s*np.array([-.5,0,.5])
        print(r.number_mp,r.star,Time(2455197.5,r.t0+dt/86400,format='jd',scale='tcb').utc.isot)
    x=c.flux.values
    err=c.flux_err.values
    print('median flux ratio, maximum drop ppm', np.median(x)/c.ref_flux.iloc[0],c.ref_flux.iloc[0]/np.median(x)*1e6)
    print('expected summed S/N',np.linalg.norm(c.nominal_snr.fillna(0)))
    print('mean and difference pre/post',x[:7].mean(),x[7:].mean(),x[7:].mean()/x[:7].mean()-1)
    print('aperture pre/post',c.window_rate.values[:7].mean(),c.window_rate.values[7:].mean())
if __name__=='__main__':run()
