"""Crossing, timing overlap and dilution for measured diameters and H scenarios.
The approximate ranking model uses a conservative isotropic propagation of
stellar errors. Use the separate edge1527 calculation for that star's full
covariance. Motion is linear, star is pointlike and the limb is circular.
"""
from pathlib import Path
import numpy as np, pandas as pd

def run(root=Path('results'),draws=50000):
    e=pd.read_csv(root/'external.csv',dtype={'transit_id':str})
    ub=pd.read_csv(root/'bounds.csv')
    joint=pd.read_csv(root/'joint_ccd.csv')
    rows=[]
    for r in e.itertuples():
        if not np.isfinite(r.b_signed_mas):continue
        scenarios=[]
        if np.isfinite(r.diameter_km):
            scenarios=[('SBDB',r.radius_mas_ext,r.diameter_err_km/r.diameter_km)]
        else:
            scenarios=[(f'p={i.albedo:g}',i.R_scenario_mas,0.) for i in ub[ub.star==r.star].itertuples()]
        c=joint[(joint.star==r.star)&(joint.gate.isin([0,8]))&joint.time_s.notna()].copy()
        c['E']=c.gate.map({0:4494*.0009828,8:256*.0009828})
        v=np.array([r.jpl_vx_mas_s,r.jpl_vy_mas_s])
        speed=np.linalg.norm(v)
        a=np.deg2rad(r.theta_east_to_north_deg)
        R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
        cov=R@np.diag((np.array([r.axis_a_3sigma_mas,r.axis_b_3sigma_mas])/3)**2)@R.T
        rng=np.random.default_rng(int(r.star))
        z=rng.normal(size=(2,draws))
        rad=rng.normal(size=draws)
        for source,radius,relerr in scenarios:
            if not np.isfinite(cov).all() or not np.isfinite(relerr):continue
            for floor in [0.,1.,5.]:
                dz=np.linalg.cholesky(cov+np.eye(2)*(floor**2+r.star_sigma_mas**2))@z
                b=r.b_signed_mas+np.array([v[1],-v[0]])@dz/speed
                tc=r.tca_offset_s-v@dz/speed**2
                size=np.maximum(0,radius*(1+rad*relerr))
                half=np.sqrt(np.maximum(size**2-b**2,0.))/speed
                chord=2*np.sqrt(max(radius**2-r.b_signed_mas**2,0))/speed
                maxq=np.zeros(draws)
                for t in c.itertuples():
                    q=(np.minimum(tc+half,t.time_s+t.E/2)-np.maximum(tc-half,t.time_s-t.E/2))/t.E
                    maxq=np.maximum(maxq,q)
                use_f = r.f
                if r.route=='B' and r.number_mp==10 and len(c):
                    contact=pd.read_csv(root/'contact.csv')
                    w=contact[contact.star==r.star]
                    if len(w):use_f=w.flux.median()/w.ref_flux.median()-1
                rows.append(dict(route=r.route,number_mp=r.number_mp,star=r.star,source=source,
                                 sigma_extra_mas=floor,draws=draws,R_mas=radius,chord_s=chord,
                                 p_cross=np.mean(half>0),n_timed_ccd=len(c),ratio=use_f,
                                 p_any=np.mean(maxq>0) if len(c) else np.nan,
                                 p_dip10=np.mean(maxq/(1+use_f)>=.1) if len(c) and np.isfinite(use_f) else np.nan))
    pd.DataFrame(rows).to_csv(root/'probability.csv',index=False)
if __name__=='__main__':run()
