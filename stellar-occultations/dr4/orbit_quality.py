"""Recheck paths with the DR4 five-parameter covariance and quality flags.
Probabilities conditional on the formal errors do not cure bad solutions.
"""
import numpy as np, pandas as pd
from pathlib import Path
from edge1527 import covariance
def check(root=Path('results')):
    e=pd.read_csv(root/'external.csv',dtype={'transit_id':str})
    st=pd.read_csv(root/'source_check.csv',dtype={'winning_source_id_astro':str,'winning_source_id_phot':str}).set_index('source_id')
    s=pd.read_csv(root/'targets.csv').set_index('star')
    assert set(s.index)==set(st.index)
    assert np.allclose(s.rs,st.loc[s.index,'ra'],atol=1e-7,rtol=0)
    assert np.allclose(s.ds,st.loc[s.index,'dec'],atol=1e-7,rtol=0)
    c=pd.read_csv(root/'contact.csv')
    rows=[]
    for r in e.itertuples():
        star=st.loc[r.star]
        row=dict(route=r.route,number_mp=r.number_mp,star=r.star,flag_astro=star.unreliable_astrometry,
                 flag_g=star.unreliable_g_photometry,origin=star.astrometry_origin)
        if not np.isfinite([r.b_signed_mas,r.diameter_km,r.diameter_err_km]).all():
            rows.append(row)
            continue
        pos,ext=covariance(star,r._asdict())
        v=np.array([r.jpl_vx_mas_s,r.jpl_vy_mas_s])
        speed=np.linalg.norm(v)
        perp=np.array([v[1],-v[0]])/speed
        cover=c[(c.star==r.star)&c.af.isin([8,9])]
        rng=np.random.default_rng(int(r.star))
        z=rng.normal(size=(2,100000))
        radius=r.radius_mas_ext*(1+rng.standard_normal(100000)*r.diameter_err_km/r.diameter_km)
        for floor in [0,1,5]:
            dz=np.linalg.cholesky(pos+ext+np.eye(2)*floor**2)@z
            b=r.b_signed_mas+perp@dz
            tc=r.tca_offset_s-v@dz/speed**2
            half=np.sqrt(np.maximum(0,radius**2-b**2))/speed
            row['p_cross_'+str(floor)]=np.mean((radius>0)&(half>0))
            if r.number_mp==10 and len(cover)==2:
                l=(cover.tdelta-cover.E/2).min()
                h=(cover.tdelta+cover.E/2).max()
                row['p_full_AF89_'+str(floor)]=np.mean((tc-half<l)&(tc+half>h))
        rows.append(row)
    pd.DataFrame(rows).to_csv(root/'orbit_quality.csv',index=False)
if __name__=='__main__':check()
