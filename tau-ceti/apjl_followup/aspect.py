"""Geometry of a constant AL offset for a satellite at fixed solar aspect.

u points towards a star, l along positive AL, h=u cross l. An apparent
displacement u cross p has AL component -h dot p. To good accuracy the AC
parallax factor is positive and nearly constant along the Gaia scanning law.
This is a check of geometry alone, with no fit to an observed AL displacement.
"""
from paths import *
import erfa
from kepler import pal,constants
from astrometry import geom
def basis(ra,dec):
    a,d=np.deg2rad([ra,dec])
    east=np.array([-np.sin(a),np.cos(a),0.])
    u=np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)])
    north=np.cross(u,east)
    return u,np.stack([east,north])
def compute(d,c):
    u,H=basis(c.ra,c.dec)
    # Undo the small finite-distance perspective multiplier for tangent directions.
    scale=np.linalg.norm(d.h[:,:2],axis=1)
    L=d.h[:,:2]/scale[:,None]
    ll=L@H
    hh=np.cross(u,ll)
    fw=d.d.parallax_factor_al.to_numpy()
    fz=d.d.parallax_factor_ac.to_numpy()
    assert np.isfinite(fz).all()
    zeta=np.deg2rad(d.d.zeta.to_numpy())
    # Nominal ecliptic J2000, unit circular solar motion; zero phase is arbitrary.
    ec=erfa.ecm06(2451545.,0.)
    a=np.cross(u,ec[:2])@H.T
    alpha,inc=geom(a.ravel())
    lat=np.degrees(np.arcsin(ec[2]@u))
    assert np.isclose(alpha,1) and abs(inc-(90.+lat))<.0001
    # Use an independent approximate direction, not Gaia's measured AL positions.
    # ERFA epv00 uses TDB; the <1 min TCB/TDB difference is negligible here.
    hel,bary=erfa.epv00(EPOCH,d.gaia*Y)
    s=-hel['p']/np.linalg.norm(hel['p'],axis=1)[:,None]
    dot=lambda v,w:(v*w).sum(1)
    aspect=dot(hh,s)
    hspin=hh*np.cos(zeta)[:,None]+u*np.sin(zeta)[:,None]
    cosxi=dot(hspin,s)
    np.testing.assert_allclose(dot(ll,np.cross(u,s)),-aspect,atol=3e-12)
    # J2000 mean circular approximation with a phase chosen at the reference epoch.
    # Normalize a 365.25 d template to a negative unit AL offset.
    org=-erfa.epv00(EPOCH,0.)[0]['p']
    lng=np.arctan2(ec[1]@org,ec[0]@org)
    cs,sn=np.cos(lng),np.sin(lng)
    b=(np.array([[cs,sn],[-sn,cs]])@a).ravel()*np.sqrt(2)
    E=pal(d.time*Y,d.h,Y,0.,0.)
    sol=E@b
    q=np.linalg.qr(d.h)[0]
    def proj(x):return x-q@(q.T@x)
    v=proj(-np.ones(len(d.h)))
    def corr(x):
        y=proj(x)
        return (v@y)/np.sqrt((v@v)*(y@y))
    def rate(X):
        G=np.linalg.qr(X)[0]
        w=G@(G.T@v)
        return (w@w)/(v@v)
    model=np.linalg.lstsq(proj(E),v,rcond=None)[0]
    af,inf=geom(model)
    rec=dict(ecl=lat,ideal_deg=inc,ideal_axis=np.sqrt(2.),fit_deg=inf,fit_axis=af,
        fw_mean=np.mean(fw),fw_sd=np.std(fw),fz_mean=np.mean(fz),fz_sd=np.std(fz),fz_min=min(fz),fz_max=max(fz),
        sun_mean=np.mean(aspect),sun_sd=np.std(aspect),spin_mean=np.mean(cosxi),spin_sd=np.std(cosxi),
        sun_fw_sd=np.std(dot(ll,s)-fw),sun_fz_sd=np.std(aspect-fz),
        corr_fz=corr(-fz),corr_sun=corr(-aspect),corr_circular=corr(sol),
        rms_circular=np.sqrt(np.mean((sol+1.)**2)),fixed_circular=1.-(proj(sol)-v)@(proj(sol)-v)/(v@v),
        power_circular=rate(proj(E)),incl_residual=inf-inc,condition=np.linalg.cond(proj(E)))
    visits=pd.DataFrame(dict(transit_id=d.ids,date=d.time*Y+EPOCH,fw=fw,fz=fz,sun_projection=aspect,
                            inferred_cosxi=cosxi,solar_circular=sol,fit=E@model))
    return rec,visits

