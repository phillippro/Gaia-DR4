import survey as m
import numpy as np,pandas as pd,sys,tempfile
from astropy.table import Table
from pathlib import Path
sid=852345678901234567
star=sid+1
t=np.arange(-4,5)*4.85
def tap(q,up=None):
    if 'sso_source' in q:return pd.DataFrame(dict(source_id=[sid],number_mp=[123]))
    if 'sso_observation' in q:
        return pd.DataFrame(dict(source_id=sid,transit_id=sid+2,observation_id=np.arange(9),epoch=2500+t/86400,ra=(t*10/3.6e6)%360,dec=0,x_gaia=1,y_gaia=0,z_gaia=0,g_mag=17.5,ra_error_random=1,dec_error_random=1,ra_error_systematic=1,dec_error_systematic=1))
    assert len(up)==1
    return pd.DataFrame([[0,star,0.,0.,2016.,0.,0.,1.,1.,1.,1.,1.,1.,15.]],columns=['idx']+m.ST)
with tempfile.TemporaryDirectory() as tmp:
    m.tap=tap
    sys.argv=['survey.py','survey',tmp,'--goal','1']
    m.main()
    m.tap=lambda *args:1/0
    m.main()
    r=next(m.read(Path(tmp)/'targets.csv').itertuples())
    assert r.star==star and abs(r.speed-10)<.001 and 0<r.p_trigger<=r.p_geom<=1
    for occ in [True,False]:
        f,w=m.model(r,pd.DataFrame(dict(t=t,angle=90)),[1,.1,23,0,0,0],occ)
        A=Table(dict(source_id=[star],transit_id=[111],obs_time_tcb=[np.rint((2500*86400+t)*1e9).astype('int64')],obs_time_bary_corr=[100e9],centroid_pos_al=[w],centroid_pos_error_al=[np.ones(9)],scan_pos_angle=[np.full(9,90.)],gates=[np.zeros(9)]))
        for col in ['obs_time_tcb','centroid_pos_al','centroid_pos_error_al','scan_pos_angle','gates']:
            A[col]=np.concatenate([A[col][:,:1],A[col]],axis=1)
        A['gates'][0,0]=12
        F=Table(dict(source_id=[star]*4,transit_id=[111,112,113,114],af_obs_time=[2500+(t+100)/86400]*4,af_flux=[f]+[np.ones(9)]*3,af_flux_error=[np.full(9,.01)]*4))
        F["ccd_acq_flags"]=np.tile(np.arange(10),(4,1))
        for k,v in [('ASTROMETRY',A),('PHOTOMETRY_CCD',F)]:v.write(Path(tmp)/f'{star}_EPOCH_{k}.fits',overwrite=True)
        sys.argv=['survey.py','fit',tmp]
        m.main()
        score=m.read(Path(tmp)/'fits.csv').delta_score[0]
        assert score>10 if occ else score<=1e-5
    import subprocess
    subprocess.run([sys.executable,'review.py',tmp],check=True)
    assert list(Path(tmp).glob('*.png'))
print('PASS')
