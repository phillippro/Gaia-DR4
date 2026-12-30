"""Phase 2 planning worksheets. Not validated OBs and never submitted to a service."""
from common import *
from datetime import datetime as DT
import numpy as np
def gravity():
    data=[];summary=[]
    for r in read(O/'hd_visits.csv'):
        B=np.array([float(r['B_fibre_'+k])for k in 'en'])
        planet=np.array([float(r['c_fibre_'+k])for k in 'en'])
        A=np.zeros(2)
        # Acquisition position is the c aim point so D and the subsequent c
        # exposures share a fixed centre. RELOFF accumulates inside each
        # template and resets to this position at the next template.
        acquisition=planet
        time0=DT.fromisoformat(r['start_utc'])
        t=800
        nregular=0
        means={'B':[],'c':[]}
        for ix,(name,point,seq,dit,ndit)in enumerate([('A',A,'OS',1,16),('B',B,'OOOS',30,8),('A',A,'OS',1,16),
                      ('DH',planet,'D',1,84),('c',planet,'OOOS',10,24),('A',A,'OS',1,16)],1):
            xy=acquisition.copy()
            for j,action in enumerate(seq):
                rel=point-xy if j==0 else np.zeros(2)
                xy+=rel
                np.testing.assert_allclose(xy,point,atol=1.e-6)
                assert np.max(np.abs(rel))<1000. and dit*ndit<=320 and ndit%4==0
                if action=='D':
                    assert data[-1]['OBSSEQ']=='S' and dit==data[-1]['DIT_s']==1 and ndit==84 and 60<=np.linalg.norm(point)<=200.
                    block=184.
                    dhend=t+block
                else:
                    block=dit*ndit+40
                    nregular+=1
                if action=='O' and name in means:
                    means[name].append(t+dit*ndit/2.)
                    if name=='c':assert t+block-dhend<=900.
                data.append(dict(plan=r['plan'],visit=r['visit'],template=ix,step=j+1,
                    estimate_utc=(time0+timedelta(seconds=t)).isoformat(timespec='seconds'),s_since_start=int(t),
                    aim=name,OBSSEQ=action,DIT_s=dit,NDIT=ndit,SOBJ_X_mas=fmt(acquisition[0]),SOBJ_Y_mas=fmt(acquisition[1]),
                    RELOFF_X_mas=fmt(rel[0]),RELOFF_Y_mas=fmt(rel[1]),nominal_charge_s=int(block)))
                t+=block
        assert nregular==14 and t==3560
        dt=(np.mean(means['c'])-np.mean(means['B']))/60.
        summary.append(dict(plan=r['plan'],visit=r['visit'],acq_x_mas=fmt(acquisition[0]),acq_y_mas=fmt(acquisition[1]),
              start_utc=r['start_utc'],end_utc=(time0+timedelta(seconds=t)).isoformat(timespec='seconds'),total_seconds=int(t),
              midpoint_gap_min=fmt(dt),B_half_drift_uas=fmt(float(r['B_motion_20min_uas'])*dt/40.),
              c_half_drift_uas=fmt(float(r['c_motion_20min_uas'])*dt/40.)))
    save(D/'forms/HD_sequence.csv',data)
    save(O/'hd_visit_timing.csv',summary)
def spectroscopy():
    data=[]
    for r in read(O/'cd_visits.csv'):
        if r['plan']!='late':continue
        p=only(read(O/'cd_pointing.csv'),visit=r['visit'])
        s=600.
        for ix,k in enumerate(r['order'],1):
            metro=130 if k=='H'else 150
            delta=metro+4*(300.+2.4)+64+(80 if ix==2 else 0)
            data.append(dict(visit=r['visit'],template=ix,acq='CRIRES_spec_acq_NGS',obs='CRIRES_spec_obs_AutoNodOnSlit',
              setting='H1567'if k=='H'else 'K2166',wavelength_nm=1567.099 if k=='H'else 2166.016,slit_arcsec=.2,slit_PA=p['slit_PA'],
              guide_RA=p['guide_RA'],guide_Dec=p['guide_Dec'],DIT_s=300,NDIT=1,NEXPO=1,NABCYCLES=2,nods='ABBA',nodthrow_arcsec=6,
              jitter_width_arcsec=.4,metrology='T',sequence_begin_s=fmt(s,1),nominal_charge_s=fmt(delta,1)))
            s+=delta
        assert abs(s-3507.2)<.01
    save(D/'forms/CD_sequence.csv',data)
if __name__=='__main__':gravity();spectroscopy()
