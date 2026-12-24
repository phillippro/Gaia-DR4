"""Verify the signed correction of every scan, and export only ESA scan data
to the review tables. The companion JSON also checks the project IAD locally.
"""
import json
import numpy as np
from pathlib import Path
from manuscript import csvfile, OUT, WORK, load
from setup_fit import fitted
from model import ROOT as OBS
from frame import PERSPECTIVE

KEYS=['east','north','pm_east','pm_north','parallax']
UNITS=['mas','mas','mas/yr','mas/yr','mas']


def scan(case,path):
    m=fitted(case)
    meta=m.meta
    assert meta['frame']=='global'
    corr=np.array(meta['applied'])
    frame=meta['tie']
    np.testing.assert_array_equal(corr,frame['hip_minus_dr4'])
    cat=np.array(meta['raw_hip_reference'])
    rows=m.rows[m.rows[:,1]==2]
    _,orb,dt,pf,e,n,res,err=np.loadtxt(path,skiprows=1).T
    X=np.column_stack([e,n,dt*e,dt*n,pf])
    assert len(rows)==97 and len(set(orb))==30
    np.testing.assert_allclose(rows[:,0],2451545.+(dt-8.75)*365.25,atol=1.e-8,rtol=0.)
    np.testing.assert_array_equal(rows[:,3],err)
    np.testing.assert_array_equal(rows[:,4],orb)
    np.testing.assert_array_equal(rows[:,11:],X)
    y=res+X@cat
    shift=X@corr
    uncertainty=X@np.diag(np.array(frame['sigma'])**2)@X.T
    assert np.linalg.matrix_rank(uncertainty,tol=1.e-9)==5
    from model import REFERENCE
    numerical=rows[:,5:9]@REFERENCE[:4]
    measured=rows[:,2]+numerical
    np.testing.assert_allclose(y-shift,measured,atol=2.e-10,rtol=0.)
    item=dict(n_scan=len(rows),n_orbit=len(np.unique(orb)),max_error_mas=float(np.abs(y-shift-measured).max()),
          rms_correction_mas=float(np.sqrt(np.mean(shift**2))),
          range_mas=np.quantile(shift,[0.,.5,1.]).tolist(),source=meta['hip_source'])
    if case=='public_esa':
        csvfile('hip_scans_esa.csv',[dict(record=i+1,orbit=int(orb[i]),julian_year=dt[i]+1991.25,
               epoch_JD=rows[i,0],east_factor=e[i],north_factor=n[i],parallax_factor=pf[i],
               residual_mas=res[i],formal_mas=err[i],reconstructed_mas=y[i],subtracted_mas=shift[i],
               corrected_mas=measured[i],centering_mas=numerical[i],model_input_mas=rows[i,2],
               frame_sd_mas=np.sqrt(uncertainty[i,i])) for i in range(len(rows))])
    print(case,item,flush=True)
    return item,frame


def run():
    a,frame=scan('extended',OBS/'HD4113_hip2.abs')
    b,repeated=scan('public_esa',WORK/'hip2/public/HD4113_hip2.abs')
    assert frame==repeated==load(WORK/'posterior/gravity/frame.json')
    assert (frame['input_rows'],frame['n'],frame['held_out_n'])==(51427,49478,1874)
    csvfile('hip_frame.csv',[dict(component=k,unit=UNITS[i],epoch_jyr=1991.25,
            hip_minus_DR4=frame['hip_minus_dr4'][i],sigma=frame['sigma'][i],
            sky_cv_rms=frame['sky_cv_rms'][i],withheld_median=frame['held_out_median'][i],
            withheld_after=frame['held_out_residual'][i],withheld_scatter=frame['held_out_scatter'][i],
            n_train=frame['n'],n_withheld=frame['held_out_n']) for i,k in enumerate(KEYS)])
    (OUT/'abscissa_audit.json').write_text(json.dumps(dict(extended=a,public_esa=b),indent=2)+'\n')

if __name__=='__main__':run()
