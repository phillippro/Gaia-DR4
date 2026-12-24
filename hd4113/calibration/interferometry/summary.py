"""Verify night grouping against Table 4 of Roberts et al. (2026).
Retain command coordinates for acquisition history only. They are not data.
"""
import csv,json
from products import OUT,TAP,DID,np
def run():
    reads=lambda p:list(csv.DictReader(p.open()))
    raw=reads(OUT/'rawlist.csv')
    region=reads(TAP);allprod=reads(OUT/'commission.csv')
    assert set(x['dp_id'] for x in allprod)==set(x['dp_id'] for x in region)
    x=reads(OUT/'manifest.csv')
    assert all(r['phase_calibration']=='uncalibrated' for r in x)
    assert len(raw)<5000 and len(region)<1000 and len(allprod)<4000
    ref=next((r for r in raw if '25535' in (r['object']+r['ob_name']).replace(' ','')),None)
    assert ref is None
    y={'doi':DID,'n_raw_query':len(raw),'n_target':len(x),'phase_calibrator_in_query':False,'blocks':{}}
    for block,ref in [('13',60627.161),('17',None),('18',60632.026)]:
        rows=[r for r in x if r['group']==block]
        arr=lambda k:np.array([float(r[k]) for r in rows])
        t=np.average(arr('mean_mjd'),weights=arr('exptime'))
        assert np.ptp(arr('mean_mjd'))<.09
        # The published MJDs agree with block means of file starts at the
        # tabulated 0.001-day precision. Keep mean exposure times separately.
        t0=np.average(arr('mjd'),weights=arr('exptime'))
        assert ref is None or round(t0,3)==ref
        y['blocks'][block]=dict(n=len(rows),first=rows[0]['raw_id'][6:],last_start=rows[-1]['raw_id'][6:],
             total_science_sec=arr('exptime').sum(),weighted_mjd=t,weighted_start_mjd=t0,table4=ref,flags_mean=arr('flagged').mean(),
             pipeline=rows[0]['version'],pointing_command_only_mas=[arr('x_mas')[0],arr('y_mas')[0]])
    print(y['blocks'],flush=True)
    (OUT/'blocks.json').write_text(json.dumps(y,indent=2)+'\n')
if __name__=='__main__':run()
