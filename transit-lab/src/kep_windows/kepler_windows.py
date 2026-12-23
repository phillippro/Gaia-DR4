"""Download Kepler long cadence observing times only, without writing fluxes to disk."""
from pathlib import Path
import csv, requests, numpy as np, concurrent.futures as cf, io, sys, argparse, time
from astropy.io import fits
from collections import Counter
root = Path(__file__).resolve().parent
suffix=[2009131105131,2009166043257,2009259160929,2009350155506,2010078095331,2010174085026,2010265121752,2010355172524,2011073133259,2011177032512,2011271113734,2012004120508,2012088054726,2012179063303,2012277125453,2013011073258,2013098041711,2013131215648]
base='https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/'
fallback='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:Kepler/url/missions/kepler/lightcurves/'
def makejob(k,q):
    num=f'{k:09d}'
    return f'{num[:4]}/{num}/kplr{num}-{suffix[q]}_llc.fits'
def retrieve(job):
    k,q=job
    name=makejob(k,q)
    for attempt in range(3):
        url=(base if attempt<2 else fallback)+name
        try:
            with requests.get(url,timeout=(13,30)) as r:
                if r.status_code==404 and b'NoSuchKey' in r.content and url.startswith(base):
                    return dict(kic=k,quarter=q,status='no_file',rows=0,n_valid=0,first_bkjd='',last_bkjd='',url=url),np.array([],dtype=float)
                r.raise_for_status()
                with fits.open(io.BytesIO(r.content)) as f:
                    primary=f[0].header
                    assert int(primary['KEPLERID'])==k and int(primary['QUARTER'])==q
                    hdr=f[1].header
                    assert hdr['TIMESYS']=='TDB' and hdr['BJDREFI']+hdr.get('BJDREFF',0)==2454833
                    d=f[1].data
                    t=d['TIME']
                    mask=(d['SAP_QUALITY']==0)&np.isfinite(d['PDCSAP_FLUX'])&np.isfinite(t)
                    good=np.round(t[mask].astype(np.float64),5)
                    assert len(good)==0 or np.all(np.diff(good)>0)
                    rec=dict(kic=k,quarter=q,status='ok',rows=len(t),n_valid=len(good),first_bkjd=good[0] if len(good) else '',last_bkjd=good[-1] if len(good) else '',url=url)
                    return rec,good
        except Exception as exc:
            print('retry',k,q,attempt,type(exc).__name__,str(exc)[:140],flush=True)
            time.sleep(.4*(attempt+1))
    return dict(kic=k,quarter=q,status='unavailable',rows=0,n_valid=0,first_bkjd='',last_bkjd='',url=base+name),np.array([],dtype=float)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,default=8)
    ap.add_argument('--signals',type=Path)
    opt=ap.parse_args()
    if opt.signals is not None:
        with opt.signals.open(encoding='utf-8-sig') as f:
            keys=sorted({int(r['host'].split()[1]) for r in csv.DictReader(f) if r['mission']=='Kepler' and r['kind']=='duo' and r['pool']!='veto'})
        (root/'kics.txt').write_text('\n'.join(map(str,keys))+'\n')
    else:
        keys=[int(k) for k in (root/'kics.txt').read_text().split()]
    jobs=[(k,q) for q in range(18) for k in keys]
    results={}
    with cf.ThreadPoolExecutor(max_workers=opt.workers) as pool:
        futures={pool.submit(retrieve,job):job for job in jobs}
        for idx,fut in enumerate(cf.as_completed(futures),1):
            job=futures[fut]
            results[job]=fut.result()
            if idx%20==0 or idx==len(jobs):
                print(idx,len(jobs),Counter(v[0]['status'] for v in results.values()),flush=True)
    with (root/'manifest.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(next(iter(results.values()))[0]))
        w.writeheader()
        w.writerows(results[j][0] for j in sorted(results))
    dat={str(k):np.concatenate([results[k,q][1] for q in range(18)]) for k in keys}
    for k,x in dat.items():
        assert np.all(np.diff(x)>0)
        print(k,len(x))
    np.savez_compressed(root/'windows.npz',**dat)
if __name__=='__main__':
    main()
