"""Construct HD 42581 A velocity *alternatives*, keeping every Gaia/Hip row.
All raw times are JD or reduced JD, both converted to JD-2400000.5.
A spectrograph is never represented with two extractions of one exposure.
"""
from pathlib import Path
import numpy as np,csv,hashlib,sys
D=Path(__file__).resolve().parent
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def save(p,rows):
    with (D/(p+'.csv')).open('w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def build(source):
    src=source/'joint_orbit_20260928'/'input'
    tbl=src/'harps_lbl_tablea1.dat'
    files=[tbl,src/'host_rvs.csv',src/'header_rv_audit.json',src/'harps_lbl_ReadMe']
    out=[];inputs=[]
    def add(key,t,v,e,f=0.,s=0.,n=1):
        out.append(dict(inst=key,t=t,y=v,e=e,FWHM=f,sFWHM=s,n=n))
    prev=[]
    for suffix in ('pre','post'):
        p=source/('HD42581_HARPS'+suffix+'.dat');files.append(p)
        a=np.genfromtxt(p,skip_header=1)
        for r in a:
            # The old extraction carries the DRS FWHM in km/s.
            add('HARPS'+suffix,r[0]-2400000.5,r[1],r[2],r[8]*1.e3)
        prev.extend(a[:,0])
    for p in files:
        inputs.append(dict(file=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size))
    save('stellar_sources',inputs)
    # Restore precise BJD only where a unique timestamp matches the
    # printed JD-2400000 to within 0.0051 days. Keep the others as printed.
    prev=np.array(prev)
    checks=[]
    for t,y,e,f,g in np.loadtxt(tbl):
        dt=abs(prev-(t+2400000.));ix=np.flatnonzero(dt<.0051)
        orig=t-.5
        tm=prev[ix[0]]-2400000.5 if len(ix)==1 else orig
        checks.append(dict(RJD=t,choices=len(ix),min_distance_days=dt.min(),mjd=tm,delta_sec=86400.*(tm-orig)))
        add('LBL'+('pre' if tm<57171.5 else 'post'),tm,y,e,f,g)
    assert sum(r['choices']==1 for r in checks)==180
    save('stellar_timing',checks)
    extra=[x for x in read(src/'host_rvs.csv') if x['instrument'].startswith(('LICK','ESPRESSO'))]
    assert len(extra)==24 and all(int(x['N_in_bin'])==1 for x in extra)
    for x in extra:
        add(x['instrument'],float(x['BJD'])-2400000.5,float(x['RV_mps']),float(x['error_mps']))
    assert len(out)==201+196+24
    assert all(r['e']>0. and r['t']>49000. for r in out)
    save('stellar_extractions',out)
    with np.load(D.parent/'inputs/42581.npz',allow_pickle=False) as z:d=dict(z)
    # Follow the survey's noon-to-noon (UTC) convention, floor(MJD+0.5).
    bins={}
    for r in out:bins.setdefault((r['inst'],int(r['t']+.5)),[]).append(r)
    result=[]
    for (ins,day),rows in sorted(bins.items()):
        x=np.array([[r[k] for k in ('t','y','e','FWHM','sFWHM')] for r in rows])
        w=x[:,2]**-2
        v=np.average(x,axis=0,weights=w)
        sf=0.
        if ins.startswith('LBL'):
            f=x[:,4]**-2
            v[3]=np.average(x[:,3],weights=f);sf=f.sum()**-.5
        result.append(dict(inst=ins,t=v[0],y=v[1],e=w.sum()**-.5,FWHM=v[3],sFWHM=sf,n=len(x)))
    labels=d['ins'][d['ii']]
    for key in ('HARPSpre','HARPSpost'):
        a=np.array([[r[l] for l in ('t','y','e')] for r in result if r['inst']==key])
        b=np.array([d[l][labels==key] for l in ('tr','yr','er')]).T
        np.testing.assert_allclose(a,b,atol=5.e-9,rtol=1.e-12)
    save('stellar_bins',result)
    summary=[]
    for ins in sorted(set(x['inst'] for x in result)):
        s=[x for x in result if x['inst']==ins]
        summary.append(dict(inst=ins,exposures=sum(x['n'] for x in s),nights=len(s),first=s[0]['t'],
                            last=s[-1]['t'],precision=np.median([x['e'] for x in s])))
    save('stellar_inventory',summary)
    print(summary)
if __name__=='__main__':build(Path(sys.argv[1]))
