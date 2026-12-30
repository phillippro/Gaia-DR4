"""Use the actual dates contributing to the coadds of five companions.

Extract one exposure clock per red arm exposure. The blue and red
cameras observe simultaneously and must not be counted as separate
dates. The red weight is a surrogate for the line information. The
orientation-independent limits in optical_bound.py do not need it.
"""
from optical_repeat import *
def times():
    c=rd(OUT/'sdss_op_calibration.csv')
    urls=rd(ROOT/'full_urls.csv')
    meta={q['specObjID']:q for q in rd(OUT/'sdss_op_checks.csv')}
    obs=[];audit=[];files=[]
    for r in c:
        z=meta[r['spec']]
        f=ROOT/'full'/z['file'];lite=ROOT/z['file']
        file0,=[q for q in urls if q['file']=='full/'+z['file']]
        with fits.open(f)as H,fits.open(lite)as L:
            H.verify('exception')
            assert H[-1].fileinfo()['datLoc']+H[-1].fileinfo()['datSpan']==f.stat().st_size
            assert H[0].header['NEXP']==len(H)-4==int(z['nexp'])
            assert str(H[2].data[0]['SPECOBJID']).strip()==r['spec']
            for k in ('flux','loglam','ivar','model','wdisp','and_mask','or_mask'):
                assert np.array_equal(H[1].data[k],L[1].data[k],equal_nan=True),k
            d=[];p=SkyCoord(float(z['ra'])*u.deg,float(z['dec'])*u.deg)
            for h in H[4:]:
                a=h.header
                if not h.name.startswith('R'):continue
                start=float(a['TAI-BEG']);end=float(a['TAI-END'])
                dt=float(a['EXPTIME'])
                assert start<end and 0<dt<4000.,(f,start,end,dt)
                x=h.data
                good=(x['loglam']>np.log10(7000.))&(x['loglam']<np.log10(9000.))&(x['ivar']>0)&(x['mask']==0)
                val=(x['flux'][good].astype(float)**2*x['ivar'][good]).sum()-sum(good)
                d.append(dict(key=r['key'],i=r['i'],spec=r['spec'],id=h.name,exposure=a['EXPOSURE'],mjd=a['MJD'],start=start,
                    end=end,tai=(start+end)/2./86400.,exptime=dt,gap=end-start-dt,pixels=sum(good),information=max(0.,val),helio=a['HELIO_RV']))
            assert len(d)==len({a['exposure']for a in d}) and len(d)>0
            a=np.array([q['information']for q in d]);b=np.array([q['exptime']for q in d]);b/=b.sum()
            w=a/a.sum()if a.sum()>0 else b
            times=Time([q['tai']for q in d],format='mjd',scale='tai',location=APO)
            x=(times.tdb+times.light_travel_time(p)).tcb.jd-2455197.5-7.5*365.25
            for j,t in enumerate(d):t.update(t=x[j],w=w[j],time_weight=b[j])
            audit.append(dict(key=r['key'],i=r['i'],spec=r['spec'],n=len(d),nights=len({q['mjd']for q in d}),
                    exposure=sum(q['exptime']for q in d),header=z['seconds'],span=np.ptp(x),weighted=w@x,
                    equal=np.mean(x),live=b@x,eff=1./(w@w),first=min(x),last=max(x),
                    linked=int(z['bestObjID']!='0'),separation=z['dobs'],warning=int(float(z['dobs'])>=1. or z['bestObjID']=='0')))
            files.append(dict(**file0,bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
                 checks=len(H)-1,rows=len(H[1].data),nexp=len(H)-4))
            obs+=d
            print(r['key'],f.name,len(d),np.ptp(x),abs((b-w)@x),flush=True)
    assert len(files)==len(urls)==11
    summary('op_exposures',obs);summary('op_dates',audit);summary('op_full',files)
if __name__=='__main__':times()
