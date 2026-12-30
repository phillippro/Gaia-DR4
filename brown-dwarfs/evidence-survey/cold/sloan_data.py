"""Audit DR17 spectra and field controls, and set the J1351 time scale."""
from select_list import *
from astropy.io import fits
from astropy import units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.utils import iers
from collections import defaultdict
from itertools import combinations
import csv,sys,hashlib
import numpy as np
iers.conf.auto_download=False
ROOT=D/'sloan';OUT=S/'results'
C=299792.458
OBJ='2M13514938+4157445'
M=(55999,56018,56345)
APO=EarthLocation.from_geodetic(-105.8204*u.deg,32.7804*u.deg,2788*u.m)
def rows(k):
    with open(ROOT/(k+'.csv'))as f:
        assert next(f).strip()=='#Table1'
        return list(csv.DictReader(f))
def summary(k,x):save(OUT/('sdss_'+k+'.csv'),x)
def meta():
    out=[]
    for r in rd(ROOT/'urls.csv'):
        f=ROOT/r['file'];b=f.read_bytes()
        q=dict(**r,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),hdus=0,checks=0)
        if f.suffix=='.fits':
            assert len(b)%2880==0
            with fits.open(f)as H:
                H.verify('exception');q['hdus']=len(H)
                for h in H:
                    for k in ['CHECKSUM','DATASUM']:
                        if k not in h.header:continue
                        good=h.verify_checksum() if k=='CHECKSUM'else h.verify_datasum()
                        assert good==1,(f.name,h.name,k)
                        q['checks']+=1
                assert H[-1].fileinfo()['datLoc']+H[-1].fileinfo()['datSpan']==len(b)
        out.append(q)
    summary('files',out)
def quality(r,cut):
    if r['apogee_id']==OBJ or int(r['starflag'])!=0:return False
    val=lambda k:float(r[k])
    if val('snr')<50. or not 0.<val('vrelerr')<.5:return False
    if cut=='cool'and not 3000.<val('rv_teff')<5500.:return False
    if cut=='narrow'and not 15.<val('ccfwhm')<25.:return False
    if cut=='precise'and val('vrelerr')>.1:return False
    if cut=='bright'and val('snr')<100.:return False
    if cut=='near'and abs(int(r['fiberid'])-110)>60:return False
    return abs(val('vhelio'))<1000.
def calibrate(vis):
    field=rows('apctrlc68')
    assert len(field)==len({v['visit_id']for v in field})==772
    orig={v['visit_id']:v for v in field}
    for v in vis:
        q=orig[v['visit_id']]
        assert all(v[k]==q[k]for k in q)
    checks=[];models=[]
    for rule in ('main','narrow','bright','precise','cool','near'):
        data=defaultdict(dict)
        for q in field:
            if quality(q,rule):
                f=data[q['apogee_id']]
                assert int(q['mjd'])not in f
                f[int(q['mjd'])]=(float(q['vhelio']),float(q['vrelerr']))
        H=[];obs=[];wt=[];scales=[]
        for i,j in combinations(range(3),2):
            r,s=M[i],M[j]
            y,e=np.array([(d[s][0]-d[r][0],np.hypot(d[s][1],d[r][1]))for d in data.values()if r in d and s in d]).T
            raw=np.median(y);dev=abs(y-raw)
            S=1.4826*np.median(dev)
            K=1.4826*np.median(dev/e)
            # Additional independent equal-variance term per visit.
            # Solve for unit robust spread in the standardized differences.
            lo=0.;hi=.5
            for _ in range(48):
                z=.5*(lo+hi)
                if 1.4826*np.median(dev/np.sqrt(e**2+2.*z*z))>1.:lo=z
                else:hi=z
            scales.append(hi)
            H.append(np.eye(3)[j]-np.eye(3)[i]);obs.append(raw)
            se=1.2533*S/np.sqrt(len(y));wt.append(1./se)
            checks.append(dict(rule=rule,start=r,finish=s,n=len(y),med=raw,scatter=S,error=np.median(e),
                             standardized=K,extra=hi,rough_se=se))
        # Pair estimates share field stars. This projection enforces
        # the difference identity without claiming independent errors.
        H=np.array(H);wt=np.array(wt)
        fit=np.linalg.lstsq(H*wt[:,None],np.array(obs)*wt,rcond=None)[0]
        assert abs(fit.mean())<1.e-10
        models.append(dict(rule=rule,targets=len(data),common=sum(len(t)==3 for t in data.values()),
            z0=fit[0],z1=fit[1],z2=fit[2],closure=obs[0]+obs[2]-obs[1],extra=np.median(scales)))
    summary('plate',checks);summary('calibration',models)
    return models[0]
def driver():
    meta()
    t=rows('av68')
    assert tuple(int(x['mjd'])for x in t)==M
    assert len(rows('apo68'))==len(rows('as68'))==1
    a=rows('as68')[0]
    assert a['apogee_id']==OBJ and int(a['nvisits'])==len(t)
    cal=calibrate(t)
    stars={r['source_id']:r for r in rd(D/'gaia.csv')}
    ids={r['key']:r for r in rd(P/'targets.csv')}
    def match(key,site,ra,dec,jd):
        x=stars[ids[key][site+'_id']]
        ref=SkyCoord(float(x['ra'])*u.deg,float(x['dec'])*u.deg,
            pm_ra_cosdec=float(x['pmra'])*u.mas/u.yr,pm_dec=float(x['pmdec'])*u.mas/u.yr,
            distance=(1000./float(x['parallax']))*u.pc,radial_velocity=0.*u.km/u.s,
            obstime=Time(float(x['ref_epoch']),format='jyear',scale='tcb'))
        target=SkyCoord(ra*u.deg,dec*u.deg)
        now=ref.apply_space_motion(new_obstime=Time(jd,format='jd',scale='utc'))
        return float(target.separation(now).arcsec),float(target.separation(ref.apply_space_motion(new_obstime=Time('J2000'))).arcsec)
    v=[]
    for j,r in enumerate(t):
        assert r['apogee_id']==OBJ and not int(r['starflag'])
        f=ROOT/r['file'];jd=float(r['jd'])
        with fits.open(f)as H:
            info=H[0].header
            assert len(H)==12 and all(h.data.shape==(3,4096)for h in H[1:9])
            v0=H[11].data[0]
            assert abs(info['JD-MID']-jd)<.00001 and abs(v0['JD']-jd)<.00001
            assert int(info['MJD5'])==int(r['mjd']) and v0['STARFLAG']==0
            assert abs(float(r['snr'])-info['SNR'])<.01
            assert all(abs(float(r[k])-info[k.upper()])<.000001 for k in ('ra','dec'))
            # The apVisit HDU11 table was written before the RVs were
            # determined. Keep the placeholders in the audit only.
            assert v0['VHELIO']==999999. and v0['VREL']==999999.
            assert abs(float(r['vrel'])+float(r['bc'])-float(r['vhelio']))<.00001
            pointing=SkyCoord(float(r['ra'])*u.deg,float(r['dec'])*u.deg)
            at=Time(jd,format='jd',scale='utc',location=APO)
            bary=at.tdb+at.light_travel_time(pointing)
            estimate=pointing.radial_velocity_correction(obstime=at).to_value(u.km/u.s)
            sec=2.*(at.jd-Time(info['DATE-OBS'],format='isot',scale='utc').jd)*86400.
            sep,s0=match('w23','a',float(r['ra']),float(r['dec']),jd)
            raw=float(r['vhelio']);err=float(r['vrelerr']);unit=cal[f'z{j}']
            rec=dict(source_id=ids['w23']['a_id'],visit=r['visit_id'],file=r['file'],mjd=M[j],sep=sep,sep2000=s0,
                  snr=r['snr'],starflag=r['starflag'],jd=jd,tdb=bary.jd,tcb=bary.tcb.jd,tRC=bary.tcb.jd-2455197.5,
                  tminus=(bary.jd-jd)*86400.,span=sec,nominal=info['EXPTIME'],frames=info['NCOMBINE'],
                  v=raw,err=err,bc=r['bc'],estimate=estimate,diff=estimate-float(r['bc']),FITS_v=v0['VHELIO'],
                  zero=unit,adjusted=raw-unit,extra=cal['extra'],sigma=np.hypot(err,cal['extra']))
            print('APOGEE',M[j],sep,sec,raw,rec['adjusted'],rec['sigma'],rec['diff'],flush=True);v.append(rec)
            assert sep<1.5 and abs(rec['diff'])<.03 and 0.<sec<7200.
    summary('visits',v)
    z=[]
    for r in rows('sloan68'):
        f=ROOT/('spec-{}-{}-{:04d}.fits'.format(r['plate'],r['mjd'],int(r['fiberID'])))
        with fits.open(f)as H:
            a,b=H[0].header,H[2].data[0]
            assert str(b['SPECOBJID']).strip()==r['specObjID']
            # The legacy SPECOBJ row uses PLATEID for the long key.
            # PLATE is the short number used in the identifier.
            assert a['MJD']==b['MJD']==int(r['mjd'])
            assert a['FIBERID']==b['FIBERID']==int(r['fiberID'])
            assert a['PLATEID']==b['PLATE']==int(r['plate'])
            assert abs(float(r['z'])-b['Z'])<1.e-10 and abs(float(r['zErr'])-b['Z_ERR'])<1.e-10
            key='w23' if float(r['ra'])>204. else 'w33'
            sep,s0=match(key,'b',float(r['ra']),float(r['dec']),float(r['mjd'])+2400000.5)
            assert sep<2. and r['zWarning']=='0'
            z.append(dict(**r,key=key,source_id=ids[key]['b_id'],sep=sep,sep2000=s0,file=f.name,pixels=len(H[1].data),
               km_s=b['Z']*C,formal=b['Z_ERR']*C,helio=a['HELIO_RV'],exptime=a['EXPTIME']))
    summary('optical',z)
if __name__=='__main__':driver()

