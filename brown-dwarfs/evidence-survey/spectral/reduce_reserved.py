"""Build inputs for score_profiles.py from exactly six ESO H1567 IDPs.

python3 spectral/reduce_reserved.py --rehearse --out /path/to/new-test-directory
python3 spectral/reduce_reserved.py --out /path/to/new-directory ADP1.fits ... ADP6.fits

Real products must match both CRIRE provenance identifiers in the six
reserved pairs. No access to a catalogue of fitted radial velocities.
The rehearsal uses six historical spectra only. It cannot be scored by
the reserved-date evaluator. No command here downloads any data.
"""
import argparse,csv,os,hashlib
from pathlib import Path
import numpy as np
from profile_merge import combine_segments,solve,inverse,D,C,prepare
from profile_segments import profile_block
from nod_reference import Atmosphere
from nods import nod_atm
from score_profiles import epochs
def write(path,rows):
    with open(path,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for v in rows for k in v)))
        w.writeheader();w.writerows(rows)
def dates(mock):
    if not mock:return epochs()
    # Six distinct historical nights, ordered in time. Chosen by BERV
    # assignment only. See profile_power.py. Keep their *true* dates.
    with open(D/'crires_headers.csv') as f:allrows=list(csv.DictReader(f))
    out=[]
    for i in (7,8,9,10,13,20):
        a=allrows[i];out.append(dict(day=a['date'],dp_ids=a['provenance'].replace('.fits',''),
           program=a['prog_id'],berv=a['bary_kms'],bjd=a['bjd_tdb'],file=a['file'],ix=i))
    return out
def hashfile(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read_file(path):
    from astropy.io import fits
    with fits.open(path,checksum=True) as z:
        h=z[0].header
        for hdu in z:
            if 'CHECKSUM' in hdu.header and hdu.verify_checksum()!=1:raise ValueError('Bad checksum')
            if 'DATASUM' in hdu.header and hdu.verify_datasum()!=1:raise ValueError('Bad datasum')
        if h['INSTRUME']!='CRIRES' or h['SPECSYS']!='TOPOCENT' or z[1].header['TUNIT1']!='nm' or h['ESO INS WLEN ID']!='H1567':
            raise ValueError('Need CRIRES+ topocentric H1567 IDP in nm.')
        src=tuple(sorted(h[k].removesuffix('.fits') for k in h if k.startswith('PROV')))
        d=z[1].data[0];spec=[]
        for order in range(2,9):
            for chip in range(1,4):
                key=(d['ORDER']==order)&(d['DETEC']==chip)
                a=np.array([d[k][key] for k in ('WAVE','FLUX','ERR','QUAL','XPOS')],float)
                x=a[:,np.argsort(a[4])]
                if x.shape!=(5,2048) or np.any(np.diff(x[0])<=0) or len(set(x[4]))!=2048:raise ValueError('Pixel layout')
                x[1:3]=x[1:3].astype(np.float32)
                spec.append(x[:4])
        air=(h['ESO TEL AIRM START']+h['ESO TEL AIRM END'])/2.
        return src,h['ESO OBS PROG ID'],h['MJD-OBS'],air,np.array(spec)
def intake(args):
    ids=dates(args.rehearse)
    paths=args.files if not args.rehearse else [D.parent.parent/'companion-data'/a['file'] for a in ids]
    if len(paths)!=6 or (args.rehearse and args.files):raise ValueError('Require precisely six products, or --rehearse with no input paths.')
    keys=[tuple(sorted(a['dp_ids'].split('|'))) for a in ids]
    if len(set(sum(keys,())))!=12:raise ValueError('Repeated provenance in schedule.')
    found={};log=[]
    for path in paths:
        key,program,mjd,air,spec=read_file(path)
        if key not in keys or key in found:raise ValueError('Wrong or duplicate exposure pair.')
        i=keys.index(key);info=ids[i]
        if program!=info['program'] or abs(mjd+2400000.5-float(info['bjd']))>.035:
            raise ValueError('Wrong MJD or program.')
        valid=(spec[:,3]==0)&(spec[:,2]>0)&np.isfinite(spec[:,1:3]).all(axis=1)
        vals=np.divide(spec[:,1],spec[:,2],where=valid,out=np.full_like(spec[:,1],np.nan))
        sn=np.nanmedian(np.nanmedian(vals,axis=1))
        if not sn>=6.:raise ValueError('A visit failed the S/N gate. Rebuild a different forecast before scoring a reduced set.')
        log.append(dict(day=info['day'],program=program,mjd=mjd,sha256=hashfile(path),filename=path.name,
               dp_ids='|'.join(key),status='historical test' if args.rehearse else 'reserved',pix_snr=sn,airmass=air))
        found[key]=(air,spec)
    return ids,[found[k] for k in keys],sorted(log,key=lambda r:r['day'])
def calibrate(inventory,j,h,r,a,sky):
    air,spec=a
    w,y,e,flag=spec[h]
    z=nod_atm.pixels(y,e,flag)
    q=dict(day=r['day'],h=h,status='no pixels');inventory.append(q)
    if z is None:return
    b,s,valid,sn=z
    x=nod_atm.fit_tau(w,b,s,valid,sky,air=air,inflate=.068)
    if x is None:q.update(status='calibration');return
    p,err,lam,t,dv,rms=x
    q.update(shift=p[0],shift_se=err[0],sn=sn,cal_rms=rms)
    if not err[0]<.70:q.update(status='accuracy');return
    raw=np.array([lam,b,s,valid,t,dv])
    g=prepare(raw,float(r['berv']),.90)
    if g is None:q.update(status='mask');return
    x,f,iv=g;k=np.arange(len(x));cut=(iv>0)&(k>=10)&(k<len(k)-10)
    if sum(cut)<180:q.update(status='coverage');return
    q.update(status='ok',npixel=sum(cut))
    group=np.column_stack([x,f,iv,2*(x-np.mean(x))/np.ptp(x),1.-t,dv])[cut]
    return err[0],group
def combine(keys,bins):
    W=np.diag([1.]*(3*5))
    T,Q,P,a,F=combine_segments(bins,expect=6)
    assert np.array_equal(T,np.arange(6))
    ix=np.r_[0:5,25:35]
    # All three signals unpenalized. The 0.75 km/s Gaussian shape
    # distribution belongs in the subsequent predictive score only.
    C0=inverse(P[np.ix_(ix,ix)])
    y=C0@a[ix];est=1000.*(y.reshape(3,5)@Q)
    v0=inverse(P[:5,:5])@a[:5]
    assert np.max(abs(C0@P[np.ix_(ix,ix)]-W))<1.e-6
    s=np.array([np.sqrt(np.diag(Q.T@C0[j*5:j*5+5,j*5:j*5+5]@Q)) for j in range(3)])*1000.
    datesout=[]
    for k,r in enumerate(keys):
        datesout.append(dict(day=r['day'],velocity_ms=est[0,k],even_ms=est[1,k],odd_ms=est[2,k],
               rigid_ms=(Q.T@v0)[k]*1000.,velocity_sigma=s[0,k],even_sigma=s[1,k],odd_sigma=s[2,k]))
    return datesout,C0*1.e6
def main(args):
    ids,x,log=intake(args)
    sky=Atmosphere();cal=[];status=[];bins=[]
    args.out.mkdir(parents=True,exist_ok=False)
    write(args.out/'inputs.csv',log)
    for h in range(21):
        use=[];e=[];mat=[]
        for j,(r,a) in enumerate(zip(ids,x)):
            z=calibrate(cal,j,h,r,a,sky)
            if z is None:continue
            u,c=z
            mat.append(np.column_stack([np.full(len(c),len(use)),c]));use.append(j);e.append(u)
        key=dict(h=h,n=len(use),status='coverage');status.append(key)
        if len(use)<5:continue
        g=np.vstack(mat);g[:,1]-=np.min(g[:,1])-15.
        group=np.array(use),np.array(e),g
        trial=solve(group,training='profiles',iterations=42)
        if trial is None:key.update(status='solver');continue
        m,t=trial;key.update(m)
        if not (m['max_dv']<.00015 and m['max_sd']<2. and m['min_amp']>.35 and m['max_amp']<1.8):
            key.update(status='quality');continue
        # No alternative-template experiment needed on the reserved days.
        b,q=profile_block(h,group,m,t,True,finer=trial)
        bins.append((h,b));key.update(status='ok',error=q['covariance_error'])
    write(args.out/'dispersion.csv',cal);write(args.out/'segments.csv',status)
    if not bins:raise ValueError('No accepted segments')
    rows,V=combine(ids,bins)
    if args.rehearse:
        with open(D/'crires_telluric.csv') as f:ref={(int(r['source']),int(r['h'])):r for r in csv.DictReader(f)}
        order={r['day']:r['ix'] for r in ids}
        errors=[abs(float(ref[order[r['day']],r['h']]['shift'])-r['shift']) for r in cal if 'shift' in r]
        print('Historical calibration differences (km/s)',len(errors),max(errors))
        assert len(errors)>=90 and max(errors)<.001
    write(args.out/'measurements.csv',rows)
    np.save(args.out/'covariance.npy',V)
    print('Historical software rehearsal only.' if args.rehearse else 'Reserved dates extracted.')
    print('Accepted segments',len(bins),'condition number',np.linalg.cond(V))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rehearse',action='store_true');p.add_argument('--out',required=True,type=Path)
    p.add_argument('files',nargs='*',type=Path)
    main(p.parse_args())

