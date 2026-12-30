"""CORALIE Legacy DR1. Check an OBJECT,DARK exposure against simultaneous FP spectra.
From evidence-survey run python3 scripts/coralie137.py <cache> [--download].
No change is made to the release or the input velocities. Compare S2D solutions
at identical order and pixel after removing the pipeline BERV factor. The paired
measurements are sensitivity checks using the same photons as the CCF.
"""
import csv,io,hashlib,sys,tarfile,subprocess,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from astropy.io import fits
root=Path(__file__).resolve().parents[1]
P=root/'provenance/coralie13724'
C=299792458.
cache=Path(sys.argv[1]);cache.mkdir(exist_ok=True,parents=True)
STARS=('841','891','976','152')
FP=('971','994','999','979')
rows=[];manifest=[]
def save(file,rows):
    with file.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        writer.writeheader();writer.writerows(rows)
def header(file):
    s=file.read_bytes()
    j=next(i for i in range(0,len(s),80) if s[i:i+80]==b'END'+b' '*77)
    b=s[:(1+j//2880)*2880]
    a=int(np.frombuffer(b,dtype='>u4').sum(dtype=np.uint64))
    while a>>32:a=(a&0xffffffff)+(a>>32)
    assert a==0xffffffff and len(b)%2880==0
    return fits.Header.fromstring(b),hashlib.sha256(b).hexdigest()
with (root.parent/'multi-host/input/source/13724_coralie.csv').open() as f:
    src={r['product']:r for r in csv.DictReader(f)}
def file_for(j,kind,name):
    url,length,=[(v[1],int(v[7])) for v in links[j] if v[9]==kind][0]
    assert url.startswith('https://dataportal.eso.org/dataPortal/file/ADP.')
    path=cache/name
    if not path.is_file() and '--download' in sys.argv:
        subprocess.run(['curl','-fL','--retry','2','-o',str(path)+'.part',url],check=True)
        Path(str(path)+'.part').rename(path)
    b=path.read_bytes()
    assert len(b)==length,(len(b),length)
    if name.endswith('.tar'):
        with tarfile.open(fileobj=io.BytesIO(b)) as t:
            member,=[m for m in t if m.name.endswith('S2D_A.fits') and m.isfile()]
            data=t.extractfile(member).read()
            mem=member.name
    else:data=b;mem=''
    f=fits.open(io.BytesIO(data))
    for hd in f:
        assert hd.verify_checksum()==hd.verify_datasum()==1,(j,name,hd.name)
    manifest.append(dict(ref=j,header=products[j],type=kind,local=name,url=url,bytes=length,sha256=hashlib.sha256(b).hexdigest(),
                         member=mem,checked_hdus=len(f),data_sha256=hashlib.sha256(data).hexdigest()))
    assert f[0].header['DATE-OBS']==headers[j]['DATE-OBS']
    return f
headers={};products={};links={};exposures={};obs={};drv={};bary={}
for f in sorted(P.glob('ADP*.hdr')):
    j=f.stem.split('.')[-1];h,digest=header(f)
    assert j not in headers and h['ARCFILE']==f.stem+'.fits'
    headers[j]=h;products[j]=f.stem
    if h['OBJECT']=='HD13724':
        assert digest==src[f.stem]['sha256']
        assert abs(h['ESO QC CCF RV']*1.e3-float(src[f.stem]['rv']))<1.e-6
    exposures[j]=h['MJD-OBS']+h['EXPTIME']/172800.
    rows.append(dict(id=j,product=f.stem,object=h['OBJECT'],type=h['ESO DPR TYPE'],date=h['DATE-OBS'],mid_mjd=exposures[j],
       exposure_s=h['EXPTIME'],rv=h['ESO QC CCF RV']*1.e3,sigma=h['ESO QC CCF RV ERROR']*1.e3,science=h.get('ESO QC SCIRED CHECK'),
       drift_check=h.get('ESO QC SCIRED DRIFT CHECK'),qc_mean=h.get('ESO QC DRIFT DET0 MEAN'),sha256_primary=digest))
save(P/'night_headers.csv',sorted(rows,key=lambda r:r['mid_mjd']))
for j in STARS+FP:
    h=headers[j]
    links[j]=[[e.text or '' for e in v] for v in ET.parse(P/f'dl_{j}.xml').findall('.//{*}TR')]
    if j in STARS:
        with file_for(j,'SCIENCE.SPECTRUM',products[j]+'.fits') as y:
            assert header(cache/(products[j]+'.fits'))[1]==src[products[j]]['sha256']
    if j in FP:
        assert h['ESO DPR TYPE']=='OBJECT,FP' and h['ESO QC SCIRED DRIFT CHECK']==1
        with file_for(j,'ANCILLARY.DRIFT',j+'.fits') as z:
            drv[j]=z[1].data.astype(float)
    if j=='976':
        assert h['ESO DPR TYPE']=='OBJECT,DARK' and 'ESO QC SCIRED DRIFT CHECK' not in h
        assert not any(x[9]=='ANCILLARY.DRIFT' for x in links[j])
    with file_for(j,'ANCILLARY.2DECHELLE.TAR',j+'.tar') as z:
        assert z[0].header['OBJECT']==h['OBJECT']
        w,a,e,q=[z[k].data.astype(float) for k in ('WAVEDATA_VAC_BARY','SCIDATA','ERRDATA','QUALDATA')]
        assert w.shape==(69,1970) and np.all(np.diff(w)>0)
        bary[j]=w/h['ESO QC BERV FACTOR']
        obs[j]=(w,a,e,q)
    print(j,h['OBJECT'],len(manifest),flush=True)
save(P/'products.csv',manifest)
# Approximate local Doppler information, evaluated on the dark-frame spectrum alone.
def norm(f):
    return gaussian_filter1d(f,25.,axis=-1,mode='nearest')
w,a,e,q=obs['976'];sm=norm(a)
sensitivity=np.gradient(gaussian_filter1d(a/sm,.7),axis=1)/(C*np.gradient(np.log(w),axis=1))
ok=(q==0)&(w>4600.)&(w<5800.)&(abs(w-5579.)>5.)&(a>0)&(e>0)&(a/sm<1.5)
ok[:,:24]=False;ok[:,-24:]=False
I=np.where(ok,(sensitivity*sm/e)**2,0.)
I=np.minimum(I,np.percentile(I[ok],99.8));I/=np.sum(I)
offset={};drifts=[]
for j in FP:
    dv=C*np.log(bary['976']/bary[j])
    offset[j]=dv
    est=drv[j]*C/bary[j][:drv[j].shape[0]]
    assert abs(np.median(est)-headers[j]['ESO QC DRIFT DET0 MEAN'])<.05
    drifts.append(dict(id=j,object=headers[j]['OBJECT'],delta_min=(exposures[j]-exposures['976'])*1440,
       header_value=headers[j]['ESO QC DRIFT DET0 MEAN'],cD_over_lambda=np.median(est),median=np.median(dv),
       low=np.percentile(dv,16),high=np.percentile(dv,84),weighted=np.sum(dv*I)))
save(root/'results/coralie_field.csv',drifts)
lag=(exposures['976']-exposures['971'])/(exposures['994']-exposures['971'])
assert 0<lag<1
shift=(1.-lag)*offset['971']+lag*offset['994']
print('median',np.median(shift),'weighted',np.sum(I*shift),'lag',lag)
def series(j,order,correct,inj):
    W,A,E,Q=[a[order] for a in obs[j]]
    x=C*np.log(W/5000.)
    if j=='976' and correct:x-=shift[order]
    S=norm(A)
    valid=(Q==0.)&(S>0)&(E>0)&np.isfinite(A+E)
    assert valid.all()
    f=np.clip(A/S-1.,-.97,.65)
    return x+inj,f,E/S
def differential(x,y,f,g,e,h,lo,hi):
    # Correlate on the native samples. A kernel wider than a pixel
    # suppresses aliasing. A cross product has no additive single-spectrum
    # noise variance. Derivatives of an interpolated noisy template can
    # otherwise be correlated with its own residual.
    a=max(x[24],y[24],C*np.log(lo/5000.));b=min(x[-24],y[-24],C*np.log(hi/5000.))
    if b-a<520.*np.median(np.diff(x)):return
    def ap(z):
        edge=np.minimum(z-a,b-z)
        dist=np.minimum(edge,abs(z-C*np.log(5579./5000.))-C*5./5579.)
        return np.sin(.5*np.pi*np.clip(dist/80000.,0.,1.))**2
    sigma=1.22*max(np.percentile(np.diff(x),99),np.percentile(np.diff(y),99))
    i=np.flatnonzero(ap(x)>0.)
    j=np.searchsorted(y,x[i])[:,None]+np.arange(-13,13)
    assert j.min()>=0 and j.max()<len(y)
    delta=x[i,None]-y[j]
    ff=f*ap(x)*np.gradient(x);gg=g*ap(y)*np.gradient(y)
    fg=ff[i,None]*gg[j]
    dv=0.
    for _ in range(5):
        u=(delta-dv)/sigma
        kernel=fg*np.exp(-.5*u**2)
        curvature=np.sum(kernel*(1.-u**2))
        assert curvature>0
        dv+=sigma*np.sum(kernel*u)/curvature
    weight=curvature/sigma**2/np.median((e**2+h**2)[i])
    return dv,weight,len(i)
def pair(j,k,correct,inj,lo,hi):
    stats=[]
    for r in range(69):
        if w[r,-1]<lo or w[r,0]>hi:continue
        x,f,e=series(j,r,correct,inj);y,g,h=series(k,r,correct,0.)
        out=differential(x,y,f,g,e,h,lo,hi)
        if not out:continue
        dv,info,n=out
        stats.append(dict(first=j,second=k,order=r,range=int(lo),correction=correct,inject=inj,
                          velocity=dv,information=info,pixels=n))
    return stats
# Known line shifts on the actual pixel grids. Shifting spectral features
# is distinct from relabeling wavelengths on a fixed pair of observations.
test=[]
for j in ('841','891','152'):
    for r in (24,33,43):
        x,f,e=series('976',r,0,0.);y,g,h=series(j,r,0,0.)
        loc=np.linspace(x[180],x[-180],24)
        def template(z):return -.25*np.exp(-.5*((z[:,None]-loc)/3350.)**2).sum(axis=1)
        for true in (-90.,0.,70.,120.):
            out=differential(x,y,template(x-true),template(y),e,h,3800.,6900.)
            test.append(dict(first='976',second=j,order=r,expected=true,measured=out[0],error=out[0]-true))
save(P/'native_shift_check.csv',test)
print('max native error',max(abs(z['error']) for z in test))
assert max(abs(z['error']) for z in test)<.5

allrows=[];summary=[]
for j,k in [('976','841'),('976','891'),('976','152'),('891','841'),('152','891'),('152','841')]:
    for lo,hi in [(4600.,5800.),(4100.,4600.),(4600.,5100.),(5100.,5800.)]:
        for corrected,inj in [(0,0.)]+([(1,0.),(1,100.)] if j=='976' else []):
            orders=pair(j,k,corrected,inj,lo,hi);allrows.extend(orders)
            b=np.array([o['velocity'] for o in orders])
            g=np.array([o['information'] for o in orders]);g/=g.sum()
            avg=b@g
            loo=(avg-g*b)/(1.-g)
            jack=np.sqrt((len(loo)-1)*np.var(loo))
            summary.append(dict(first=j,second=k,orders=len(b),lo=lo,hi=hi,corrected=corrected,inject=inj,
               mean=avg,median=np.median(b),jackknife=jack,ccf=1000.*(headers[j]['ESO QC CCF RV']-headers[k]['ESO QC CCF RV'])))
            if inj:assert abs(avg-summary[-2]['mean']-inj)<1.5,(j,k,lo,hi,avg,summary[-2])
            if (lo,hi)==(4600.,5800.):print(j,k,corrected,inj,round(avg,2),round(jack,2))
save(root/'results/coralie_spectra.csv',summary)
save(P/'paired_orders.csv',allrows)
def interp(vals):
    t=[exposures[j] for j in ('891','152')]
    return np.interp(exposures['976'],t,vals)
diff=float(headers['976']['ESO QC CCF RV']-interp([headers[j]['ESO QC CCF RV'] for j in ['891','152']]))*1000.
def relative(corr):
    return interp([next(o['mean'] for o in summary if o['lo']==4600 and o['hi']==5800 and o['first']=='976' and
             o['second']==j and o['corrected']==corr and not o['inject']) for j in ('891','152')])
row=dict(star='HD13724',epoch=products['976'],t=exposures['976'],rv=float(src[products['976']]['rv']),
         error=float(src[products['976']]['error']),fraction=lag,sub_median=np.median(shift),sub_weighted=np.sum(I*shift),
         differential=relative(0),after=relative(1),ccf_original=diff,ccf_after=diff-np.sum(I*shift),reference_uncertainty=20.)
print(row)
save(root/'inputs/coralie_delta.csv',[row])
