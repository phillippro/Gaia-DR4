"""Aligned aperture diagnostics for HD 72946 and its brighter neighbour.

Use normalized SAP measurements to estimate two source variations only
under an explicit mixing approximation. The two SPOC apertures share
pixels. PDC has already been corrected for dilution and systematic trends.
No flux, period or inferred rotation is used as a prior on an orbit.
"""
import os,sys,hashlib,csv,re,urllib.parse,subprocess
from pathlib import Path
from robust_summary import summary,read,D,group,join
from astropy.io import fits
import numpy as np

F=D/'archive/tess';F.mkdir(exist_ok=True,parents=True)
ID=['468986285','468986279']
TAP='https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY='
ADQL="SELECT DISTINCT obs_collection,obs_id,target_name,instrument_name,dataproduct_type,calib_level,t_min,t_max,t_exptime,s_ra,s_dec FROM ivoa.obscore WHERE obs_collection IN ('TESS','HLSP') AND (s_ra BETWEEN 128.958943 AND 128.966943 AND s_dec BETWEEN 6.618099 AND 6.626099)"
QUERY=TAP+urllib.parse.quote(ADQL,safe='()')
DOWNLOAD='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/'
search='inputs/tess72946_search.csv'
def fetch(url,q):
    if q.is_file():return
    a=q.with_suffix('.part')
    subprocess.run(['curl','-fsSL','--max-time','150','--retry','2',url,'-o',str(a)],check=True)
    a.replace(q)
def checksum(h,data):
    assert 'CHECKSUM' in h.header
    info=h.fileinfo()
    b=memoryview(data)[info['hdrLoc']:info['datLoc']+info['datSpan']]
    assert len(b)%2880==0
    v=int(np.frombuffer(b,dtype='>u4').sum(dtype='u8'))
    while v>0xffffffff:v=(v>>32)+(v&0xffffffff)
    assert v==0xffffffff
def mad(x):
    return 1.4826*np.median(abs(x-np.median(x,axis=0)),axis=0)
def unpack(p,r):
    data=p.read_bytes()
    with fits.open(p,memmap=False) as h:
        for v in h:checksum(v,data)
        head=h[0].header;ext=h[1].header;d=h[1].data;mask=h[2]
        assert str(head['TICID'])==r['target_name']
        np.testing.assert_allclose([head['RA_OBJ'],head['DEC_OBJ']],[float(r['s_ra']),float(r['s_dec'])],atol=1.e-7)
        assert np.allclose([mask.header['CDELT1P'],mask.header['CDELT2P']],1)
        i,j=np.where(mask.data&2)
        pix=set(zip(i+mask.header['CRVAL2P']-mask.header['CRPIX2P']+1,
                    j+mask.header['CRVAL1P']-mask.header['CRPIX1P']+1))
        a=np.stack([d[k].astype(float) for k in ['TIME','SAP_FLUX','PDCSAP_FLUX','POS_CORR1','POS_CORR2',
                           'MOM_CENTR1','MOM_CENTR2','SAP_BKG']],axis=1)
        ok=(d['QUALITY']==0)&np.isfinite(a).all(1)&(a[:,1:3]>0).all(1)
        idx=d['CADENCENO'].astype(np.int64)
        assert np.all(np.diff(idx)>0)
        info=dict(sector=head['SECTOR'],tic=r['target_name'],hd='72946' if r['target_name']==ID[0] else '72945',
            sha256=hashlib.sha256(data).hexdigest(),url=DOWNLOAD+p.name,mast=QUERY,
            crowd=ext['CROWDSAP'],fraction=ext['FLFRCSAP'],tmag=head['TESSMAG'],
            pixels=len(pix),N=len(a),usable=ok.sum(),ra=head['RA_OBJ'],dec=head['DEC_OBJ'])
        return info,a[ok],idx[ok],pix
def assemble(a,b):
    (p,X,u,j),(q,Y,v,k)=a,b
    ind,l,r=np.intersect1d(u,v,return_indices=True,assume_unique=True)
    assert len(ind)>8000 and p['sector']==q['sector']
    x=X[l];y=Y[r];delay=abs(x[:,0]-y[:,0]).max()*86400.
    assert delay<.2
    # Quality filter is symmetric in both stars. Use no frequency or
    # transit ephemeris to choose a datum. Retain observing gaps.
    fl=np.c_[x[:,1:3],y[:,1:3]]
    keep=np.ones(len(fl),dtype=bool)
    for _ in range(2):keep&=(abs(fl-np.median(fl[keep],0))<6.*mad(fl[keep])).all(1)
    f=(fl/np.median(fl[keep],0)-1.)*1000.
    t=x[:,0];idx=np.floor((t-t.min())*24.)
    u=np.c_[t,f,x[:,3:],y[:,3:]]
    bins=[]
    for ix in np.unique(idx):
        mask=keep&(idx==ix)
        if mask.sum()>=8:bins.append([*np.median(u[mask],axis=0),mask.sum()])
    B=np.array(bins);s1,s2=p['crowd'],q['crowd']
    assert s1+s2>1.2
    # The target TIC is the one nearest the host's J2000 position.
    dv=np.array([q['ra']-p['ra'],q['dec']-p['dec']])*[np.cos(np.radians(p['dec'])),1.]
    u=dict(sector=p['sector'],pairs=len(ind),delay_s=delay,used=keep.sum(),N=len(B),time0=B[0,0],time1=B[-1,0],
        crowd1=s1,crowd2=s2,det=s1+s2-1.,sep=3600.*np.linalg.norm(dv),shared=len(j&k),pixels1=len(j),pixels2=len(k),
        sap_r=np.corrcoef(B[:,1],B[:,3])[0,1],pdc_r=np.corrcoef(B[:,2],B[:,4])[0,1])
    return B,u
def fit(t,f,period,Q):
    yy=f-Q@(Q.T@f);v=(yy**2).sum(0)
    ph=(t[None,:]-1500.)*(2.*np.pi/period[:,None])
    X=np.stack((np.cos(ph),np.sin(ph)),axis=2)
    W=X-Q@(Q.T@X);A=W.transpose(0,2,1)
    z=A@yy
    coef=np.linalg.solve(A@W,z)
    gain=(coef*z).sum(1)
    power=gain/v
    assert power.max()<1.00001
    return v,power,np.linalg.norm(coef,axis=1),np.arctan2(coef[:,1],coef[:,0])/(2*np.pi)
def assess(B,info):
    # Leave each 24-hour block out of the trend/pointing fits. This
    # describes predictive dependence, not a causal correction.
    t=B[:,0];y=B[:,[1,2,3,4]];z=B[:,[5,6,10,11]]
    X=np.c_[np.ones(len(t)),(t-t.mean())/np.ptp(t)]
    day=np.floor(t-t[0]).astype(int)
    def resid(exog,flux,out):
        yhat=np.zeros_like(flux)
        if out:
            for k in np.unique(day):
                a=day==k
                yhat[a]=exog[a]@np.linalg.lstsq(exog[~a],flux[~a],rcond=1.e-6)[0]
        else:yhat=exog@np.linalg.lstsq(exog,flux,rcond=1.e-6)[0]
        return flux-yhat
    out=[]
    for kind in ['target','mean','both']:
        w=z[:,:2] if kind=='target' else (.5*(z[:,:2]+z[:,2:]) if kind=='mean' else z)
        W=np.c_[X,w]
        vals=[]
        for held in [False,True]:
            a=resid(X,y,held);b=resid(W,y,held)
            vals.append(1.-(b*b).sum(0)/(a*a).sum(0))
        # A true signal at this period can be partly absorbed by exactly
        # the same correction. The eigenvalues bracket all phases.
        for p in [15.9337,14.29972,13.7,7.96685]:
            phase=2.*np.pi*t/p
            q=np.linalg.qr(resid(X,np.c_[np.cos(phase),np.sin(phase)],False))[0]
            f=resid(W,q,False)
            low,high=np.linalg.eigvalsh(f.T@f)
            for j,label in enumerate(['sap46','pdc46','sap45','pdc45']):
                out.append(dict(sector=info['sector'],method=kind,curve=label,period=p,linear_variance=vals[0][j],
                       predicted_gain=vals[1][j],days=len(np.unique(day)),retained_min=low,retained_max=high))
    return out
def examine(B,info):
    t=B[:,0]
    y=B[:,[1,3]];p=B[:,[2,4]]
    x=np.stack([np.ones(len(t)),(t-t.mean())/np.ptp(t)],axis=1)
    # Independent, phenomenological linear trends per sector and
    # pointings measured by the pipeline for the two targets.
    z=B[:,[5,6,10,11]];z-=np.median(z,axis=0)
    z/=np.maximum(.001,mad(z));z=np.clip(z,-6,6)
    # Vary both unknown flux fractions, with no re-use of aperture
    # amplitudes as an independent estimated dilution constraint.
    cols=['sap46','sap45','pdc46','pdc45']
    curves=[y,p]
    for a,b,tag in [(0.,0.,'deblend'),(.05,.05,'high'),(-.05,-.05,'low'),(.05,-.05,'up'),(-.05,.05,'down')]:
        m=info['crowd1']+a;n=info['crowd2']+b
        A=np.array([[m,1.-m],[1.-n,n]])
        curves.append(np.linalg.solve(A,y.T).T)
        cols+=['%s46'%tag,'%s45'%tag]
    curves.extend((B[:,[7,8]]-np.median(B[:,[7,8]],axis=0),B[:,9:10]-np.median(B[:,9:10])))
    cols+=['moment_col','moment_row','background']
    F=np.column_stack(curves)
    chosen=[14.29972,15.9337,13.7,7.14986,7.96685]
    P=np.r_[1./np.linspace(1./20.,1./1.,1450),chosen]
    out=[]
    for method,X in [('linear',x),('pointing',np.c_[x,z]),('constant',x[:,:1])]:
        q,d,v=np.linalg.svd(X,full_matrices=False)
        Q=q[:,d>d[0]*1.e-7]
        vals,S,K,C=fit(t,F,P,Q)
        for j,k in enumerate(cols):
            i=np.argmax(S[:-len(chosen),j])
            common=dict(sector=info['sector'],method=method,curve=k,N=len(t),df=Q.shape[1],rms=np.sqrt(vals[j]/len(t)),
                        best=P[i],best_power=S[i,j],best_amp=K[i,j])
            for z,a in enumerate(chosen):
                l=z-len(chosen)
                out.append(dict(common,period=a,power=S[l,j],amp=K[l,j],phase=C[l,j],
                                cycles=np.ptp(t)/a))
    return out
def main():
    if '--fetch' in sys.argv:fetch(QUERY,D/search)
    pairs={};sources=[]
    for r in read(search):
        obs=r['obs_id']
        if r['obs_collection']!='TESS' or r['target_name'] not in ID or not obs.endswith('-s'):continue
        if int(obs.split('-')[1][1:]) not in [7,34,61,72,88]:continue
        p=F/(obs+'_lc.fits')
        if '--fetch' in sys.argv:fetch(DOWNLOAD+p.name,p)
        x=unpack(p,r);a=x[0]
        sources.append(a);pairs[a['sector'],a['tic']]=x
    assert len(pairs)==len(sources)==10
    tests=[];data=[];meta=[];cal=[]
    keys='time sap46 pdc46 sap45 pdc45 x46 y46 col46 row46 bkg46 x45 y45 col45 row45 bkg45 count'.split()
    for k in (7,34,61,72,88):
        b,q=assemble(*(pairs[k,i] for i in ID))
        meta.append(q)
        tests.extend(examine(b,q))
        cal.extend(assess(b,q))
        data.extend(dict(sector=k,**dict(zip(keys,t))) for t in b)
        print(k,round(q['sep'],2),q['shared'],q['pixels1'],round(q['pdc_r'],2),
             [(r['curve'],round(r['best'],2),round(r['power'],2),round(r['amp'],3)) for r in tests if
              r['sector']==k and r['method']=='linear' and r['period']==15.9337 and
              r['curve'] in ('sap46','pdc46','pdc45','deblend46','deblend45')])
    summary('tess72946_inputs',sources);summary('tess72946_apertures',meta)
    summary('tess72946_pointing',cal)
    summary('tess72946_series',data);summary('tess72946_periods',tests)
if __name__=='__main__':main()
