"""Calibrate the cross-survey optical shifts with repeat observations.

Apply the match, class, and wavelength conventions before comparing
velocities. Spectroscopic identifiers and bestObjID stay as strings
because they cannot be represented as doubles.
"""
from sloan_data import *
from itertools import product
from scipy.optimize import brentq
def valid(r):
    return (r['class']=='STAR' and r['zWarning']=='0'and r['bestObjID']!='0'
      and abs(C*float(r['z']))<300. and 0.<C*float(r['zErr'])<60. and float(r['snMedian'])>=.5)
def kind(r):
    return r['instrument']+'_'+r['subclass']
def visit(r):return 'spec-%04d-%s-%04d.fits'%(int(r['plate']),r['mjd'],int(r['fiberID']))
def checkfile(r):
    f=ROOT/visit(r)
    with fits.open(f)as H:
        H.verify('exception')
        h=H[0].header;x=H[2].data[0]
        assert str(x['SPECOBJID']).strip()==r['specObjID']
        assert int(h['MJD'])==int(r['mjd'])and int(h['FIBERID'])==int(r['fiberID'])and int(h['PLATEID'])==int(r['plate'])
        assert x['SUBCLASS'].strip()==r['subclass']
        assert abs(x['Z']-float(r['z']))<1.e-9 and abs(x['Z_ERR']-float(r['zErr']))<1.e-9
        d=H[1].data
        red=(d['loglam']>np.log10(7000.))&(d['loglam']<np.log10(9000.))&(d['ivar']>0.)
        return dict(file=f.name,mjds=h['MJDLIST'],nexp=h['NEXP'],seconds=h['EXPTIME'],helio=h['HELIO_RV'],
              red=np.median(d['flux'][red]*np.sqrt(d['ivar'][red])),npix=len(d))
def delta(a,b):
    z=C*(float(b['z'])-float(a['z']))
    e=C*np.hypot(float(a['zErr']),float(b['zErr']))
    return z,e
def dist(a,b):
    return np.hypot((float(b['ra'])-float(a['ra']))*np.cos(np.deg2rad(float(a['dec']))),float(b['dec'])-float(a['dec']))*3600.
def pair(a,b):
    q,r=delta(a,b)
    return dict(template0=kind(a),template1=kind(b),spec0=a['specObjID'],spec1=b['specObjID'],t0=a['mjd'],t1=b['mjd'],
      sn0=float(a['snMedian']),sn1=float(b['snMedian']),angle=dist(a,b),delta=q,sigma=r)
def generate():
    paths=rd(ROOT/'optical_urls.csv')
    assert len(paths)==16
    summary('op_files',[dict(**r,bytes=(ROOT/r['file']).stat().st_size,
        sha256=hashlib.sha256((ROOT/r['file']).read_bytes()).hexdigest())for r in paths])
    targets=[r for r in rd(OUT/'sdss_optical_field.csv') if r['unflagged']=='1']
    assert len(targets)==15
    allstars=rows('opfield69')
    assert len(allstars)==len({r['specObjID']for r in allstars})==24487
    m={r['specObjID']:r for r in allstars}
    by=defaultdict(list);spec=[];v=[]
    for t in targets:
        e=m[t['specObjID']]
        assert all(e[k]==t[k] for k in e if k!='bestObjID')
        assert t['side']=='B'
        z=dict(**t,bestObjID=e['bestObjID'],**checkfile(t))
        spec.append(z);by[t['key']].append(z)
    summary('op_checks',spec)
    ids=set(r['bestObjID']for r in spec)
    assert '0' in ids
    groups=defaultdict(list)
    for r in allstars:
        if r['bestObjID']not in ids and valid(r):groups[r['bestObjID']].append(r)
    pairs=defaultdict(dict)
    for k,g in by.items():
        g.sort(key=lambda x:int(x['mjd']))
        for i,j in combinations(range(len(g)),2):
            a,b=g[i],g[j]
            lab=(kind(a),kind(b))
            pairs[lab]
            v.append(dict(key=k,i=i,j=j,**pair(a,b)))
    assert len(v)==7
    for id,g in groups.items():
        for a,b in combinations(sorted(g,key=lambda r:int(r['mjd'])),2):
            if a['mjd']==b['mjd']:continue
            lab=(kind(a),kind(b))
            if lab not in pairs or dist(a,b)>2.:continue
            # Select once per control object and template pair. Prefer
            # high signal-to-noise, with date and visit IDs as tie-breaks.
            q=pair(a,b)
            prior=pairs[lab].get(id)
            rule=lambda r:(min(r['sn0'],r['sn1']),r['t0'],r['t1'],r['spec0'],r['spec1'])
            if prior is None or rule(q)>rule(prior):pairs[lab][id]=q
    records=[];comp=[];models={}
    for lab,g in pairs.items():
        records.extend(dict(bestObjID=k,**r)for k,r in g.items())
        t=list(g.values());print('control',lab,len(t),flush=True)
        for sub in ('all','faint','precise','close'):
            e=[r for r in t if (sub=='all'or sub=='faint' and max(r['sn0'],r['sn1'])<5.
               or sub=='precise'and r['sigma']<15. or sub=='close'and r['angle']<.8)]
            if len(e)<10:continue
            y,s=np.array([(r['delta'],r['sigma'])for r in e]).T
            loc=np.median(y);dev=abs(y-loc)
            rng=np.random.default_rng(427517)
            z=np.median(y[rng.integers(len(e),size=(4096,len(e)))],axis=1)
            error0=z.std(ddof=1)
            fun=lambda a:1.4826*np.median(dev/np.hypot(s,np.sqrt(2.)*a))-1.
            extra=0. if fun(0.)<=0. else brentq(fun,0.,500.)
            Q=abs(y-loc)/np.sqrt(s*s+2.*extra**2)
            d=dict(template0=lab[0],template1=lab[1],sample=sub,systems=len(e),median=loc,
                  lo=np.quantile(z,.025),hi=np.quantile(z,.975),se=error0,mad=1.4826*np.median(dev),
                  formal=np.median(s),per_visit=extra,ratio=fun(0.)+1.,outside2=np.mean(Q>2.))
            comp.append(d)
            if sub=='all':
                models[lab]=d
                for r in v:
                    if (r['template0'],r['template1'])!=lab:continue
                    # Same template and instrument have no directed bias.
                    same=lab[0]==lab[1]
                    m=0. if same else loc
                    q=r['delta']-m;se=np.sqrt(r['sigma']**2+2*extra**2+(0. if same else error0**2))
                    r.update(offset=m,corrected=q,sigma_cal=se,X=q/se,controls=len(e),
                             rank=(1.+sum(abs(y-loc)>=abs(q)))/(1.+len(e)))
    summary('op_pairs',v);summary('op_control',records);summary('op_scatter',comp)
    calibration=[];modelrows=[]
    # In the one three-epoch series fit two distinct scatter amplitudes
    # so the calibrated covariance need not be diagonal after differencing.
    for k,g in by.items():
        if len(g)<2:continue
        n=len(g);b=[t for t in v if t['key']==k]
        ref=models[(kind(g[0]),kind(g[1]))]
        means=np.array([float(r['velocity'])for r in g])
        noise=np.array([float(r['formal'])for r in g])
        primary=kind(g[0])!=kind(g[1])
        corr=np.array([float(kind(t)!=kind(g[0]))for t in g])
        offset=corr*ref['median']
        extra=np.full(n,ref['per_visit'])
        if n==3:
            q=models[kind(g[1]),kind(g[2])]['per_visit']
            extra[1:]=q
            extra[0]=np.sqrt(max(0.,2.*ref['per_visit']**2-q*q))
        cv=np.diag(noise**2+extra**2)+np.outer(corr,corr)*ref['se']**2
        for r in b:
            i,j=r['i'],r['j']
            assert abs(r['corrected']-(means[j]-means[i]-offset[j]+offset[i]))<1.e-6
            assert abs(r['sigma_cal']**2-(cv[i,i]+cv[j,j]-2.*cv[i,j]))<1.e-5
        for i,e in enumerate(g):
            calibration.append(dict(key=k,i=i,spec=e['specObjID'],plate=e['plate'],mjd=e['mjd'],mjds=e['mjds'],
                 template=kind(e),velocity=means[i],formal=noise[i],zero=offset[i],calibrated=means[i]-offset[i],
                 added=extra[i],common=corr[i]*ref['se'],cross=int(primary)))
        for method,y,C0 in [('cal',means-offset,cv),('formal',means,np.diag(noise**2)),
                       ('split',means-offset,cv),('twice',means-offset,cv*4.)]:
            R=np.eye(n)[1:]-np.eye(n)[0]
            if method=='split'and primary:R=np.eye(n)[2:]-np.eye(n)[1]
            Q=R.T@np.linalg.inv(R@C0@R.T)@R
            far=np.sqrt(y@Q@y)
            corners=np.array(list(product([-1.,1.],repeat=n)))
            cap=np.sqrt(np.max(np.sum((corners@Q)*corners,axis=1)))
            modelrows.append(dict(key=k,method=method,n=n,dof=len(R),norm=far,cap=cap,low=float(np.min(np.linalg.eigvalsh(Q)))))
    summary('op_calibration',calibration);summary('op_weight',modelrows)
if __name__=='__main__':generate()
