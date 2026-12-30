"""Photometric checks on the primary in G 210-26. Do not use a single
rotation period or an assumed activity lifetime as a mass prior on B.

Per-sector normalized TESS simple-aperture measurements and the delivered
PDCSAP flux are parallel checks. Each covers approximately one month.
"""
from pathlib import Path
import numpy as np
import csv,glob,hashlib

D=Path(__file__).resolve().parent;F=D/'data';Q=D/'input';R=D.parent/'results'
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
def save(p,rows):
    with open(p,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
def c(r,n):return np.array([float(j[n]) for j in r])
def mad(x):return 1.4826*np.nanmedian(np.abs(x-np.nanmedian(x)))
def clean(a):
    m=np.isfinite(a)
    for k in range(2):
        m&=(abs(a-np.nanmedian(a[m]))<=5*mad(a[m]))
    return m
def binning(t,y,f):
    # Equal weight per occupied 1-hour bin. A large number of individual
    # cadences does not equate to independent stellar or instrumental noise.
    bins=np.floor((t-t.min())*24).astype(int)
    out=[]
    for k in np.unique(bins):
        idx=bins==k
        if idx.sum()<8:continue
        out.append([np.median(t[idx]),np.median(y[idx]),np.median(f[idx]),idx.sum(),mad(y[idx])])
    return np.array(out)
def tdata():
    from astropy.io import fits
    table=[];values=[]
    for p in sorted(F.glob('tess*-0000000406484174-*-s_lc.fits')):
        data=p.read_bytes()
        with fits.open(p) as h:
            d=h[1].data;sector=int(h[0].header['SECTOR'])
            assert h[0].header['TICID']==406484174
            assert p.stem[:-3] in [r['obs_id'] for r in read(F/'g210_tess.csv')]
            for part in h:
                # These HDUs omit DATASUM. Verify directly over the original
                # header and data, retaining the standard FITS padding.
                assert 'CHECKSUM' in part.header
                info=part.fileinfo()
                b=data[info['hdrLoc']:info['datLoc']+info['datSpan']]
                assert len(b)%2880==0
                value=int(np.frombuffer(b,dtype='>u4').sum(dtype='u8'))
                while value>0xffffffff:value=(value>>32)+(value&0xffffffff)
                assert value==0xffffffff,(p,part.name,hex(value))
            t=d['TIME'].astype(float)
            f=d['SAP_FLUX'].astype(float)
            g=d['PDCSAP_FLUX'].astype(float)
            cut=(d['QUALITY']==0)&np.isfinite(t+f+g)&(f>0.)&(g>0.)
            m=np.zeros(len(cut),bool);m[cut]=clean(f[cut])&clean(g[cut])
            b=binning(t[m],1000.*(g[m]/np.median(g[m])-1.),1000.*(f[m]/np.median(f[m])-1.))
            for tt,a,v,n,s in b:
                values.append(dict(sector=sector,btjd=tt,pdc_ppt=a,sap_ppt=v,cadences=int(n),mad_ppt=s))
            table.append(dict(sector=sector,uri='mast:TESS/product/'+p.name,tic=406484174,
                         n=len(d),quality0=sum(cut),accepted=sum(m),bins=len(b),span=np.ptp(b[:,0]),
                         start=b[0,0],end=b[-1,0],crowding=h[1].header['CROWDSAP'],
                         checksum='verified',pdc_mad=mad(b[:,1]),sap_mad=mad(b[:,2]),sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    assert [r['sector'] for r in table]==[14,15,41,55,81,82]
    save(R/'g210_tess_inputs.csv',table)
    save(Q/'g210_photometry.csv',values)
def clips():
    cols='best_rotation_period best_rotation_period_error best_rotation_period_fap num_valid_segments num_segments mean_fit_amplitude'.split()
    n={r[s+'_id']:r['key']+s.upper() for r in read(D/'targets.csv') for s in ('a','b')}
    tab=[dict(body=n[r['source_id']],source_id=r['source_id'],**{k:r[k] for k in cols}) for r in read(F/'rotation_modulation.csv')]
    save(R/'paired_rotation.csv',tab)
    return next(r for r in tab if r['body']=='g210A')
def block(t,g,order=0):
    a=(g[:,None]==np.unique(g)).astype(float)
    x=t-a@((a.T@t)/a.sum(axis=0))
    return np.hstack([a*x[:,None]**k for k in range(order+1)])
def sets():
    obs=read(Q/'g210_photometry.csv')
    s=c(obs,'sector')
    t=c(obs,'btjd')
    for name in ['pdc','sap']:
        y=c(obs,name+'_ppt')
        for unit in [[14],[15],[14,15],[41],[55],[81],[82],[81,82]]:
            sel=np.isin(s,unit)
            for order in [0,1]:
                yield name+'_'+str(unit[0])+('_pair' if len(unit)>1 else ''),order,t[sel],y[sel],block(t[sel],s[sel],order)
    for h in ['A','B']:
        d=[k for k in read(Q/'g210.csv') if k['mode']=='standard' and k['body']==h]
        for k in ('g_mag','rp_mag','bp_mag'):
            if h=='B' and k=='bp_mag':continue
            t0=c(d,'day')-1802.5
            y=c(d,k);i=clean(y);t=t0[i];y= -1000*(y[i]-np.median(y[i]))
            th=np.arctan2(c(d,'u')[i],c(d,'v')[i])
            base=np.ones((len(t),1))
            extra=np.column_stack([a(n*th) for n in [1,2,3,4,5] for a in (np.sin,np.cos)])
            for order,A in enumerate([base,np.column_stack([base,extra])]):
                yield 'Gaia_'+h+'_'+k.split('_')[0],order,t,y,A
    d=read(F/'g210_ztf.csv')
    for k in ('zg','zr'):
        z=[r for r in d if r['filtercode']==k and int(r['catflags'])==0 and abs(float(r['sharp']))<1.]
        if len(z)<8:continue
        y=c(z,'mag');i=clean(y)
        t=c(z,'hjd')[i]-2457000.
        yield k,0,t,-1000*(y[i]-np.median(y[i])),np.ones((sum(i),1))
    rv=[r for r in read(Q/'stellar_rv.csv') if r['key']=='g210' and r['rv_outlier']=='no' and r['rv_validity_flag']=='true']
    assert len(rv)==117
    x=c(rv,'rv_kms');m=clean(x)
    yield 'RVS_A',0,c(rv,'bjd_tcb')[m]-2457000.,x[m]-np.median(x[m]),np.ones((sum(m),1))
def power(t,y,X,f):
    # Project both data and the harmonic columns off the nuisance model.
    X=np.linalg.qr(X)[0];r=y-X@(X.T@y)
    scores=[];params=[]
    for k in range(0,len(f),512):
        a=2*np.pi*(t[:,None]-np.min(t))*f[None,k:k+512]
        u=np.sin(a);v=np.cos(a)
        u-=X@(X.T@u);v-=X@(X.T@v)
        Z=np.stack([u.T,v.T],axis=1);p=Z@r
        b=np.linalg.solve(Z@Z.transpose(0,2,1),p[:,:,None])[:,:,0]
        scores.append(np.sum(b*p,axis=1)/(r@r));params.append(np.linalg.norm(b,axis=1))
    return np.concatenate(scores),np.concatenate(params)
def scans():
    rot=clips();P=float(rot['best_rotation_period'])
    grid=np.linspace(1./70.,1./.17,130001)
    rows=[];curves=[]
    for label,k,t,y,X in sets():
        is_tess=label.startswith(('pdc','sap'))
        f=np.linspace(1./70.,1./.17,5901) if is_tess else grid
        p,a=power(t,y,X,f)
        hz,hamp=power(t,y,X,1./np.array([P,P/2,2.05286]))
        for j in range(51,len(f),501):
            def rss(A):return np.linalg.norm(y-A@np.linalg.lstsq(A,y,rcond=None)[0])**2
            th=2*np.pi*f[j]*t
            A=np.column_stack((X,np.cos(th),np.sin(th)))
            np.testing.assert_allclose(p[j],1.-rss(A)/rss(X),atol=1.e-7,rtol=1.e-6)
        z=dict(series=label,order=k,n=len(t),span=np.ptp(t),scatter=mad(y),period=P,p_P=hz[0],
               amp_P=hamp[0],p_half=hz[1],p_2053=hz[2])
        for key,l,h in [('fast',.17,10.),('slow',10.,70.),('local',26.,39.),('short',1.9,2.2)]:
            j=np.argmax(np.where((f>=1./h)&(f<=1./l),p,-1))
            z['period_'+key]=1./f[j];z['power_'+key]=p[j];z['amp_'+key]=a[j]
        rows.append(z)
        if (is_tess and ('pair' in label or label.endswith(('41','55')))) or (not is_tess and k==0):
            x=np.geomspace(.17,65.,1801)
            c0=np.interp(1./x,f,p)
            curves.append((label+'_'+str(k),c0))
    save(R/'g210_rotation.csv',rows)
    save(R/'g210_periods.csv',[dict(P=p,**{n:a[i] for n,a in curves}) for i,p in enumerate(x)])
if __name__=='__main__':
    import sys
    if sys.argv[1]=='prepare':tdata()
    if sys.argv[1]=='scan':scans()
