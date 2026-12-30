"""Product checks and preparation for HIP 54597 (TESS) and EPIC 211432321 (K2)."""
from us_k2 import *
from xml.etree import ElementTree as et
T0=P/'trio';DATA=D/'surveys'
LABEL={'w14':['5452634262730082176','5452634194009210112','5452634262730081792','5452634228370371584'],
       'w32':['602033301117138560','602033399901490560','602033301117138432']}
def archive():
    X=[]
    for r in rd(DATA/'astro_w14_32.csv'):
        u=r['access_url']
        if r['obs_collection']=='TESS'and r['target_name']=='20375215':
            if u.endswith('_lc.fits'):X.extend([u,u.replace('_lc.fits','_tp.fits')])
            if u.endswith(('_dvr.xml','_dvt.fits')):X.append(u)
        elif r['obs_collection']=='K2'and r['target_name']=='ktwo211432321'and u.endswith(('_llc.fits','_lpd-targ.fits.gz')):X.append(u)
    assert len(X)==20==len(set(X)),len(X)
    return {u.split('/')[-1]:u for u in X}
def verify(p,h):
    checked=0
    for q in h:
        if 'CHECKSUM'in q.header:
            if 'DATASUM'in q.header:assert q.verify_datasum()and q.verify_checksum(),p
            else:assert rawcheck(p,q),p
            checked+=1
        else:
            assert p.name.endswith('_dvt.fits')or q.header.get('NAXIS2')==0
    return checked
def digest(p,u,n):
    return dict(file=p.name,url=u,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size,verified=n)
def projections(k,t):
    names=LABEL[k]
    src={r['source_id']:r for r in rd(D/'field'/('n14sky.csv'if k=='w14'else 'w32stars.csv'))}
    src.update({r['source_id']:r for r in rd(D/'gaia.csv')if r['source_id']in names and r['source_id']not in src})
    out=[]
    for sid in names:
        a=src[sid];ra=float(a['ra']);dec=float(a['dec'])
        yr=(np.median(t)-2451545.)/365.25+2000.-2017.5
        pmx,pmy=float(a['pmra']or 0),float(a['pmdec']or 0)
        if k=='w14'and sid==names[0]:pmx,pmy=-9.948,-74.913
        c=np.cos(np.radians(dec))
        ra+=pmx*yr/(c*3.6e6);dec+=pmy*yr/3.6e6
        out.append([ra,dec])
    return np.array(out)
def dv(name,root,U,info):
    p=root/name;x=et.parse(p)
    z=x.find('.//{*}planetResults')
    assert x.getroot().get('ticId')=='20375215'and x.getroot().get('planetCandidateCount')=='1' and z.get('toiId')==(None if 's0065'in name else '6709.01')
    r={'version':int(name.split('-s00')[2][:2])}
    for q in z.find('{*}allTransitsFit').iter():
        if q.get('name')in ['orbitalPeriodDays','transitDepthPpm','transitDurationHours','transitEpochBtjd','transitIngressTimeHours']:
            k=q.get('name')
            r[k]=q.get('value');r['e_'+k]=q.get('uncertainty')
    for q in z.iter():
        if q.tag.split('}')[-1]in ['msTicCentroidOffsets','msControlCentroidOffsets','jointTicCentroidOffsets']:
            for i in q:
                lab=q.tag.split('}')[-1].split('Centroid')[0]+'_'+i.tag.split('}')[-1]
                r[lab]=i.get('value');r['se_'+lab]=i.get('uncertainty')
    info.append(digest(p,U[name],''))
    s=name.replace('_dvr.xml','_dvt.fits');p=root/s
    with fits.open(p)as h:
        # Both archival DVT primary headers sum to 0x01000000. Do not
        # use their data in a fit. Only compare ephemerides to the XML.
        info.append(digest(p,U[s],int(rawcheck(p,h[0]))))
        v=h[1].header
        assert abs(float(r['orbitalPeriodDays'])-v['TPERIOD'])<1.e-7 and abs(float(r['transitEpochBtjd'])-v['TEPOCH'])<5e-5
        assert abs(v['TPERIOD']-2.3477336)<.0001
        r.update(mes=v['MAXMES'],epoch0=v['TEPOCH'],tce=v['EXTNAME'])
    return r
def convert(root,f,info,U,field=None):
    tes=f.startswith('tess');key=field or ('w14'if tes else 'w32')
    name=f.replace('_lc.fits','_tp.fits')if tes else f.replace('_llc.fits','_lpd-targ.fits.gz')
    assert name in U
    p=root/f;q=root/name
    with fits.open(p)as a,fits.open(q)as h:
        info.extend([digest(p,U[f],verify(p,a)),digest(q,U[name],verify(q,h))])
        header=a[0].header;grp=header['SECTOR'if tes else 'CAMPAIGN']
        c=a[1].data;d=h[1].data
        assert header['TICID'if tes else 'KEPLERID']==((293376162 if field=='w32'else 20375215) if tes else 211432321)
        assert np.array_equal(c['CADENCENO'],d['CADENCENO'])
        assert a[1].header['TIMESYS']=='TDB'
        jd=float(a[1].header['BJDREFI'])
        assert jd==(2457000 if tes else 2454833)
        t=np.array(c['TIME'],float)
        m=(c['QUALITY'if tes else 'SAP_QUALITY']==0)&(d['QUALITY']==0)
        m&=np.isfinite(t+c['SAP_FLUX']+c['PDCSAP_FLUX']+c['SAP_FLUX_ERR'])
        y=d['FLUX'].astype(float);M=(h[2].data&2)>0
        m&=np.isfinite(y[:,M]).all(1)
        assert np.array_equal(M,(a[2].data&2)>0)
        assert np.nanmax(abs(c['TIME'][m]-d['TIME'][m]))<1.e-6
        pos=np.column_stack([d['POS_CORR1'],d['POS_CORR2']]).astype(float)
        if not tes:m&=np.isfinite(pos).all(1)
        diff=np.abs(y[m][:,M].sum(1)-c['SAP_FLUX'][m])
        err=np.quantile(diff,.999)
        if tes:assert err<.03,err
        value=projections(key,t[m]+jd)
        wc=WCS(h[2].header)
        sky=wc.all_world2pix(value,0)
        if tes:assert np.allclose(sky[0]+1,wc.wcs.crpix,atol=.12)
        lab=key+'_'+str(grp)
        measured=['SAP_FLUX','SAP_FLUX_ERR','PDCSAP_FLUX','PDCSAP_FLUX_ERR','SAP_BKG','MOM_CENTR1','MOM_CENTR2']
        fields={k:np.array(c[k][m],dtype='f')for k in measured}
        np.savez_compressed(T0/f'phot_{lab}.npz',**fields,t=t[m]+(jd-2457000.),cad=c['CADENCENO'][m],pos=pos[m].astype('f'))
        # Twelve-minute images. Gaps in bins change the integration
        # times, and all occupancy and per-exposure times are retained.
        width=6 if tes else 1
        group=d['CADENCENO'][m]//width
        v,n=np.unique(group,return_counts=True);keep=n>=(4 if tes else 1)
        first=np.r_[0,np.cumsum(n)[:-1]]
        ok=np.isfinite(y[m]).all(0)
        def ave(x):
            return (np.add.reduceat(x[m],first,axis=0)/n.reshape([-1]+[1]*(x.ndim-1)))[keep]
        mat=np.full((len(group),width),np.nan)
        ind=np.searchsorted(v,group);mat[ind,np.arange(len(group))-first[ind]]=t[m]+jd-2457000.
        assert np.nanmax(abs(np.nanmean(mat[:len(n)],axis=1)-np.add.reduceat(t[m]+jd-2457000.,first)/n))<1.e-6
        np.savez_compressed(T0/f'im_{lab}.npz',t=ave(t+jd-2457000.),times=mat[:len(n)][keep],sky=sky,n=n[keep],
            pos=ave(pos).astype('f'),mask=M,good=ok,y=ave(y).astype('f'),coord=value,wcs=wc.pixel_scale_matrix)
        print(lab,len(t),sum(m),sum(keep),ok.sum(),err,sky[0],flush=True)
        out=dict(key=key,seg=grp,raw=len(t),good=sum(m),im=sum(keep),area=M.sum(),error=err,
                 t0=min(t[m])+jd,t1=max(t[m])+jd,crowd=a[1].header.get('CROWDSAP'),fraction=a[1].header.get('FLFRCSAP'))
        for i,(x,z)in enumerate(sky):out['x'+'ABCD'[i]]=x;out['y'+'ABCD'[i]]=z
        return out
def main():
    root=Path(sys.argv[1])/'toiw';U=archive();info=[];T0.mkdir(exist_ok=True)
    calls=[dv(n,root,U,info)for n in sorted(U)if n.endswith('_dvr.xml')]
    save(T0/'dv.csv',calls,list(dict.fromkeys(k for a in calls for k in a)))
    epochs=[convert(root,n,info,U)for n in sorted(U)if n.endswith(('_lc.fits','_llc.fits'))]
    assert len(info)==20 and len(epochs)==8 and len(calls)==2
    save(T0/'times.csv',epochs,list(dict.fromkeys(k for a in epochs for k in a)))
    save(T0/'files.csv',info)
if __name__=='__main__':main()
