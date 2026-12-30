"""Read the Gaia DR4 epoch_image windows, joining astrometry by ID.

These are the underlying samples of the astrometric observations.
Never append the derived measurements as additional data.
"""
from pathlib import Path
import sys,csv,numpy as np,hashlib,warnings
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'al189'))
from wrap import table
F=D/'windows';F.mkdir(exist_ok=True)
def read(p):
    with open(p) as h:return list(csv.DictReader(h))
def put(p,g):
    if not g:return
    with open(p,'w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(x for v in g for x in v)))
        w.writeheader();w.writerows(g)
def values(r,k):return np.ma.array(r[k],dtype=float).filled(np.nan)
def target(folder,x,side='B',raw=False):
    name=x['key'];sid=x[side.lower()+'_id'];j=int(sid)
    root=folder/'data'
    paths=[root/(sid+'_EPOCH_'+k+'.votable') for k in ['IMAGE','ASTROMETRY']]
    if not paths[0].is_file():return
    print(name,side,sid,flush=True)
    collections=[]
    for p in paths:
        assert p.read_bytes().rstrip().endswith(b'</VOTABLE>')
        _,t=table(p);assert len(t)>0 and (t['source_id']==j).all()
        dd={int(s['transit_id']):s for s in t};assert len(dd)==len(t)
        collections.append(dd)
    im,track=collections
    mode='all' if name in ('scr83','delorme') else 'standard'
    allrows=read(folder/'input'/(name+'.csv'))
    tabs={int(r['transit_id']):r for r in allrows if r['mode']==mode and r['body']==side}
    assert set(tabs)<=set(track)
    rows=[];stats=[]
    for k,r in tabs.items():
        z=dict(key=name,side=side,source_id=sid,transit=k,day=r['day'],t=r['t'],n=int(r['n']),gmag=r['g_mag'],img=int(k in im),
               formal=r['formal'],scaled=r['scaled'],chi=r['chi'],raw=r['raw'],shift=r['shift'],n_valid=0)
        stats.append(z)
        if k not in im:continue
        m=im[k];a=track[k];cl=int(m['g_class'])
        assert int(m['source_id'])==int(a['source_id'])
        n=values(m,'n_samp_al').astype(int);b=values(m,'n_samp_ac').astype(int)
        data=values(m,'af19_samples')
        flags=values(a,'ccd_proc_flags').astype(int)&65535
        fi=values(m,'ccd_proc_flags')[:10].astype(int)&65535
        center=values(a,'centroid_pos_al');err=values(a,'centroid_pos_error_al')
        use=values(a,'used_by_agis_al')==1.
        pos=values(m,'sample_pos_al');width=values(m,'sample_size_al')
        bkg=values(m,'background');shape=values(m,'shape_af')
        ok=use&(err>0.)&np.isfinite(center+err)
        sigma=np.median(err[ok]);ok&=abs(center-np.median(center[ok]))<=5*np.hypot(err,sigma)
        assert ok.sum()==int(r['n']),(name,side,k,int(r['n']),ok.sum())
        np.testing.assert_allclose(float(r['raw']),np.average(center[ok],weights=err[ok]**-2),atol=5.e-6,rtol=1.e-7)
        limits=np.r_[0,np.cumsum((n*b)[1:])]
        ccdrow=int(m['ccd_row'])
        if len(data)!=limits[-1] and not (ccdrow==4 and len(data)==limits[-2]):
            z['payload']=len(data);z['expected']=limits[-1];continue
        z.update(gclass=cl,ccd_row=ccdrow,acq=int(m['transit_acq_flags'])&65535,proc=int(m['transit_proc_flags'])&65535,
            background=float(np.nanmedian(bkg[ok])),flagged=sum(flags[ok]>0),clean=sum((flags[1:]==0)&ok[1:]),
            along=float(r['y']),same_flags=int(np.array_equal(flags,fi)))
        if side=='A':continue
        length={3:12,2:18}.get(cl,0)
        full=(length>0 and len(shape)==length and (shape==11).all())
        z['rectangular']=int(full)
        gate=values(m,'gates')
        for i in np.where(ok)[0]:
            if i<2 or not full or n[i]!=length or b[i]!=1 or gate[i]!=0:continue
            if not (58.8<width[i]<59.0):continue
            data1=data[limits[i-1]:limits[i]]
            if len(data1)!=length or not np.all(np.isfinite(data1)) or (data1<0.).any():continue
            origin=(center[i]-pos[i])/width[i]
            if not 2.0<=origin<=length-3.:continue
            # Use at least two, well-separated samples on each side.
            gradient=((data1[-2:].sum()-data1[:2].sum())/2.)/(length-2.)
            shear=(data1[-2:].sum()-data1[:2].sum())/np.sqrt(100.+data1[:2].sum()+data1[-2:].sum())
            z['n_valid']+=1
            v=dict(key=name,sid=sid,transit=k,day=r['day'],ccd=i,ccd_row=ccdrow,length=length,flags=flags[i],image_flags=fi[i],
              ccd_ok=int(flags[i]==0 and fi[i]==0),background=bkg[i],acq=z['acq'],raw_al=center[i],err=err[i],
              window=pos[i],unit=width[i],center=origin,alpha=r['u'],beta=r['v'],angle=np.rad2deg(np.arctan2(float(r['u']),float(r['v'])))%180.,
              projected=r['shift'],gradient=gradient,asymmetry=shear,
              **{'s'+str(l):ns for l,ns in enumerate(data1)})
            rows.append(v)
    put(F/(name+'_'+side+'_scans.csv'),stats)
    put(F/(name+'_'+side+'_samples.csv'),rows)
    uri='https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_IMAGE&RELEASE=Gaia+DR4&ID='+sid+'&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA'
    return dict(key=name,body=side,source_id=sid,collection=folder.name,mode=mode,astrom=len(track),images=len(im),retained=len(tabs),
          common=len(set(tabs)&set(im)),shape=sum(u.get('rectangular',0) for u in stats),samples=len(rows),clear=sum(r['ccd_ok'] for r in rows),
          transits=len({r['transit'] for r in rows}),url=uri,bytes=paths[0].stat().st_size,sha256=hashlib.sha256(paths[0].read_bytes()).hexdigest())
def main(names):
    meta=[]
    for folder in (D,D.parent/'paired'):
        for row in read(folder/'targets.csv'):
            key=row['key']
            if names and key not in names:continue
            for b in ('B','A'):
                z=target(folder,row,b)
                if z:meta.append(z)
    if names:
        old=read(F/'sources.csv') if (F/'sources.csv').is_file() else []
        meta+=[z for z in old if z['key'] not in names]
    put(F/'sources.csv',meta);print(len(meta))
if __name__=='__main__':main(sys.argv[1:])
