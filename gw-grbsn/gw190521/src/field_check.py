"""Image-level control for a common shift in the four peak exposures.

Use the same coordinates, Moffat fits, background planes and exposure weights as
the quasar. Comparison positions are selected by PS1 properties only. Individual
stellar errors do not capture arbitrary shared image systematics.
"""
from raw_ztf import *
from phot import U
from scipy.stats import spearmanr
def positions():
    ref=[]
    q=np.array([[float(v['raMean']),float(v['decMean'])] for v in STARS.values()])
    xy=(q-[RA,DEC])*[3600.*np.cos(np.deg2rad(DEC)),3600.]
    for j,v in enumerate(STARS.values()):
        star=v['objID']
        g,r,k,e=[float(v[s]) for s in ('gMeanPSFMag','rMeanPSFMag','rMeanKronMag','rMeanPSFMagErr')]
        if not (13.5<r<20.5 and -.5<g-r<2.0 and abs(r-k)<.2 and 0<e<.12):continue
        if np.max(abs(xy[j]))>144. or np.linalg.norm(xy[j])<8.:continue
        if np.sum(np.linalg.norm(xy-xy[j],axis=1)<6.)>1:continue
        kind='calibrator' if star in CAL else ('reserved' if star==CHECK else 'additional')
        ref.append(dict(star=star,kind=kind,r=r,gr=g-r,ref_flux=fl(r)*U,ra=q[j,0],dec=q[j,1]))
    return sorted(ref,key=lambda v:v['r'])
def extract_all(stars,wt,band="r"):
    assert band in ("r","g")
    catalog={v['id']:v for v in rows('reduction_forced.csv')}
    coords=[[v['ra'],v['dec']] for v in stars]
    records=[]
    with zipfile.ZipFile(DATA/f'images_{band}.zip') as archive:
        for file in sorted(archive.namelist()):
            key=Path(file).stem
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',FITSFixedWarning)
                im,h=fits.getdata(io.BytesIO(archive.read(file)),header=True)
                xy=WCS(h).all_world2pix(coords,0)
            im=im.astype(float)
            r=catalog[key]
            zp,noise,sc,sc0,zsig,clr,dx,dy=[float(r[s]) for s in
                    ('zp','noise','blank_scatter','blank_expected','zp_err','clr','dx','dy')]
            shape=[float(r[s]) for s in ('fwhm','axis','rho','beta')]
            for v,(x,y) in zip(stars,xy):
                i,j,c,d=pos(x+dx,y+dy)
                try:
                    stamp=slice15(im,i,j)
                    if np.nanmax(stamp[MASK])>.84*h.get('SATURATE',48000):continue
                    f,e,chi,ap=extract(stamp,c,d,shape,noise,float(h['GAIN']))
                except (ValueError,np.linalg.LinAlgError):continue
                std=np.sqrt(max(0,e**2-sc0**2)+max(sc,sc0)**2)
                flux=f*fl(zp)*U
                se=np.hypot(std*fl(zp)*U,flux*.921034*zsig)
                assert r['band']==band
                expected=fl(v['r']+((band=='g')-clr)*v['gr'])*U
                if v['kind']=='reserved':assert abs(flux-float(r['check_flux'])*U)<.001
                records.append(dict(id=key,star=v['star'],field=r['field'],weight=wt[key],
                  flux=flux,se=se,expected=expected,residual=flux-expected,chi=chi,seeing=r['seeing']))
    write('field_frames.csv' if band=='r' else 'field_frames_g.csv',records)
    return records
def run():
    stars=positions()
    wt={v['id']:float(v['weight']) for v in rows('weights.csv',RES) if v['band']=='r'}
    records=extract_all(stars,wt)
    out=[]
    for v in stars:
        data=[r for r in records if r['star']==v['star']]
        w=np.array([r['weight'] for r in data])
        n_peak=int(np.sum(w>0))
        info={**v,'n':len(w),'n_peak':n_peak}
        if len(w)==len(wt):
            y,e,flux=np.array([[r[k] for r in data] for k in ('residual','se','flux')])
            delta=w@y
            se=np.linalg.norm(w*e)
            info.update(change=delta,formal_se=se,z=delta/se,mean_ref=-np.minimum(w,0.)@flux,
                        predicted_check=v['ref_flux'],frac=delta/v['ref_flux'])
        out.append(info)
    write('field_stars.csv',out)
    d=float(rows('contrasts.csv',RES)[0]['delta'])
    base=float(rows('contrasts.csv',RES)[0]['baseline_flux'])
    totals=[]
    for label in ['all_independent','additional']:
        controls=[v for v in out if 'change' in v and v['kind']!='calibrator' and
                  (label=='all_independent' or v['kind']=='additional')]
        print(label,len(controls),flush=True)
        a,e,flux=np.array([[r[k] for r in controls] for k in ('change','formal_se','ref_flux')])
        assert len(a)>=3
        for mode in ['additive','fractional']:
            x=flux if mode=='fractional' else np.ones_like(flux)
            beta=np.sum(a*x/e**2)/np.sum((x/e)**2)
            formal=1./np.sqrt(np.sum((x/e)**2))
            loo=(np.sum(a*x/e**2)-a*x/e**2)/(np.sum((x/e)**2)-(x/e)**2)
            chi=np.sum(((a-beta*x)/e)**2)/(len(a)-1)
            def adjust(b):
                if mode=='additive':return d-b
                return (base+d)/(1+b)-base
            totals.append(dict(selection=label,mode=mode,n=len(a),common=beta,formal_se=formal,chi=chi,
                         target=adjust(beta),median_target=adjust(np.median(a/x)),
                         min_loo=min(adjust(loo)),max_loo=max(adjust(loo))))
            print(totals[-1])
    write('field_check.csv',totals)
if __name__=='__main__':run()
