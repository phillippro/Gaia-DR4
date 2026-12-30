"""Pan-STARRS DR2 detections for the extended baseline experiment.

Build each tangent frame from neighbouring stars whose measurements are
disjoint from both targets. Do not calibrate away the target residuals.
"""
from select_list import P,D,S,rd,save
from collections import defaultdict, Counter
import numpy as np
import hashlib, math,sys
from pathlib import Path
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy import units as u
from scipy.spatial import cKDTree
F=D/'field'
OUT=P/'field'
BASE=P/'input'
K=['w04','w09','w12','w21']
def frame(a,d):
    a,d=np.deg2rad([a,d]);ca,sa=np.cos(a),np.sin(a);cd,sd=np.cos(d),np.sin(d)
    return np.array([[-sa,ca,0.],[-sd*ca,-sd*sa,cd],[cd*ca,cd*sa,sd]])
def get_origins():
    f=OUT/'centres.csv'
    if f.exists():
        return {r['id']:frame(float(r['ra0']),float(r['dec0'])) for r in rd(f)}
    needed={r[q+'_id'] for r in rd(P/'targets.csv') if r['key']in K for q in 'ab'}
    A={}
    for r in rd(P/'cache.csv'):
        ids=set(r['sources'].split())&needed
        if not ids:continue
        with open(S.parent/'moons'/'observed'/r['name'])as fd:
            cols=fd.readline().split(',')[:5]
            assert cols[1:]==['source_id','transit_id','ra0','dec0']
            for line in fd:
                _,sid,_,a,d,_=line.split(',',5)
                if sid not in ids:continue
                if sid in A:assert A[sid]==(a,d)
                A[sid]=a,d
        print(r['name'],len(A),flush=True)
    assert needed==set(A)
    save(f,[dict(id=sid,ra0=a,dec0=d)for sid,(a,d)in A.items()])
    return get_origins()
MAS=np.rad2deg(3.6e6)
def project(A,a,d):
    a,d=np.deg2rad([a,d]);r=np.stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)],axis=-1)@A.T
    return MAS*r[...,:2]/r[...,2,None]
def work(k,orig,F=F):
    g=rd(F/(k+'_ref.csv'));d=rd(F/(k+'_field.csv'));src=rd(F/(k+'_obj.csv'))
    s=next(r for r in rd(P/'targets.csv')if r['key']==k)
    i,j=s['a_id'],s['b_id'];a=orig[i];b=orig[j]
    gd={t['source_id']:t for t in rd(D/'gaia.csv')}
    # The cone only helps with identity. Gaia's position at the reference
    # epoch and the catalogue space motion never enter as observations.
    ra,de,ma,md,pl,mag,rp=[float(gd[j][q]) for q in ('ra','dec','pmra','pmdec','parallax','phot_g_mean_mag','phot_rp_mean_mag')]
    assert len(d)<50000 and set(x['detectID']for x in src)<=set(x['detectID']for x in d)
    assert len(d)==len(set(x['detectID']for x in d))
    assert all(float(r['ref_epoch'])==2017.5 for r in g)
    active=[r for r in g if (r['source_id'] not in (i,j) and r['ruwe'] and float(r['ruwe'])<1.35 and r['astrometry_origin']=='all_source_astrometry'
          and int(r['ipd_frac_multi_peak'] or '99')<3 and r['phot_rp_mean_mag'] and
          13.5<float(r['phot_g_mean_mag'])<20.5 and r['pmra_error'] and r['parallax_error'])]
    def ref(col):return np.array([float(r[col])for r in active])
    C=ref('phot_g_mean_mag')-ref('phot_rp_mean_mag')
    B=frame(ra,de)
    init=project(B,ref('ra'),ref('dec'))
    pm=np.c_[ref('pmra'),ref('pmdec')];plx=ref('parallax')
    if len(active)<7:raise ValueError((k,len(active)))
    # Propagate the tangent-plane catalogue positions at every distinct
    # exposure time. Correct annual parallax from the Earth barycentre.
    epochs=sorted(set(float(z['obsTime']) for z in d))
    dates=Time(np.asarray(epochs),format='mjd',scale='utc')
    tau=dates.tcb.jd-(2455197.5+7.5*365.25)
    sun=get_body_barycentric('earth',dates,ephemeris='builtin').xyz.to_value(u.au).T
    par=sun@(-B[:2].T);pa=sun@(-a[:2].T)
    # Only used for a nuisance DCR vector. No hour-angle cut from residuals.
    lat,lon=np.deg2rad([20.707,-156.257])
    H=np.deg2rad(280.46061837+360.98564736629*(dates.utc.jd-2451545.)-ra)+lon
    si,co=np.sin(np.deg2rad(de)),np.cos(np.deg2rad(de))
    alt=np.sin(lat)*si+np.cos(lat)*co*np.cos(H)
    tzen=np.c_[np.cos(lat)*np.sin(H),np.sin(lat)*co-np.cos(lat)*si*np.cos(H)]/alt[:,None]
    matches=[];targets=[];filters='-grizy'
    for it,time in enumerate(epochs):
        data=[q for q in d if float(q['obsTime'])==time]
        def col(q):return np.array([float(r[q])for r in data])
        pos=project(B,col('ra'),col('dec'))
        dt=tau[it]/365.25
        predicted=init+dt*pm+par[it]*plx[:,None]
        err_ref=np.sqrt(ref('ra_error')**2+ref('dec_error')**2+dt*dt*(ref('pmra_error')**2+ref('pmdec_error')**2)+ref('parallax_error')**2)
        dist,ix=cKDTree(predicted).query(pos,k=2)
        sn=col('psfFlux')/np.maximum(col('psfFluxErr'),1.e-18)
        es=np.hypot(col('raErr'),col('decErr'))*1.e3/np.sqrt(2)
        est=col('psfMajorFWHM')*1.e3/np.maximum(sn*2.35,.1)
        qc=(col('psfQfPerfect')>=.90)&(sn>5.)&(col('psfFluxErr')>0)&(es>0.)&(es<150.)&(col('psfMajorFWHM')<2.5)&(col('psfMajorFWHM')>.25)&((col('infoFlag3').astype(int)&(8|16|32|256|512|8192))==0)
        near=np.linalg.norm(pos-(dt*np.array([ma,md])+pl*par[it]),axis=1)
        ref_ok=(dist[:,0]<240)&(dist[:,1]>1000)&qc&(near>2600)&(sn>9.)
        top=sorted(np.where(ref_ok)[0],key=lambda y:dist[y,0])
        done=set()
        for row in top:
            h=ix[row,0]
            if h in done:continue
            done.add(h)
            q=data[row]
            matches.append(dict(key=k,im=q['imageID'],mjd=time,band=filters[int(q['filterID'])],id=active[h]['source_id'],
                   det=q['detectID'],east=pos[row,0],north=pos[row,1],dx=pos[row,0]-predicted[h,0],dy=pos[row,1]-predicted[h,1],
                   formal=es[row],psf=est[row],extra=err_ref[h],snr=sn[row],color=C[h],G=ref('phot_g_mean_mag')[h],ze=tzen[it,0],zn=tzen[it,1]))
        z=np.where(near<450.)[0]
        if not len(z):continue
        # No candidate is accepted on the basis of its astrometric fit.
        if len(z)>1:raise ValueError((k,time,near[z]))
        idx=z[0];q=data[idx]
        assert q['detectID']in {x['detectID'] for x in src}
        if float(q['airMass'])>0:assert abs(1./alt[it]-float(q['airMass']))<.18
        y=project(a,float(q['ra']),float(q['dec']))
        targets.append(dict(key=k,im=q['imageID'],mjd=time,t=tau[it],band=filters[int(q['filterID'])],id=j,obj=q['objID'],det=q['detectID'],
              ra=q['ra'],dec=q['dec'],east=y[0],north=y[1],pfE=pa[it,0],pfN=pa[it,1],air=q['airMass'],ze=tzen[it,0],zn=tzen[it,1],
              snr=sn[idx],formal=es[idx],psf=est[idx],qf=q['psfQfPerfect'],good=int(qc[idx]),color=mag-rp,gate=near[idx],flags=q['infoFlag3']))
    assert len(set(t['det']for t in targets))==len(targets)
    print(k,len(active),len(matches),len(targets),sum(t['good']for t in targets),max(r['gate']for r in targets),flush=True)
    return matches,targets
def main():
    OUT.mkdir(exist_ok=True)
    orig=get_origins()
    allm=[];allt=[];links=[]
    urls={(r['key'],r['table']):r['query']for r in rd(F/'urls.csv')}
    for k in K:
        for lab in ['ref','field','obj']:
            p=F/f'{k}_{lab}.csv'
            url=urls.get((k,lab),'https://gea.esac.esa.int/tap-server/tap/sync '+p.with_suffix('.adql').name)
            links.append(dict(file=p.name,sha=hashlib.sha256(p.read_bytes()).hexdigest(),source=url))
        m,t=work(k,orig)
        allm+=m;allt+=t
    save(OUT/'references.csv',allm);save(OUT/'raw.csv',allt);save(OUT/'files.csv',links)
if __name__=='__main__':main()
