"""AL 189. Join Gaia DR4 astrometry and fluxes by source and transit.
All work on the existing independent VISTA reductions is read-only.
"""
from wrap import *
import csv,sys,math
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
EPOCH=365.25*7.5
JD=2455197.5+EPOCH
P=D.parent
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
def save(p,rows):
    with open(p,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def capture():
    src=P.parents[1]/'companion-data';sources=[];cats=[]
    for x in sorted((src/'raw').glob('catalog_*.csv')):
        keep=[r for r in read(x) if r['source_id'] in IDS]
        if keep:
            cats+=keep
            sources.append(dict(src=str(x.relative_to(src)),dst='sources.csv',n=len(keep),sha256=digest(x)))
    assert len(cats)==2
    save(D/'sources.csv',cats)
    for f,dst in [('input/scans.csv','scans.csv'),('results/gaia_transits.csv','rv.csv'),('results/al_ir_nights.csv','ir.csv')]:
        path=src/f
        rows=[r for r in read(path) if dst=='ir.csv' or r['source_id'] in IDS]
        save(D/dst,rows);sources.append(dict(src=f,dst=dst,n=len(rows),sha256=digest(path)))
    for f in sorted(D.glob('*votable')):
        sid,t=f.stem.split('_',1)
        url='https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE='+t+'&RELEASE=Gaia+DR4&ID='+sid+'&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA'
        sources.append(dict(src=url,dst=f.name,n=len(table(f)[1]),sha256=digest(f)))
    for a in sources:a['dst_hash']=digest(D/a['dst'])
    save(D/'inputs.csv',sources)
def assemble(D=D,IDS=IDS,P=P,al189=True):
    for r in read(D/'inputs.csv'):assert digest(D/r['dst'])==r['dst_hash']
    summary=[];rows=[]
    for label,sid in zip('AB',IDS):
        k=D/(sid+'_EPOCH_ASTROMETRY.votable')
        _,obs=table(k);_,flux=table(D/(sid+'_EPOCH_PHOTOMETRY.votable'))
        assert (flux['source_id']==int(sid)).all() and (obs['source_id']==int(sid)).all()
        ph={int(r['transit_id']):r for r in flux};assert len(ph)==len(flux)
        ref={r['transit_id']:r for r in read(D/'scans.csv') if r['source_id']==sid}
        got=set();errors=[];block=[]
        for r in obs:
            blend=any(np.ma.is_masked(r[z]) or bool(r[z]) for z in ('blended','multipeak'))
            if blend:continue
            key=int(r['transit_id'])
            def a(k,dtype=float,none=np.nan):return np.ma.asarray(r[k],dtype=dtype).filled(none)
            t=a('obs_time_tcb');u=np.deg2rad(a('scan_pos_angle'));y=a('centroid_pos_al')
            e=a('centroid_pos_error_al');c=a('colour_factor_al')
            use=(a('used_by_agis_al',bool,False)&np.isfinite(t+u+y+e+c)&(e>0)&(t>0))
            flag=a('ccd_proc_flags',int,-1)&65535
            for mode in ('standard','strict'):
                mask=use.copy();nmin=4
                if mode=='strict':
                    mask[0]=False;mask&=(flag&80)==0;nmin=3
                if mask.sum()<nmin:continue
                er=e if mode=='strict' else np.hypot(e,np.median(e[mask]))
                mask&=abs(y-np.median(y[mask]))<=5*er
                n=int(mask.sum())
                if n<nmin:continue
                w=e[mask]**-2
                def av(z):return np.average(z[mask],weights=w)
                fm=1./np.sqrt(w.sum())
                chi=w@((y[mask]-av(y))**2)/(n-1.)
                day=(av(t)+float(r['obs_time_bary_corr']))/8.64e13
                a0=dict(day=day,y=av(y),u=av(np.sin(u)),v=av(np.cos(u)),colour=av(c),pf=float(r['parallax_factor_al']),
                        n=n,sigma=np.hypot(fm,.2))
                if mode=='standard':
                    old=ref[str(key)];got.add(str(key))
                    errors.append([abs(a0[k]-float(old[k])) for k in a0])
                    assert int(old['n'])==n
                extra={}
                for band in ['g','bp','rp']:
                    for name in ['flux','flux_error','mag']:
                        k=band+'_'+name
                        extra[k]=float(ph[key][k]) if key in ph and not np.ma.is_masked(ph[key][k]) else np.nan
                block.append(dict(body=label,source_id=sid,transit_id=key,mode=mode,**a0,formal=fm,
                    chi=chi,scaled=fm*np.sqrt(max(1.,chi)),**extra))
        assert set(ref)==got
        er=np.array(errors)
        print(label,len(ref),np.max(er,axis=0),flush=True)
        assert np.max(er)<.001
        for mode in ['standard','strict']:
            q=[r for r in block if r['mode']==mode]
            def finite(k):return sum(np.isfinite(r[k]) for r in q)
            summary.append(dict(body=label,mode=mode,raw=len(obs),visits=len(q),ccds=sum(r['n'] for r in q),
              flux_obs=len(flux),matched_g=finite('g_flux'),matched_rp=finite('rp_flux'),matched_bp=finite('bp_flux'),
              sigma_med=np.median([r['formal'] for r in q]),sigma_scaled=np.median([r['scaled'] for r in q]),
              max_dy=er[:,1].max(),max_dt=er[:,0].max()))
        rows.extend(block)
    save(D/'al.csv',sorted(rows,key=lambda a:(a['body'],a['mode'],a['day'])))
    save(P/'replay.csv',summary)
    if not al189:return
    r=read(D/'ir.csv')
    t=Time([float(x['mjd']) for x in r],format='mjd',scale='utc')
    s,=[z for z in read(D/'sources.csv') if z['source_id']==IDS[1]]
    a,b=np.deg2rad([float(s['ra']),float(s['dec'])])
    x,y,z=get_body_barycentric('earth',t).xyz.value
    for v,to,p,q in zip(r,t.tcb.jd-JD,np.sin(a)*x-np.cos(a)*y,
                 (np.cos(a)*x+np.sin(a)*y)*np.sin(b)-np.cos(b)*z):
        v.update(t=to,pfe=p,pfn=q)
    save(D/'vista.csv',r)
    rv=read(D/'rv.csv')
    assert len(rv)==31 and all(r['source_id']==IDS[0] for r in rv)
if __name__=='__main__':
    if '--capture' in sys.argv:capture()
    assemble()
