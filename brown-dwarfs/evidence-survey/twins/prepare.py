"""Luhman 16 inputs. All earlier fits are kept separate from the measurements."""
import sys,csv,hashlib,shutil,math
from pathlib import Path
import numpy as np
from astropy.time import Time
P=Path(__file__).resolve().parent;D=P/'gaia';I=P/'input'
sys.path.insert(0,str(P.parent/'al189'))
from wrap import table,wrap
from prepare import read,save,digest
IDS=['5353626573566855040','5353626573563200384']
MAS=3.6e6*180/np.pi
JD=2455197.5+7.5*365.25
def copy():
    src=P.parents[1]/'companion-data';cat=P.parents[2]/'luhman-16'/'observed'/'cache'
    rows=[]
    def capture(p,f,desc):
        shutil.copyfile(p,f);assert digest(p)==digest(f)
        rows.append(dict(location=str(p.relative_to(P.parents[2])),file=str(f.relative_to(P)),sha256=digest(f),content=desc))
    for sid in IDS:
        for t in ('EPOCH_ASTROMETRY','EPOCH_PHOTOMETRY'):
            f=D/(sid+'_'+t+'.votable')
            url='https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE='+t+'&RELEASE=Gaia+DR4&ID='+sid+'&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA'
            rows.append(dict(location=url,file=str(f.relative_to(P)),sha256=digest(f),content=t))
        capture(next(cat.glob('epoch_'+sid+'-????????????????')),D/(sid+'.csv'),'Gaia DR4 independent CSV')
    capture(next(cat.glob('gaia-????????????????')),D/'positions.csv','Source IDs and reference directions')
    for name,desc in [('relative','Bedin et al. F814W and F606W'),('timing','HST headers'),('ground','Schmidt, FORS2 and GeMS'),('rv','Three CRIRES controls only')]:
        capture(src/'input'/('luhman_'+name+'.csv'),I/(name+'.csv'),desc)
    for name in ['nights','times']:
        capture(src/'results'/('lcr_'+name+'.csv'),I/(name+'.csv'),'CRIRES A minus B from the archive. Ignore residual columns')
    save(P/'inputs.csv',rows)
def basis(ra,dec):
    a,d=np.deg2rad([ra,dec]);x,y,u,v=np.cos(a),np.sin(a),np.cos(d),np.sin(d)
    return np.array([[-y,x,0],[-x*v,-y*v,u],[x*u,y*u,v]])
def raw(d):
    return np.array([float(a) if a.lower() not in ('true','false') else float(a.lower()=='true') for a in d.strip('()').replace(' ','').split(',')])
def gaia():
    wrap(D,IDS);stats=[];blocks=[]
    for label,sid in zip('AB',IDS):
        _,o=table(D/(sid+'_EPOCH_ASTROMETRY.votable'));_,ph=table(D/(sid+'_EPOCH_PHOTOMETRY.votable'))
        assert (ph['source_id']==int(sid)).all()
        phot={int(r['transit_id']):r for r in ph}
        c={int(r['transit_id']):r for r in read(D/(sid+'.csv'))}
        assert set(c)==set(o['transit_id']) and len(c)==len(o)
        s=basis(float(o['ra0'][0]),float(o['dec0'][0]))
        if label=='A':s0=s
        block=[];diff=[]
        for r in o:
            k=int(r['transit_id']);x=c[k]
            get=lambda col:np.ma.asarray(r[col],float).filled(np.nan)
            t=get('obs_time_tcb');u=np.deg2rad(get('scan_pos_angle'));y=get('centroid_pos_al')
            e=get('centroid_pos_error_al');cf=get('colour_factor_al');blended=bool(r['blended']);multi=bool(r['multipeak'])
            flag=np.ma.asarray(r['ccd_proc_flags'],int).filled(-1)&65535
            use=(get('used_by_agis_al')==1)&(e>0)&(t>0)&np.isfinite(y+e+t+u+cf)
            if not any(use):continue
            for col in ('used_by_agis_al','centroid_pos_al','obs_time_tcb','centroid_pos_error_al','scan_pos_angle','colour_factor_al'):
                a=get(col)[use];b=raw(x[col])[use];np.testing.assert_allclose(a,b,atol=2e-6,rtol=1.e-7)
                if col=='centroid_pos_al':diff.append(abs(a-b).max())
            for mode in ('all','standard','strict','median'):
                if mode in ('standard','strict') and (blended or multi):continue
                mask=use.copy();nmin=4
                if mode=='strict':
                    mask[0]=False;mask&=(flag&80)==0;nmin=3
                if mask.sum()<nmin:continue
                if mode!='median':
                    er=e if mode=='strict' else np.hypot(e,np.median(e[mask]))
                    mask&=abs(y-np.median(y[mask]))<=5*er
                n=int(mask.sum())
                if n<nmin:continue
                w=e[mask]**-2
                def av(z):
                    return np.median(z[mask]) if mode=='median' else np.average(z[mask],weights=w)
                f=1/np.sqrt(w.sum())
                chi=w@((y[mask]-av(y))**2)/(n-1.)
                day=(av(t)+float(r['obs_time_bary_corr']))/8.64e13
                scan=np.array([av(np.sin(u)),av(np.cos(u))])@s[:2]@s0.T
                # Transform both from catalogue directions onto A's local reference.
                along=av(y)-scan[2]*MAS
                g=dict(body=label,source_id=sid,transit_id=k,mode=mode,day=day,t=day-7.5*365.25,
                    y=along,u=scan[0],v=scan[1],colour=av(cf),pf=float(r['parallax_factor_al']),
                    n=n,formal=f,chi=chi,scaled=f*np.sqrt(max(chi,1)),sigma=np.hypot(f,.2) if mode!='median' else np.median(e[mask]),
                    blended=int(blended),multi=int(multi),raw=av(y),shift=-scan[2]*MAS)
                for band in ['g','rp','bp']:
                    for prop in ['mag','flux','flux_error']:
                        col=band+'_'+prop
                        g[col]=float(phot[k][col]) if k in phot and not np.ma.is_masked(phot[k][col]) else np.nan
                block.append(g)
        blocks.extend(block)
        for mode in ('all','standard','strict','median'):
            q=[r for r in block if r['mode']==mode]
            stats.append(dict(body=label,mode=mode,n_raw=len(o),n=len(q),n_ccd=sum(r['n'] for r in q),sigma=np.median([r['sigma'] for r in q]),
               n_flag=sum(r['blended'] or r['multi'] for r in q),g_obs=sum(np.isfinite(r['g_flux']) for r in q),max_csv_al=max(diff)))
    save(D/'visits.csv',sorted(blocks,key=lambda r:(r['mode'],r['day'])))
    save(P/'gaia_summary.csv',stats)
def images():
    a=read(I/'relative.csv');b={r['id']:r for r in read(I/'timing.csv')};q=[]
    for x in a:
        k=b[x['id']]
        t=Time(float(k['mjd_start'])+float(k['seconds'])/172800.,format='mjd',scale='utc').tcb.jd-JD
        assert abs(t-(float(x['year'])-2017.5)*365.25)<1.3
        q.append(dict(x,**{key:v for key,v in k.items() if key!='id'},t=t))
    save(I/'hst.csv',q)
    for x in read(I/'ground.csv'):
        assert float(x['mjd'])>45000
if __name__=='__main__':
    if '--capture' in sys.argv:copy()
    for x in read(P/'inputs.csv'):assert digest(P/x['file'])==x['sha256']
    gaia();images()

