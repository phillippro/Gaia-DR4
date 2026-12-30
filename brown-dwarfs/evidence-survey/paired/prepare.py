"""Build independent DR4 stellar and secondary tracks for the extension.
Files from gea.esac.esa.int, never catalog estimates as new measurements.
"""
from pathlib import Path
import collections,csv,hashlib,sys,json
import numpy as np
from astropy.time import Time
P=Path(__file__).resolve().parent;D=P/'data';I=P/'input'
sys.path.insert(0,str(P.parent/'al189'))
from wrap import table,wrap
from prepare import save,read,digest
sys.path.insert(0,str(P.parents[3]/'companion-search-20261224'/'skill'/'scripts'))
MAS=3.6e6*180/np.pi
JD=2455197.5+7.5*365.25
def basis(ra,dec):
    a,d=np.deg2rad([ra,dec]);x,y,u,v=np.cos(a),np.sin(a),np.cos(d),np.sin(d)
    return np.array([[-y,x,0],[-x*v,-y*v,u],[x*u,y*u,v]])
def raw(d):
    return np.array([float(a) if a.lower() not in ('true','false') else float(a.lower()=='true') for a in d.strip('()').replace(' ','').split(',')])
def parse_csv():
    allrows=collections.defaultdict(dict)
    def add(rows):
        for r in rows:
            d=allrows[r['source_id']];k=int(r['transit_id'])
            assert k not in d
            d[k]=r
    if (D/'epochs.csv').exists():
        add(read(D/'epochs.csv'))
    else:
        for n in 'epoch_orbit epoch_ucdc5 epoch_nss epoch_ucdc7 epoch_ucdc2 epoch_ucdc8 epoch_ucdc1 ucs_epoch1 epoch_ucdc6 epoch_near3 epoch_near1 epoch_ucdc3'.split():
            for r in read(P.parents[1]/'moons'/'observed'/(n+'.csv')):
                allrows[r['source_id']][int(r['transit_id'])]=r
    return allrows
def url(sid,what):
    return 'https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_'+what+'&RELEASE=Gaia+DR4&ID='+sid+'&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA'
def science(key,ids,other,history):
    from fit_pair import read_epochs,fit
    source=D/key;source.mkdir(exist_ok=True);bl=[];stats=[];skill=[]
    for sid in ids:
        for kind in ['ASTROMETRY','PHOTOMETRY']:
            name=sid+'_EPOCH_'+kind+'.votable';f=D/name
            if not f.exists() and kind=='PHOTOMETRY':continue
            history.append(dict(file=name,url=url(sid,kind),sha256=digest(f),size=f.stat().st_size))
    # The single-source reader requires the metadata as parameters.
    # Preserve the original byte stream inside the data element.
    for sid in ids:
        p=D/(sid+'_EPOCH_ASTROMETRY.votable')
        link=source/p.name
        if not link.exists():link.symlink_to('../'+p.name)
        assert link.resolve()==p
    wrap(source,ids)
    for label,sid in zip('AB',ids):
        _,o=table(D/(sid+'_EPOCH_ASTROMETRY.votable'));phfile=D/(sid+'_EPOCH_PHOTOMETRY.votable')
        phot={}
        if phfile.exists():
            _,ph=table(phfile);assert len(ph) and (ph['source_id']==int(sid)).all()
            phot={int(r['transit_id']):r for r in ph};assert len(phot)==len(ph)
        c=other[sid];assert len(set(o['transit_id']))==len(o)
        if c:assert set(c)==set(o['transit_id']) and len(c)==len(o),(sid,len(c),len(o))
        e0=read_epochs(source/(label+'_single.xml'),sid)
        skill.append(e0);ref={int(k):j for j,k in enumerate(e0.row)}
        s=basis(float(o['ra0'][0]),float(o['dec0'][0]))
        if label=='A':s0=s
        block=[];diff=[];ver=[]
        for ix,r in enumerate(o):
            k=int(r['transit_id']);x=c[k] if c else None
            get=lambda col:np.ma.asarray(r[col],float).filled(np.nan)
            t=get('obs_time_tcb');u=np.deg2rad(get('scan_pos_angle'));y=get('centroid_pos_al')
            e=get('centroid_pos_error_al');cf=get('colour_factor_al')
            flag=np.ma.asarray(r['ccd_proc_flags'],int).filled(-1)&65535
            use=(get('used_by_agis_al')==1)&(e>0)&(t>0)&np.isfinite(y+e+t+u+cf)
            if not any(use):continue
            assert ix in ref
            if x:
                for col in ('used_by_agis_al','centroid_pos_al','obs_time_tcb','centroid_pos_error_al','scan_pos_angle','colour_factor_al'):
                    a=get(col)[use];b=raw(x[col])[use];np.testing.assert_allclose(a,b,atol=2e-6,rtol=1.e-7)
                    if col=='centroid_pos_al':diff.append(abs(a-b).max())
            blended=bool(r['blended']);multi=bool(r['multipeak'])
            for mode in ('agis','all','standard','strict','median'):
                if mode in ('standard','strict') and (blended or multi):continue
                mask=use.copy();nmin=1 if mode=='agis' else 4
                if mode=='strict':
                    mask[0]=False;mask&=(flag&80)==0;nmin=3
                if mask.sum()<nmin:continue
                if mode not in ('median','agis'):
                    er=e if mode=='strict' else np.hypot(e,np.median(e[mask]))
                    mask&=abs(y-np.median(y[mask]))<=5*er
                n=int(mask.sum())
                if n<nmin:continue
                w=e[mask]**-2
                def av(z):
                    return np.median(z[mask]) if mode=='median' else np.average(z[mask],weights=w)
                f=1/np.sqrt(w.sum());chi=w@((y[mask]-av(y))**2)/max(n-1,1)
                du=av(t)/8.64e13;day=du+float(r['obs_time_bary_corr'])/8.64e13
                if mode=='agis':
                    j=ref[ix];err=max(abs(av(y)-e0.al[j]),abs(du-e0.day[j]),abs(av(cf)-e0.private[j,-1]))
                    ver.append(err);assert err<2e-8
                scan=np.array([av(np.sin(u)),av(np.cos(u))])@s[:2]@s0.T
                along=av(y)-scan[2]*MAS
                g=dict(key=key,body=label,source_id=sid,transit_id=k,mode=mode,day=day,t=day-7.5*365.25,
                    y=along,u=scan[0],v=scan[1],colour=av(cf),pf=float(r['parallax_factor_al']),
                    n=n,formal=f,chi=chi,scaled=f*np.sqrt(max(chi,1)),sigma=np.hypot(f,.2) if mode!='median' else np.median(e[mask]),
                    blended=int(blended),multi=int(multi),raw=av(y),shift=-scan[2]*MAS)
                for band in ['g','rp','bp']:
                    for prop in ['mag','flux','flux_error']:
                        col=band+'_'+prop
                        g[col]=float(phot[k][col]) if k in phot and not np.ma.is_masked(phot[k][col]) else np.nan
                block.append(g)
        bl.extend(block);assert len(ver)==len(ref)
        for mode in ('agis','all','standard','strict','median'):
            q=[r for r in block if r['mode']==mode]
            stats.append(dict(key=key,body=label,source_id=sid,mode=mode,n_raw=len(o),n=len(q),n_ccd=sum(r['n'] for r in q),
                span=round(np.ptp([r['t'] for r in q]),3) if q else None,
                sigma=np.median([max(r['sigma'],r['scaled']) for r in q]) if q else None,
                n_flag=sum(r['blended'] or r['multi'] for r in q),g_obs=sum(np.isfinite(r['g_flux']) for r in q),
                max_csv_al=max(diff) if diff else None,max_verify=max(ver)))
    vals,prj=fit(*skill)
    (source/'summary.json').write_text(json.dumps(vals,indent=2)+'\n')
    np.savez_compressed(source/'projections.npz',y_target=prj["target"][0],P_target=prj["target"][1],y_joint=prj["joint"][0],P_joint=prj["joint"][1])
    return bl,stats
def main():
    I.mkdir(exist_ok=True)
    other=parse_csv()
    targets=read(P/'targets.csv');g=read(D/'gaia.csv')
    needed={r[l+'_id'] for r in targets for l in 'ab'}
    assert len(g)==len(needed) and needed==set(r['source_id'] for r in g)
    history=[];blocks=[];stats=[];links=[]
    p=P.parents[1]/'companion-data'/'results'/'gaia_transits.csv'
    for a in targets:
        key=a['key'];ids=[a[k+'_id'] for k in 'ab']
        if len(sys.argv)>1 and key not in sys.argv[1].split(','):continue
        bl,st=science(key,ids,other,history);blocks.extend(bl);stats.extend(st)
        print(key,[(r['body'],r['n'],r['n_ccd']) for r in st if r['mode']=='standard'])
        save(I/(key+'.csv'),sorted(bl,key=lambda r:(r['mode'],r['day'])))
        rr=[r for r in read(p) if r['source_id'] in ids]
        if rr:
            assert all(r['source_id']==ids[0] for r in rr)
            links+= [dict(key=key,**r) for r in rr]
    if len(sys.argv)>1:
        # A per-pair refresh can add a late photometry table without
        # rebuilding unrelated products. Leave untouched pairs unchanged.
        if (P/'visits.csv').is_file() and (P/'inputs.csv').is_file():
            keys=sys.argv[1].split(',')
            ids=[r[l+'_id'] for r in targets if r['key'] in keys for l in 'ab']
            old=read(P/'visits.csv');history0=read(P/'inputs.csv')
            save(P/'visits.csv',stats+[r for r in old if r['key'] not in keys])
            save(P/'inputs.csv',history+[r for r in history0 if r['file'].split('_')[0] not in ids])
        return
    source=D/'epochs.csv';allids=','.join(r[l+'_id'] for r in targets for l in 'ab')
    uri='https://gea.esac.esa.int/data-server/data?ID='+allids+'&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA'
    for f,u in [(source,uri),(D/'gaia.csv','https://gea.esac.esa.int/tap-server/tap/async (gaia.adql)'),(p,'../../companion-data/results/gaia_transits.csv')]:
        history.append(dict(file=f.name,url=u,sha256=digest(f),size=f.stat().st_size))
    assert all(r['max_csv_al'] is not None for r in stats)
    save(P/'inputs.csv',history);save(I/'stellar_rv.csv',links);save(P/'visits.csv',stats)
if __name__=='__main__':main()
