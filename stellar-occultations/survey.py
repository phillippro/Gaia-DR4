"""Gaia SSO pilot. Each directory is an independent experiment."""
import argparse, pathlib, time, warnings, json
import numpy as np
import pandas as pd
from astropy.table import Table
from scipy.special import ndtr
from scipy.stats import norm
from scipy.optimize import least_squares
P=pathlib.Path
K=['source_id','transit_id']
OBS='source_id transit_id observation_id epoch ra dec x_gaia y_gaia z_gaia g_mag ra_error_random dec_error_random ra_error_systematic dec_error_systematic'.split()
ST='source_id ra dec ref_epoch pmra pmdec parallax ra_error dec_error pmra_error pmdec_error parallax_error phot_g_mean_mag'.split()
def save(df,p):
    tmp=p.with_suffix('.tmp')
    df.to_csv(tmp,index=False,float_format='%.17g')
    tmp.replace(p)
def read(p):
    return pd.read_csv(p,float_precision='round_trip')
def tap(q,up=None):
    import pyvo
    for i in range(4):
        try:
            service=pyvo.dal.TAPService(a.tap)
            with warnings.catch_warnings():
                warnings.filterwarnings('error',message='.*[Oo]verflow.*')
                res=service.run_async(q,uploads={'paths':Table.from_pandas(up)} if up is not None else None,maxrec=a.cap)
            if str(res.status[0]).upper()!='OK' or len(res)>=a.cap:
                raise RuntimeError('TAP result truncated: reduce batch size')
            df=res.to_table().to_pandas()
            df.columns=df.columns.str.lower()
            return df
        except Exception:
            if i==3: raise
            time.sleep(3*2**i)
def track(d):
    if d.observation_id.duplicated().any(): raise ValueError('duplicate observation_id')
    d=d.dropna(subset=['ra','dec','epoch','x_gaia','y_gaia','z_gaia']).sort_values(K+['epoch']).copy()
    g=d.groupby(K,sort=False)
    d['dt']=(d.epoch-g.epoch.transform('mean'))*86400
    d['tt']=d.dt**2
    d['dx']=((d.ra-g.ra.transform('first')+180)%360-180)*3.6e6*np.cos(np.deg2rad(g.dec.transform('mean')))
    d['dy']=(d.dec-g.dec.transform('first'))*3.6e6
    for z in 'xy': d['t'+z]=d['d'+z]*d.dt
    h=g.agg(n=('epoch','size'),t0=('epoch','mean'),lo=('dt','min'),hi=('dt','max'),
            r0=('ra','first'),dec=('dec','mean'),xx=('dx','mean'),tt=('tt','sum'),
            vx=('tx','sum'),vy=('ty','sum'),x=('x_gaia','mean'),y=('y_gaia','mean'),z=('z_gaia','mean'),
            mag=('g_mag','median'),er=('ra_error_random','median'),ed=('dec_error_random','median'),
            sr=('ra_error_systematic','median'),sd=('dec_error_systematic','median')).reset_index()
    h=h[(h.n>=5)&(h.hi-h.lo>=15)&(h.hi-h.lo<60)].copy()
    h['ra']=(h.r0+h.xx/3.6e6/np.cos(np.deg2rad(h.dec)))%360
    h['vx']/=h.tt
    h['vy']/=h.tt
    h['idx']=np.arange(len(h))
    times=g.dt.agg(lambda x: ' '.join('%.6f'%v for v in x)).rename('times').reset_index()
    h=h.merge(times,on=K)
    return h
def stars(h):
    if not len(h): return pd.DataFrame(columns=['idx']+ST)
    up=h[['idx','ra','dec']].rename(columns={'ra':'r0','dec':'d0'})
    return tap("SELECT u.idx,"+','.join('s.'+c for c in ST)+
        f" FROM TAP_UPLOAD.paths AS u JOIN {a.schema}.gaia_source AS s ON 1=CONTAINS(POINT('ICRS',s.ra,s.dec),CIRCLE('ICRS',u.r0,u.d0,{a.cone/3600:.12f}))",up)
def rank(h,s):
    if s.empty: return pd.DataFrame(columns=['p_geom','p_trigger','star'])
    u=h.merge(s.rename(columns={'source_id':'star','ra':'rs','dec':'ds'}),on='idx').drop_duplicates(['idx','star'])
    for col in K+['star']:
        if not pd.api.types.is_integer_dtype(u[col]): raise ValueError('IDs must be integers')
    r,d=np.deg2rad(u.rs),np.deg2rad(u.ds)
    yrs=2010+u.t0/365.25-u.ref_epoch
    px=u.x*np.sin(r)-u.y*np.cos(r)
    py=(u.x*np.cos(r)+u.y*np.sin(r))*np.sin(d)-u.z*np.cos(d)
    u['x0']=((u.ra-u.rs+180)%360-180)*3.6e6*np.cos(d)-yrs*u.pmra-u.parallax*px
    u['y0']=(u.dec-u.ds)*3.6e6-yrs*u.pmdec-u.parallax*py
    v=np.hypot(u.vx,u.vy)
    u['speed']=v
    u['tc']=-(u.x0*u.vx+u.y0*u.vy)/v**2
    u['b']=(u.x0*u.vy-u.y0*u.vx)/v
    u['f']=10**(.4*(u.phot_g_mean_mag-u.mag))
    u['radius']=a.radius
    u['assumed']=True
    if a.radii:
        m=read(P(a.radii)).set_index(K).radius_mas
        rr=m.reindex(pd.MultiIndex.from_frame(u[K])).to_numpy()
        u['assumed']=~np.isfinite(rr)
        u['radius']=np.where(u.assumed,a.radius,rr)
    u['sigma']=np.sqrt(a.floor**2+u.ra_error**2+u.dec_error**2+
        yrs**2*(u.pmra_error**2+u.pmdec_error**2)+u.parallax_error**2*(px**2+py**2)+
        (u.er**2+u.ed**2)*(1/u.n+u.tc**2/u.tt)+u.sr**2+u.sd**2)
    u=u.replace([np.inf,-np.inf],np.nan).dropna(subset=['sigma','tc','f','b','radius'])
    u=u[(u.radius>0)&(u.speed>0)&(u.sigma>0)].copy()
    # Isotropic position prior. Integrate the along-track interval analytically.
    def mass(l,h):
        return np.maximum(0,ndtr(h)-ndtr(l))
    st=u.sigma/u.speed
    R=u.radius
    w=mass((u.lo-2.21-u.tc)/st,(u.hi+2.21-u.tc)/st)
    u['p_geom']=w*mass((-R-u.b)/u.sigma,(R-u.b)/u.sigma)
    # Midpoint integration in conditional normal CDF space for impact parameter.
    # Event centre is restricted to the observed span. Exposure grid approximated.
    u['p_trigger']=0.
    for row in u[u.p_geom>1e-14].itertuples():
        L,H=row.lo-2.21,row.hi+2.21
        sd=row.sigma/row.speed
        q=.1*4.42*(1+row.f)
        if q>4.42: continue
        c=ndtr((-row.radius-row.b)/row.sigma)
        prob=ndtr((row.radius-row.b)/row.sigma)-c
        b=row.b+row.sigma*norm.ppf(c+(np.arange(128)+.5)*prob/128)
        half=np.sqrt(np.maximum(0,row.radius**2-b*b))/row.speed
        end=np.full_like(half,L)
        val=0.
        for t in np.fromstring(row.times,sep=' '):
            left=np.maximum(end,t-2.21-half+q)
            right=np.minimum(H,t+2.21+half-q)
            val+=np.mean(mass((left-row.tc)/sd,(right-row.tc)/sd)*(2*half>=q))
            end=np.maximum(end,right)
        u.loc[row.Index,'p_trigger']=prob*val
    return u.sort_values(['p_trigger','p_geom'],ascending=False)
def run():
    # All rows for a source are retrieved together; never split a transit at TOP.
    cfg={k:v for k,v in vars(a).items() if k not in ['goal','top','cmd','root']}
    if a.radii:
        import hashlib
        cfg['sha256']=hashlib.sha256(P(a.radii).read_bytes()).hexdigest()
    path=root/'config.json'
    if path.exists() and json.loads(path.read_text())!=cfg: raise ValueError('change of configuration: use new root')
    path.write_text(json.dumps(cfg,indent=2))
    last=-1
    total=0
    parts=[]
    j=0
    while total<a.goal:
        folder=root/f'b{j:06d}'
        folder.mkdir(exist_ok=True)
        meta=folder/'done.json'
        if not meta.exists():
            ids=folder/'ids.csv'
            if not ids.exists():
                z=tap(f'SELECT TOP {a.batch} source_id,number_mp FROM {a.schema}.sso_source WHERE source_id>{last} AND number_mp>0 ORDER BY source_id')
                if z.empty: break
                save(z,ids)
            z=read(ids)
            assert z.source_id.min()>last and z.source_id.is_unique
            raw=folder/'sso.csv'
            if not raw.exists():
                query=f"SELECT {','.join(OBS)} FROM {a.schema}.sso_observation WHERE source_id IN ("+','.join(map(str,z.source_id))+')'
                save(tap(query),raw)
            data=read(raw)
            if data.empty: raise RuntimeError('empty observation batch')
            h=track(data).merge(z,on='source_id')
            save(h,folder/'tracks.csv')
            if not set(h.source_id).issubset(set(z.source_id)): raise ValueError('invalid SSO IDs')
            sky=folder/'stars.csv'
            if not sky.exists(): save(stars(h),sky)
            s=read(sky)
            u=rank(h,s)
            save(u,folder/'rank.csv')
            tmp=folder/'done.tmp'
            tmp.write_text(json.dumps(dict(last=int(z.source_id.max()),rows=len(data),unique=len(data[K].drop_duplicates()),usable=len(h),pairs=len(s),scored=len(u))))
            tmp.replace(meta)
        info=json.loads(meta.read_text())
        assert info['last']>last
        last=info['last']
        total+=info['usable']
        parts.append(read(folder/'rank.csv'))
        print(j,info,total,flush=True)
        j+=1
    if parts:
        u=pd.concat([x for x in parts if len(x)] or parts[:1],ignore_index=True).sort_values(['p_trigger','p_geom'],ascending=False)
        save(u,root/'rank.csv')
        save(u[u.p_trigger>0].head(a.top),root/'targets.csv')
        print('usable',total,'sum of conditional trigger probabilities',u.p_trigger.sum())
    if total<a.goal: raise RuntimeError('goal not reached')
def fetch():
    from astroquery.gaia import Gaia
    failed=[]
    for sid in read(root/'targets.csv').star.unique():
        for kind in ['EPOCH_PHOTOMETRY_CCD','EPOCH_ASTROMETRY']:
            path=root/f'{sid}_{kind}.fits'
            if path.exists(): continue
            try:
                result=Gaia.load_data(ids=[int(sid)],data_release='Gaia DR4',retrieval_type=kind,
                    data_structure='INDIVIDUAL',format='votable')
                tables=[]
                for group in result.values():
                    for item in group:
                        t=item.to_table() if hasattr(item,'to_table') else item
                        if isinstance(t,Table):
                            t.rename_columns(t.colnames,[k.lower() for k in t.colnames])
                            if ('af_flux' if kind.endswith('CCD') else 'centroid_pos_al') in t.colnames:
                                tables.append(t)
                if len(tables)!=1: raise ValueError('unexpected response: '+str(list(result)))
                tmp=path.with_suffix('.tmp')
                tables[0].write(tmp,format='fits',overwrite=True)
                tmp.replace(path)
            except Exception as e:
                failed.append(dict(star=sid,kind=kind,error=repr(e)))
                print('FAILED',sid,kind,repr(e),flush=True)
    save(pd.DataFrame(failed,columns=['star','kind','error']),root/'failed.csv')
    if failed: raise RuntimeError('See failed.csv. Retry fetch to fill missing files.')
def arr(row,k):
    return np.ma.asarray(row[k],dtype=float).filled(np.nan).reshape(-1)
def extract(r):
    def load(k):
        t=Table.read(root/f'{r.star}_{k}.fits')
        t.rename_columns(t.colnames,[c.lower() for c in t.colnames])
        return t[t['source_id']==r.star]
    A=load('EPOCH_ASTROMETRY')
    F=load('EPOCH_PHOTOMETRY_CCD')
    rows=[]
    for x in A:
        t=arr(x,'obs_time_tcb')/1e9-r.t0*86400
        if np.any(np.abs(t)<60): rows.append((x,t))
    if len(rows)!=1: raise ValueError('no unique stellar transit')
    x,t=rows[0]
    y=F[F['transit_id']==x['transit_id']]
    if len(y)!=1: raise ValueError('no matching stellar photometry')
    y=y[0]
    base=[np.nanmedian(arr(w,'af_flux')) for w in F if w['transit_id']!=x['transit_id']]
    if np.isfinite(base).sum()<3: raise ValueError('need three other transits')
    scale=np.nanmedian(base)
    if not scale>0: raise ValueError('invalid baseline')
    pt=arr(y,'af_obs_time')*86400-r.t0*86400
    bt=t+arr(x,'obs_time_bary_corr')/1e9
    out=[]
    for i,v in enumerate(bt):
        if len(t)==10 and i==0: continue
        j=np.where(abs(pt-v)<.3)[0]
        if len(j)!=1 or abs(t[i])>=60: continue
        j=j[0]
        gate=arr(x,'gates')[i]
        if gate!=a.gate: continue
        out.append(dict(t=t[i],flux=arr(y,'af_flux')[j]/scale,ef=arr(y,'af_flux_error')[j]/scale,
            al=arr(x,'centroid_pos_al')[i],ea=arr(x,'centroid_pos_error_al')[i],
            angle=arr(x,'scan_pos_angle')[i],ccd=j+1,stellar_transit=int(x['transit_id']),
            dt_check=pt[j]-v,gate=gate,**{k:arr(y,k)[j+int(len(arr(y,k))==10)] for k in ['ccd_acq_flags','ccd_proc_flags','phot_ccd_proc_flags'] if k in y.colnames}))
    df=pd.DataFrame(out).dropna(subset=['t','flux','ef','al','ea','angle']) if out else pd.DataFrame()
    if df.empty or df.ccd.duplicated().any(): raise ValueError('no usable or nonunique CCD matches')
    return df[(df.ef>0)&(df.ea>0)].sort_values('t')
def model(r,d,p,occ):
    # Constant full-window foreground, moving linearly. Relative AL shift
    # includes the integral of asteroid light even when the star disappears.
    base,f,off,slope,tc,b=p
    t=d.t.to_numpy()
    half=np.sqrt(max(0,r.radius**2-b*b))/r.speed if occ else 0
    q=np.maximum(0,np.minimum(t+a.exp/2,tc+half)-np.maximum(t-a.exp/2,tc-half))/a.exp
    ang=np.deg2rad(d.angle.to_numpy())
    al=(r.vx*(t-tc)+b*r.vy/r.speed)*np.sin(ang)+(r.vy*(t-tc)-b*r.vx/r.speed)*np.cos(ang)
    return base*(1-q+f),off+slope*t+al*f/(1-q+f)
def fit(r,d):
    if len(d)<6: raise ValueError('fewer than six paired CCDs')
    ef=np.hypot(d.ef.to_numpy(),a.phot_floor)
    ea=np.hypot(d.ea.to_numpy(),a.al_floor)
    p0=np.array([1.,max(1e-6,r.f),np.median(d.al),0.,r.tc,r.b])
    widths=np.array([.05,max(.02,.3*r.f),r.sigma/r.speed,r.sigma])
    def residual(p,occ):
        f,w=model(r,d,p,occ)
        z=np.r_[(d.flux-f)/ef,(d.al-w)/ea]
        # Student t(4) data term, Gaussian priors
        return np.r_[np.sign(z)*np.sqrt(5*np.log1p(z*z/4)),((p-p0)[[0,1,4,5]])/widths]
    def solve(p,occ):
        return least_squares(residual,p,args=(occ,),bounds=([.01,1e-9,-np.inf,-np.inf,-np.inf,-np.inf],np.inf),max_nfev=800)
    null=solve(p0,False)
    trials=[solve(np.r_[null.x[:4],t,b],True) for t in [r.tc,d.t.iloc[np.argmin(d.flux.to_numpy())]]
            for b in [r.b,0.,-.65*r.radius,.65*r.radius]]
    good=[v for v in trials if v.success]
    if not good or not null.success: raise ValueError('optimizer failed')
    alt=min(good,key=lambda x:x.cost)
    d['flux_null'],d['al_null']=model(r,d,null.x,False)
    d['flux_occ'],d['al_occ']=model(r,d,alt.x,True)
    return dict(nccd=len(d),delta_score=2*(null.cost-alt.cost),tc_fit=alt.x[4],b_fit=alt.x[5],
        duration=2*np.sqrt(max(0,r.radius**2-alt.x[5]**2))/r.speed,f_fit=alt.x[1])
def analyse():
    results=[]
    for r in read(root/'targets.csv').itertuples():
        key=f'{r.source_id}_{r.transit_id}_{r.star}'
        rec=dict(key=key)
        try:
            d=extract(r)
            rec.update(fit(r,d))
            save(d,root/(key+'.csv'))
            rec['status']='REVIEW'
        except Exception as e: rec['status']=repr(e)
        results.append(rec)
        print(rec)
    save(pd.DataFrame(results),root/'fits.csv')
def main():
    global a,root
    p=argparse.ArgumentParser()
    p.add_argument('cmd',choices=['survey','fetch','fit'])
    p.add_argument('root',type=P)
    p.add_argument('--tap',default='https://gea.esac.esa.int/tap-server/tap')
    p.add_argument('--schema',default='gaiadr4')
    p.add_argument('--radii')
    for k,v in dict(goal=1000000,batch=100,top=100,cap=200000,cone=5.,floor=10.,radius=7.,gate=0,exp=4.42,phot_floor=.01,al_floor=1.).items():
        p.add_argument('--'+k,type=type(v),default=v)
    a=p.parse_args()
    root=a.root
    root.mkdir(parents=True,exist_ok=True)
    if a.cmd=='survey': run()
    elif a.cmd=='fetch': fetch()
    else: analyse()
if __name__=='__main__': main()
