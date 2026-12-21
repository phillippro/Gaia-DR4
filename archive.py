"""Public archive clients. Cache is keyed by exact URL. Never substitute mock data."""
import argparse, pathlib, hashlib, io, json, re, tarfile, time, zipfile
from datetime import datetime,timezone
from urllib.parse import urlencode
import requests
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as units

P=pathlib.Path
GA='https://gea.esac.esa.int/tap-server/tap/sync'
DL='https://gea.esac.esa.int/data-server/data'
NASA='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
VIZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
COL='source_id,ra,dec,ref_epoch,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,ruwe,radial_velocity'
FIX={'luhman-16':[5353626573566855040,5353626573563200384],
     'epsilon-indi':[6412596012147286784,6412596012148550528],
     'epsilon-eridani':[5164707970261890560]}
def get(key,url,html=False,**params):
    if params:url+='?'+urlencode(params)
    f=cache/(key+'-'+hashlib.sha256(url.encode()).hexdigest()[:16])
    if not f.exists() and not a.offline:
        for i in range(3):
            try:
                r=requests.get(url,timeout=(20,300))
                r.raise_for_status()
                b=r.content
                if not b or not html and b.lstrip()[:12].lower().startswith((b'<html',b'<!doctype',b'<?xml')):
                    raise ValueError('empty or non-data response '+str(b[:150]))
                tmp=f.with_suffix('.part')
                tmp.write_bytes(b)
                tmp.replace(f)
                f.with_suffix('.json').write_text(json.dumps(dict(url=url,utc=datetime.now(timezone.utc).isoformat(),sha256=hashlib.sha256(b).hexdigest()),indent=2))
                break
            except requests.RequestException:
                if i==2:raise
                time.sleep(2**(i+1))
    b=f.read_bytes()
    meta=json.loads(f.with_suffix('.json').read_text())
    if meta['url']!=url or hashlib.sha256(b).hexdigest()!=meta['sha256']:raise ValueError('cache mismatch')
    return b
def csv(b):
    if b[:2]==b'PK':
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            files=[n for n in z.namelist() if n.lower().endswith('.csv')]
            if len(files)!=1:raise ValueError('unexpected DataLink zip')
            b=z.read(files[0])
    d=pd.read_csv(io.BytesIO(b),dtype=str)
    d.columns=d.columns.str.lower()
    return d
def save(name,d):
    print(name,len(d),flush=True)
    d.to_csv(out/(name+'.csv'),index=False)
    return d
def tap(name,q):
    d=save(name,csv(get(name,GA,REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)))
    if len(d)==200 and 'TOP 200 ' in q:
        print('Extending cone:',name)
        return tap(name,q.replace('TOP 200 ','TOP 10000 '))
    if len(d)>=10000 and 'TOP 10000 ' in q:raise RuntimeError('Subdivide crowded cone')
    return d
def nasa(name,q):
    return save(name,csv(get(name,NASA,query=q,format='csv')))
def viz(name,table,limit=5000,**kw):
    b=get(name,VIZ,**{'-source':table,'-out.all':'','-out.max':limit,**kw})
    lines=[l for l in b.decode('utf8','replace').splitlines() if l.strip() and not l.startswith('#')]
    if len(lines)<4:raise ValueError('empty VizieR table '+name)
    d=pd.read_csv(io.StringIO('\n'.join(lines[:1]+lines[3:])),sep='\t',dtype=str)
    if len(d)>=limit and name!='pairs':raise ValueError('VizieR row cap reached: raise limit or partition query')
    return save(name,d.apply(lambda c:c.str.strip()))
def cone(name,ra,dec,r):
    return tap(name,f"SELECT TOP 200 {COL} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r}))")
def epoch(sid):
    k='epoch_'+str(int(sid))
    return save(k,csv(get(k,DL,ID=str(int(sid)),RELEASE='Gaia DR4',RETRIEVAL_TYPE='EPOCH_ASTROMETRY',FORMAT='csv',DATA_STRUCTURE='DATAMODEL_GAIA')))
def gaia_ids(ids):
    ids=list(dict.fromkeys(str(int(s)) for s in ids))
    if not ids:raise ValueError('No valid Gaia DR4 identifiers')
    return tap('gaia',f"SELECT {COL} FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(ids)})")
def lookup(d):
    if 'gaia_dr4_id' in d:
        ids=d.gaia_dr4_id.str.extract(r'(\d{12,})',expand=False).dropna().unique()[:a.limit]
        if len(ids):return gaia_ids(ids)
    for j,r in enumerate(d.dropna(subset=['ra','dec']).head(min(3,a.limit)).itertuples()):
        cone('sky_'+str(j),float(r.ra),float(r.dec),5/3600)
def download(n):
    if n in FIX:
        ids=FIX[n]
        if n=='epsilon-eridani':
            viz('rv','J/ApJS/255/8/table6',CPS='22049')
            nasa('elements',"select pl_name,pl_orbper,pl_orbtper,pl_orblper from ps where hostname='eps Eri'")
        gaia_ids(ids)
        for sid in ids:epoch(sid)
    elif n=='gj229':
        from pypdf import PdfReader
        from astropy.time import Time
        pdf=PdfReader(io.BytesIO(get('brandt','https://arxiv.org/pdf/1910.01652')))
        rows=[]
        for page in pdf.pages[:9]:
            for line in page.extract_text().splitlines():
                m=re.search(r'(\d{4}-\d{2}-\d{2})\s+(\d{4}\.\d+)\s+([.\d]+)\s+([.\d]+)\s+([.\d]+)\s+HST',line)
                if m:
                    t,sep,es,pa,ep=m.groups()
                    sep,es,pa,ep=float(sep),float(es),np.radians(float(pa)),np.radians(float(ep))
                    rows.append([Time(t).jyear,sep*np.sin(pa),np.hypot(es*np.sin(pa),sep*np.cos(pa)*ep),sep*np.cos(pa),np.hypot(es*np.cos(pa),sep*np.sin(pa)*ep)])
        if len(rows)!=6:raise ValueError('Review Brandt Table 1 version')
        save('hst',pd.DataFrame(rows,columns=['year','east','errE','north','errN']))
        epoch(2940856402123426176)
        cone('field',92.645,-21.865,.01)
        viz('hip','I/311/hip2',HIP=29295)
        tap('dr3',"SELECT TOP 20 source_id,ra,dec,parallax,pmra,pmdec FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',92.645,-21.865,0.025)) AND parallax>80")
    elif n=='wide-binaries':
        d=viz('pairs','J/MNRAS/506/2269/catalog',a.limit)
        for j,r in enumerate(d.head(min(3,a.limit)).itertuples()):
            cone('sky_'+str(j),float(r.RA_ICRS),float(r.DE_ICRS),max(.003,float(r.theta)+.003))
    elif n=='wd-accelerations':
        d=tap('wd',f"SELECT TOP {a.limit} g.source_id,g.ra,g.dec,g.parallax,g.bp_rp,g.phot_g_mean_mag,a.acceleration_ra,a.acceleration_dec,a.significance FROM gaiadr4.nss_acceleration_astro AS a JOIN gaiadr4.gaia_source AS g ON a.source_id=g.source_id WHERE g.parallax>10 AND g.bp_rp<1 AND g.phot_g_mean_mag+5*LOG10(g.parallax)-10>10+3*g.bp_rp")
        r=d.iloc[0];cone('neighbors',float(r.ra),float(r.dec),.03)
        epoch(r.source_id)
    elif n=='neutron-stars':
        b=get('atnf','https://www.atnf.csiro.au/research/pulsar/psrcat/downloads/psrcat_pkg.tar.gz')
        with tarfile.open(fileobj=io.BytesIO(b)) as t:
            s=t.extractfile(next(i for i in t if i.name.endswith('/psrcat.db'))).read().decode('latin1')
        rows=[]
        for block in s.split('@'):
            f={l.split()[0]:l.split()[1] for l in block.splitlines() if len(l.split())>=2}
            try:
                pos=SkyCoord(f['RAJ'],f['DECJ'],unit=('hourangle','deg'))
                rows.append([f['PSRJ'],pos.ra.deg,pos.dec.deg,float(f['POSEPOCH']),float(f['PMRA']),float(f['PMDEC'])])
            except (ValueError,KeyError):pass
        cat=save('pulsars',pd.DataFrame(rows,columns=['name','ra','dec','mjd','pmx','pmy']))
        for j,r in enumerate(cat.head(a.limit).itertuples()):
            cone('sky_'+str(j),r.ra,r.dec,(30+abs(2017-(2000+(r.mjd-51544.5)/365.25))*np.hypot(r.pmx,r.pmy)/1000)/3600)
    elif n=='gold' and a.catalog:
        z=pd.read_csv(a.catalog,dtype={'source_id':str})
        if not z.source_id.str.fullmatch(r'[0-9]+').fillna(False).all():raise ValueError('Expected exact DR4 IDs')
        save('local_gold',z)
        gaia_ids(z.source_id.unique()[:a.limit])
    elif n in ['gold','obliquity','direct-imaging']:
        where={'gold':'pl_bmassj>0 and st_mass>0 and st_met is not null','obliquity':'pl_projobliq is not null','direct-imaging':'pl_orbsmax>0 and pl_orbeccen>=0 and pl_orblper is not null and pl_orbtper is not null and pl_orbincl is not null and sy_plx>0'}[n]
        d=nasa('planets','select pl_name,hostname,ra,dec,gaia_dr4_id,pl_orbper,pl_bmassj,pl_bmassprov,st_mass,st_met,st_metratio,pl_projobliq,pl_projobliqerr1,pl_projobliqerr2,pl_orbincl,st_vsin,st_rotp,st_rad,pl_orbsmax,pl_orbeccen,pl_orblper,pl_orbtper,sy_plx from ps where default_flag=1 and pl_orbper>0 and '+where)
        lookup(d)
    elif n=='xray-binaries':
        viz('lmxb','J/A+A/675/A199/lmxbcat',500)
        b=get('blackcat','https://www.astro.puc.cl/BlackCAT/info.php?id=15',html=True).decode()
        def value(key):
            return float(re.search(key+r'.*?</th>\s*<td>\s*([0-9.]+)',b,re.S|re.I)[1])
        save('dynamics',pd.DataFrame([dict(K=value('radial velocity amplitude'),incl=value('Inclination angle'),hours=value('Orbital period'))]))
        cone('v404' ,306.01592,33.86719,.002)
    elif n=='kepler-long-transits':
        d=nasa('koi',"select kepid,kepoi_name,ra,dec,koi_period,koi_duration,koi_duration_err1,koi_impact,koi_smass,koi_srad from cumulative where koi_period>100 and koi_disposition='CONFIRMED' and koi_duration_err1>0 and koi_impact<1 and koi_smass>0 and koi_srad>0 order by koi_period desc")
        lookup(d)
        viz('timing','J/ApJS/225/9/table3',400000)
def setup(n):
    global a,cache,out
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=P,default=P('observed'))
    p.add_argument('--limit',type=int,default=5 if n=='neutron-stars' else 50)
    p.add_argument('--offline',action='store_true')
    p.add_argument('--stage',choices=['all','download','prepare'],default='all')
    p.add_argument('--catalog',type=P,help='Local GOLD sample with validated source_id')
    p.add_argument('--extra',type=P,help='Optional calibration table; see README')
    p.add_argument('--source',type=int,action='append',help='Additional DR4 source ID for epoch extraction')
    p.add_argument('--scenario',action='store_true',help='Explicitly allow documented model assumptions')
    p.add_argument('--pair',type=int,nargs=2,metavar=('WD','REF'),help='Verified resolved DR4 pair IDs')
    p.add_argument('--ratio',type=float,help='Reference mass divided by WD mass')
    p.add_argument('--year',type=float,default=2028.)
    a=p.parse_args()
    if not 1<=a.limit<=500: p.error('limit must be 1..500')
    out=a.out
    cache=out/'cache'
    cache.mkdir(exist_ok=True,parents=True)

def read(k):
    return pd.read_csv(out/(k+'.csv'),dtype={c:str for c in ['source_id','transit_id','Source1','Source2','gaia_dr4_id']})
def numbers(d,cols):
    return d[cols.split()].apply(pd.to_numeric,errors='coerce').replace([np.inf,-np.inf],np.nan).dropna()
def vals(value):
    return str(value).strip('()[] ').replace(',',' ').split()
def along(sid):
    d=read('epoch_'+str(sid))
    if set(d.source_id)!={str(sid)}:raise ValueError('epoch source mismatch')
    rows=[]
    for r in d.itertuples():
        fields=[vals(getattr(r,k)) for k in ('obs_time_tcb','scan_pos_angle','centroid_pos_al','centroid_pos_error_al','used_by_agis_al','ccd_proc_flags')]
        if {len(f) for f in fields}!={10}:continue
        for j,(t,pa,al,s,used,flag) in enumerate(zip(*fields)):
            if not j:continue
            try:
                row=[r.transit_id,j,float(t)/8.64e13,float(pa),float(al),float(s),float(r.parallax_factor_al),used.lower() in ['true','1'],flag]
            except ValueError:continue
            if np.isfinite(row[2:7]).all() and row[5]>0 and abs(row[4])<1e7:rows.append(row)
    f=save('ccd_'+str(sid),pd.DataFrame(rows,columns='transit ccd day pa al err pf used flag'.split()))
    if f.empty:raise ValueError('No valid AF data')
    # Keep flag columns for review. Collapse correlations within a transit conservatively.
    g=f.groupby('transit').agg(day=('day','median'),pa=('pa','median'),al=('al','median'),sig=('err','median'),pf=('pf','median'),n=('al','size'),used=('used','sum'))
    g=g[g.n>=3].sort_values('day').reset_index()
    t=(g.day-g.day.mean())/365.25
    sn,cs=np.sin(np.radians(g.pa)),np.cos(np.radians(g.pa))
    X=np.column_stack([sn,cs,t*sn,t*cs,g.pf,t*t*sn,t*t*cs])
    if len(g)<10 or np.linalg.matrix_rank(X)<7:raise ValueError('Insufficient scan coverage')
    coef=np.linalg.lstsq(X/g.sig.values[:,None],g.al/g.sig,rcond=None)[0]
    g['resid']=g.al-X@coef
    return save('transits_'+str(sid),g)
def paired(left,right):
    pairs=pd.merge_asof(left,right,on='day',direction='nearest',tolerance=30/86400,suffixes=('_a','_b')).dropna()
    pairs=pairs[~pairs.transit_b.duplicated(False)]
    return pairs[np.abs((pairs.pa_a-pairs.pa_b+180)%360-180)<.05].copy()
def need(key,columns):
    if a.extra is None:
        save(key+'_template',pd.DataFrame(columns=columns.split()))
        return None
    return numbers(pd.read_csv(a.extra),columns)
def scan(g,periods,parallax=True):
    t=(g.day-g.day.mean()).to_numpy()/365.25
    a=np.deg2rad(g.pa.to_numpy())
    u,v=np.sin(a),np.cos(a)
    cols=[u,v,u*t,v*t,u*t*t,v*t*t]
    if parallax:cols.append(g.pf.to_numpy())
    def rss(X):
        A=np.array(X).T/g.sig.to_numpy()[:,None]
        b=(g.al/g.sig).to_numpy()
        x,_,rank,_=np.linalg.lstsq(A,b,rcond=None)
        return float(np.sum((b-A@x)**2)),rank,np.linalg.cond(A)
    q,_,_=rss(cols)
    rows=[]
    for P in periods:
        phase=2*np.pi*t*365.25/P
        w,k,cond=rss(cols+[r*f(phase) for r in [u,v] for f in (np.sin,np.cos)])
        rows.append([P,q-w,k,cond])
    save('al_periods',pd.DataFrame(rows,columns=['period_days','gain','rank','condition']))

def prepare(n):
    if n in FIX:
        ids=FIX[n]
        g=[along(i) for i in ids]
        if len(ids)==2:
            h=save('paired',paired(*g))
            if len(h)<10:raise ValueError('Few paired epochs')
            if n=='luhman-16':
                v=pd.DataFrame(dict(day=h.day,pa=h.pa_a,pf=h.pf_a-h.pf_b,al=h.al_a-h.al_b,sig=np.hypot(h.sig_a,h.sig_b)))
                scan(v,np.arange(100,401,2),parallax=False)
                return pd.DataFrame(dict(day=h.day,A=h.resid_a,B=h.resid_b,errA=h.sig_a,errB=h.sig_b,inst=0))
            # Fit a common 2-D quadratic trajectory plus parallax for each mass ratio.
            t=(h.day-h.day.mean())/365.25
            s,c=np.sin(np.radians(h.pa_a)),np.cos(np.radians(h.pa_a))
            X=np.column_stack([s,c,t*s,t*c,t*t*s,t*t*c,h.pf_a])
            scores=[]
            for q in np.linspace(.1,1.5,701):
                y=(h.al_a+q*h.al_b)/(1+q)
                err=np.hypot(h.sig_a,q*h.sig_b)/(1+q)
                p=np.linalg.lstsq(X/err.values[:,None],y/err,rcond=None)[0]
                scores.append([q,np.sum(((y-X@p)/err)**2+2*np.log(err))])
            save('scan_profile',pd.DataFrame(scores,columns=['q','score']))
            return need('fixed_axis','year Ba Bb errA errB common')
        rv=read('rv')
        z0=numbers(rv,'BJD RVel e_RVel')
        save('rv_all',rv.loc[z0[z0.e_RVel>0].index])
        z=numbers(rv,'BJD RVel e_RVel SVal')
        z=z[(z.e_RVel>0)&(z.SVal>0)]
        inst=rv.loc[z.index,'Inst']
        save('rv_used',rv.loc[z.index])
        el=numbers(read('elements'),'pl_orbper pl_orbtper pl_orblper').sort_values('pl_orbtper').iloc[-1]
        save('ephemeris_used',el.to_frame().T)
        allrv=read('rv_all')
        # Profile eccentricity with instrument-specific intercepts even if SVal is absent.
        m=2*np.pi*((allrv.BJD-el.pl_orbtper)/el.pl_orbper%1)
        w=np.deg2rad(el.pl_orblper)
        scores=[]
        for e in np.arange(0,.851,.01):
            E=m.copy()
            for _ in range(25):E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
            curve=((np.cos(E)-e)*np.cos(w)-np.sqrt(1-e**2)*np.sin(E)*np.sin(w))/(1-e*np.cos(E))+e*np.cos(w)
            X=np.column_stack([pd.get_dummies(allrv.Inst,dtype=float),curve])/allrv.e_RVel.to_numpy()[:,None]
            y=allrv.RVel/allrv.e_RVel
            b=np.linalg.lstsq(X,y,rcond=None)[0]
            scores.append([e,b[-1],np.sum((y-X@b)**2)])
        save('rv_all_profile',pd.DataFrame(scores,columns=['ecc','signed_K','chi2']))
        return pd.DataFrame(dict(mean_rad=2*np.pi*((z.BJD-el.pl_orbtper)/el.pl_orbper%1),omega_rad=np.deg2rad(el.pl_orblper),rv=z.RVel,err=z.e_RVel,activity=z.SVal-z.SVal.groupby(inst).transform('mean'),inst=pd.factorize(inst)[0]))
    if n=='gj229':
        al=along(2940856402123426176)
        scan(al,np.linspace(10,15,201))
        hst=read('hst')
        t=hst.year-hst.year.mean()
        for axis,e in [('east','errE'),('north','errN')]:
            hst[axis+'_resid']=hst[axis]-np.polyval(np.polyfit(t,hst[axis],2,w=1/hst[e]),t)
        save('hst_curve',hst)
        return need('relative','year offset err inner')
    if n=='wd-accelerations':
        w=read('wd')
        w['MG']=w.phot_g_mean_mag+5*np.log10(w.parallax)-10
        w['acc_masyr2']=np.hypot(w.acceleration_ra,w.acceleration_dec)
        save('wd_rank',w.sort_values('significance',ascending=False))
        al=along(w.source_id.iloc[0])
        scan(al,365.25*np.geomspace(.3,10,161))
        if a.pair:
            if a.pair[0]==a.pair[1] or not a.ratio or a.ratio<=0: raise ValueError('Need distinct sources and positive --ratio')
            h=paired(*(along(sid) for sid in a.pair))
            if len(h)<15:raise ValueError('Not enough co-scans')
            save('pair_al',h)
            # Shared projected acceleration, separate position, PM and parallax.
            t=(h.day-h.day.mean()).to_numpy()/365.25
            z=np.zeros_like(t)
            u,v=np.sin(np.radians(h.pa_a)),np.cos(np.radians(h.pa_a))
            U,V=np.sin(np.radians(h.pa_b)),np.cos(np.radians(h.pa_b))
            cols=[np.r_[x,z] for x in [u,v,t*u,t*v,h.pf_a]]+[np.r_[z,x] for x in [U,V,t*U,t*V,h.pf_b]]
            cols.extend([np.r_[t*t*x,-t*t*y/a.ratio] for x,y in [(u,U),(v,V)]])
            y=np.r_[h.al_a,h.al_b]
            sig=np.r_[h.sig_a,h.sig_b]
            def rss(C):
                X=np.array(C).T/sig[:,None];Y=y/sig
                b=np.linalg.lstsq(X,Y,rcond=None)[0]
                return np.sum((Y-X@b)**2),np.linalg.cond(X)
            base,_=rss(cols)
            rows=[]
            for P in np.geomspace(.3,20,201):
                q,cond=rss(cols+[np.r_[x*f(2*np.pi*t/P),z] for x in [u,v] for f in [np.cos,np.sin]])
                rows.append([P,base-q,cond])
            save('pair_scan',pd.DataFrame(rows,columns=['period_yr','gain','condition']))
            return
        return need('wide','year wd ref errW errR ratio')
    if n=='wide-binaries':
        d=read('pairs')
        z=numbers(d,'sepAU Plx1 Plx2 pmRA1 pmRA2 pmDE1 pmDE2 R')
        z=z[(z.Plx1>0)&(z.Plx2>0)&(z.sepAU>0)]
        # For the first three fields, retain every possible DR4 association, not only nearest.
        matches=[]
        for j,r in enumerate(d.head(min(3,a.limit)).itertuples()):
            sky=read('sky_'+str(j))
            for component,ra,dec,mu,mv in [(1,r.RA_ICRS,r.DE_ICRS,r.pmRA1,r.pmDE1),(2,r.RA2deg,r.DE2deg,r.pmRA2,r.pmDE2)]:
                yr=sky.ref_epoch-2016.
                east=((sky.ra-ra+180)%360-180)*3.6e6*np.cos(np.deg2rad(dec))-mu*yr
                north=(sky.dec-dec)*3.6e6-mv*yr
                cand=sky.assign(pair=j,component=component,separation_mas=np.hypot(east,north))
                matches.append(cand[cand.separation_mas<1000])
        save('dr4_candidates',pd.concat(matches))
        k=9.48094 # twice 4.74047 km/s, divided below by the sum of parallaxes
        k=k/(z.Plx1+z.Plx2)
        save('kinematics',pd.DataFrame(dict(row=z.index,east=k*(z.pmRA2-z.pmRA1),north=k*(z.pmDE2-z.pmDE1),au=z.sepAU,R=z.R)))
        v=read('kinematics')
        if a.extra:v=v.merge(need('corrections','row msun perspE perspN'),on='row',validate='one_to_one')
        elif a.scenario:v=v.assign(msun=1.4,perspE=0.,perspN=0.)
        else:return need('corrections','row msun perspE perspN')
        return v.assign(flag=(v.R>.01).astype(int))
    if n=='neutron-stars':
        rows=[]
        for j,r in enumerate(read('pulsars').head(a.limit).itertuples()):
            for s in read('sky_'+str(j)).itertuples():
                dt=s.ref_epoch-(2000+(r.mjd-51544.5)/365.25)
                dx=((s.ra-r.ra+180)%360-180)*3600*np.cos(np.deg2rad(r.dec))
                dy=(s.dec-r.dec)*3600
                rows.append([j,r.name,s.source_id,dx,dy,r.pmx,r.pmy,dt])
        v=save('candidates',pd.DataFrame(rows,columns='pid name source_id dx dy pmx pmy dt'.split()))
        # Gaia coordinate already at destination epoch; propagate ONLY pulsar.
        if a.extra:return v.merge(pd.read_csv(a.extra,dtype={'source_id':str}),on=['pid','source_id'],validate='one_to_one')
        if a.scenario:return v.assign(err=.3)
        return need('errors','pid source_id err')
    if n=='xray-binaries':
        d=read('lmxb')
        row=d[d.Name=='GS 2023+338'].iloc[0]
        g=read('v404')
        g['sep']=3600*np.hypot((g.ra-row.RA_ICRS)*np.cos(np.radians(row.DE_ICRS)),g.dec-row.DE_ICRS)
        g=save('counterparts',g.sort_values('sep'))
        if g.iloc[0].sep>.5 or (g.sep<.5).sum()!=1:raise ValueError('ambiguous V404')
        b=read('dynamics').iloc[0]
        if abs(b.hours/24-row.Porb)>.01: raise ValueError('Check orbital period')
        # Spectroscopic constraint only. Do not fit a made-up photocentre.
        from scipy.optimize import brentq
        f=1.03615e-7*b.hours/24*b.K**3
        mass=brentq(lambda m:m**3*np.sin(np.deg2rad(b.incl))**3/(m+row.Mopt)**2-f,0,200)
        save('conditional_mass',pd.DataFrame([dict(f_msun=f,mass_msun=mass,incl=b.incl,K=b.K,donor=row.Mopt,ecc_assumed=0)]))
        m=need('spectroscopy','K ecc incl disc alpha err')
        if m is None:return
        return m.assign(P=row.Porb,donor=row.Mopt,plx=g.iloc[0].parallax)
    if n=='kepler-long-transits':
        d=read('koi')
        v=read('timing')
        z=numbers(v,'KOI tn O-C Out Over')
        z=z[(z.Out==0)&(z.Over==0)]
        z['time']=2454900+z.tn+z['O-C']/1440
        rows=[]
        for r in d.itertuples():
            t=z[np.isclose(z.KOI,float(r.kepoi_name[1:]),rtol=0,atol=.0001)].time.sort_values()
            if len(t)>=2:rows.append([r.kepid,r.kepoi_name,t.iloc[0],t.iloc[-1],r.koi_duration,r.koi_duration_err1,1.408*r.koi_smass/r.koi_srad**3,r.koi_impact,len(t)])
        v=save('pairs',pd.DataFrame(rows,columns='kepid koi t1 t2 duration_h err_h rho b measured'.split()))
        if a.extra:v=v.merge(pd.read_csv(a.extra),on='koi',validate='one_to_one')
        elif a.scenario:v=v.assign(alpha1=0.,alpha_obs=0.,err_mas=1.)
        else:return need('amplitude','koi alpha1 alpha_obs err_mas')
        return v.assign(after=2451545+(a.year-2000)*365.25,nmax=20)
    if n=='gold' and a.catalog:
        g=read('local_gold').merge(read('gaia'),on='source_id',how='left',validate='many_to_one',suffixes=('','_dr4'))
        save('gold_linked',g)
        z=numbers(g,'mass period q feh eff selected')
        if (z[['mass','period','q','eff']]<=0).any().any() or len(z)!=len(g):raise ValueError('Invalid local GOLD rows')
        return z
    d=read('planets')
    d['row']=d.index
    if (out/'gaia.csv').exists():
        d['source_id']=d.gaia_dr4_id.str.extract(r'(\d{12,})',expand=False)
        d=d.merge(read('gaia'),on='source_id',how='left',validate='many_to_one',suffixes=('','_dr4'))
        save('linked',d)
    if n=='gold':
        v=d[(d.pl_bmassprov=='Mass')&(d.st_metratio=='[Fe/H]')&(d.pl_bmassj>0)]
        v=save('comparison',pd.DataFrame(dict(row=v.row,mass=v.st_mass,period=v.pl_orbper,q=v.pl_bmassj*.000954588/v.st_mass,feh=v.st_met,host=v.hostname)))
        if a.extra:return v.merge(need('selection','row eff selected'),on='row',validate='one_to_one')
        if a.scenario:return v.assign(eff=1.,selected=1)
        return need('selection','row eff selected')
    if n=='obliquity':
        v=numbers(d,'row pl_projobliq pl_projobliqerr1 pl_projobliqerr2 pl_orbincl')
        v=save('angles',pd.DataFrame(dict(id=v.row,lam=v.pl_projobliq,errLam=(v.pl_projobliqerr1.abs()+v.pl_projobliqerr2.abs())/2,orbit=v.pl_orbincl)))
        if a.extra:return v.merge(need('spin','id spin errSpin outer selection'),on='id',validate='one_to_one')
        if a.scenario:return v[v.errLam>0].assign(spin=90.,errSpin=10.,outer=90.,selection=1.)
        return need('spin','id spin errSpin outer selection')
    v=numbers(d,'row pl_orbper pl_orbsmax pl_orbeccen pl_orbincl pl_orblper pl_orbtper sy_plx')
    v=save('orbits',pd.DataFrame(dict(target=v.row,P=v.pl_orbper/365.25,a=v.pl_orbsmax,e=v.pl_orbeccen,i=v.pl_orbincl,omega=v.pl_orblper,tp=2000+(v.pl_orbtper-2451545)/365.25,plx=v.sy_plx)))
    v=v[v.e<1]
    if a.extra:return v.merge(need('instrument','target year dm iwa owa limit slope'),on='target',validate='one_to_many')
    if a.scenario:return v.assign(year=a.year,dm=12.,iwa=100.,owa=700.,limit=10.,slope=5.)
    return need('instrument','target year dm iwa owa limit slope')

def run(n):
    setup(n)
    if a.scenario and a.extra:raise ValueError('Choose scenario OR extra')
    config=out/'run.json'
    if a.catalog and (n!='gold' or a.extra or a.scenario):raise ValueError('Use --catalog alone for GOLD')
    settings=dict(project=n,limit=a.limit,catalog_sha256=hashlib.sha256(a.catalog.read_bytes()).hexdigest() if a.catalog else None)
    if config.exists() and json.loads(config.read_text())!=settings:raise ValueError('Different sample: use a fresh --out')
    config.write_text(json.dumps(settings))
    if a.pair and n!='wd-accelerations':raise ValueError('--pair only applies to wd-accelerations')
    if a.extra and n in ('luhman-16','epsilon-eridani'):raise ValueError('Use --input for independently prepared files')
    if a.extra and a.stage=='download':raise ValueError('--extra needs prepare stage')
    if a.stage!='prepare':
        download(n)
        for sid in (a.source or [])+(a.pair or []):epoch(sid)
    if a.stage=='download':return
    if a.stage=='prepare' and not a.offline:
        print('Local preparation only')
    if a.scenario and n not in ('gold','obliquity','wide-binaries','direct-imaging','kepler-long-transits','neutron-stars'):raise ValueError('No scenario mode for this project')
    for sid in a.source or []:along(sid)
    d=prepare(n)
    if d is None and a.pair:return
    if d is None:
        print('See *_template.csv and README before running analysis.py')
        return
    if d.empty:raise ValueError('No matching analysis rows')
    if (d.filter(regex='^err')<=0).any().any():raise ValueError('Uncertainties must be positive')
    if not np.isfinite(d.select_dtypes(include='number').values).all(): raise ValueError('Non-finite model input')
    save('scenario' if a.scenario else 'input',d)
