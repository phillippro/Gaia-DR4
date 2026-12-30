"""Audit all 89 fields against DR17 and calibrate nightly APOGEE differences.

Match the input target coordinates at J2000 and at the observing date.
Reduce repeated visits only once, independently of duplicated search boxes.
Estimate dispersions and offsets from *other* stars on those plates.
"""
from sloan_data import *
from scipy.stats import chi2
from urllib.parse import unquote
import re
from math import sqrt
LCO=EarthLocation.from_geodetic(-70.6926*u.deg,-29.0146*u.deg,2380*u.m)
where={'apo25m':APO,'lco25m':LCO}
EXT=('w11','w28','w32','lp465','futau')
def audit():
    files=rd(ROOT/'survey_urls.csv')
    assert len(files)==len({r['file']for r in files})==48
    grid={'apo':[],'sloan':[]};out=[]
    for x in files:
        f=ROOT/x['file'];b=f.read_bytes()
        z=dict(**x,sha256=hashlib.sha256(b).hexdigest(),bytes=len(b),hdus=0,checks=0)
        if f.suffix=='.fits':
            with fits.open(f)as H:
                H.verify('exception');z['hdus']=len(H)
                for h in H:
                    for k in ('CHECKSUM','DATASUM'):
                        if k in h.header:
                            assert (h.verify_checksum() if k=='CHECKSUM' else h.verify_datasum())==1
                            z['checks']+=1
                assert len(b)%2880==0 and H[-1].fileinfo()['datLoc']+H[-1].fileinfo()['datSpan']==len(b)
        elif f.name.startswith('survey_'):
            q=unquote(x['url'])
            p=re.findall(r'ra BETWEEN ([.\d-]+) AND ([.\d-]+) AND dec BETWEEN ([.\d-]+) AND ([.\d-]+)',q)
            k=f.stem.split('_')[1]
            grid[k].extend([list(map(float,d))for d in p])
            assert k in ('apo','sloan') and 0<len(p)<=13
        out.append(z)
    summary('field_files',out)
    assert grid['apo']==grid['sloan'] and len(grid['apo'])==158
    G=rd(ROOT/'gaia.csv')
    I={r[k+'_id']:(r['id'],k)for r in rd(OUT/'overview.csv') for k in 'AB'if r[k+'_id']}
    assert len(G)==len(I)==158 and {r['source_id'] for r in G}==set(I)
    def trajectory(g,year):
        d=float(g['dec']);dt=(year-float(g['ref_epoch']))/3.6e6
        return (float(g['ra'])+dt*float(g['pmra']or 0.)/np.cos(np.deg2rad(d)),d+dt*float(g['pmdec']or 0.))
    def sep(g,ra,dec,yr):
        x,y=trajectory(g,yr)
        return 3600.*np.hypot(np.cos(np.deg2rad(y))*(x-ra),y-dec)
    def closest(r,yr):
        a,b=map(float,[r['ra'],r['dec']])
        ls=[]
        for g in G:
            d0=sep(g,a,b,2000.);dt=sep(g,a,b,yr)
            ls.append((min(dt,d0),g['source_id'],dt,d0))
        ls.sort()
        d,source,dt,d0=ls[0]
        k,side=I[source]
        return dict(key=k,side=side,source_id=source,d2000=d0,dobs=dt,closest=d,second=ls[1][0],
                    spatial=int(d<2. and ls[1][0]>=2.))
    areas=[]
    for g in G:
        id=g['source_id'];key,side=I[id]
        def fits_area(v):
            a,b,c,d=v
            return all(a<=x<=b and c<=y<=d for x,y in [trajectory(g,yr)for yr in (1998.,2021.)])
        count=sum(map(fits_area,grid['apo']))
        assert count,(key,side)
        areas.append(dict(key=key,side=side,boxes=count,has_pm=int(bool(g['pmra'])),**g))
    summary('coverage',areas)
    def merge(name):
        x={};cnt=defaultdict(int)
        for j in range(13):
            for r in rows('survey_'+name+'_'+str(j)):
                label=tuple(r.values()) if name=='apo'else r['specObjID']
                if label in x:assert x[label]==r
                x[label]=r;cnt[label]+=1
        return [(r,cnt[u])for u,r in x.items()]
    A=[];O=[]
    for r,copies in merge('apo'):
        z=closest(r,2000.)
        assert z['spatial']
        A.append(dict(**z,copies=copies,**r))
    for r,copies in merge('sloan'):
        yr=2000.+(float(r['mjd'])-51544.5)/365.25
        z=closest(r,yr)
        O.append(dict(**z,copies=copies,**r,velocity=C*float(r['z']),formal=C*float(r['zErr']),
             unflagged=int(z['spatial']and r['class']=='STAR' and r['zWarning']=='0'and float(r['zErr'])>0.)))
    summary('sources',A);summary('optical_field',O)
    print('apStar',len(A),'optical',len(O),'spatial',sum(x['spatial']for x in O),
        'unflagged',sum(x['unflagged']for x in O),flush=True)
    T=rows('newv69')+rows('extra69')
    labels={r['apogee_id']for r in A}
    assert len(T)==len({r['visit_id']for r in T})==31 and labels=={r['apogee_id']for r in T}
    assert sum(int(r['nvisits'])for r in A)==len(T)
    dup=rd(S/'multiples'/'j1559'/'spectra'/'manifest.csv')
    prior=rd(OUT/'sdss_visits.csv')
    B=[];by=defaultdict(list)
    for r in sorted(T,key=lambda e:e['jd']):
        jd=float(r['jd'])
        z=closest(r,2000.+(jd-2451545.)/365.25)
        k=z['key']
        assert z['spatial'] and r['apogee_id'] in {a['apogee_id']for a in A if a['source_id']==z['source_id']}
        target=SkyCoord(float(r['ra'])*u.deg,float(r['dec'])*u.deg)
        obs=Time(jd,format='jd',scale='utc',location=where[r['telescope']])
        t=obs.tdb+obs.light_travel_time(target)
        bc=target.radial_velocity_correction(obstime=obs).to_value(u.km/u.s)
        sec=2.*(jd-Time(r['dateobs'],format='isot',scale='utc').jd)*86400.
        use=k in EXT
        if k=='j1559':assert any(h['visit']==r['visit_id']and h['table_flags']==r['starflag']for h in dup)
        if k=='w23':assert any(h['visit']==r['visit_id']and abs(float(h['v'])-float(r['vhelio']))<1.e-8 for h in prior)
        dur=frames=bc_short=bc_start=None
        if use:
            assert z['side']=='A'and 0.<sec<43200.,(k,sec)
            with fits.open(ROOT/r['file'])as H:
                assert len(H)==12 and all(h.data.shape==(3,4096)for h in H[1:9])
                m=H[0].header
                dur=2.*float(m['EXPTIME']);frames=int(m['NCOMBINE'])
                assert 0.<dur and .8<sec/dur<2.,(k,sec,dur)
                assert int(m['MJD5'])==int(r['mjd']) and abs(m['JD-MID']-jd)<.00001
                assert abs(float(r['snr'])-m['SNR'])<.01
                assert max(abs(float(r[k])-m[k.upper()])for k in ('ra','dec'))<.000001
            assert abs(float(r['vrel'])+float(r['bc'])-float(r['vhelio']))<.00002
            start=Time(r['dateobs'],format='isot',scale='utc',location=where[r['telescope']])
            bc_start=target.radial_velocity_correction(obstime=start).to_value(u.km/u.s)
            test_time=start+(.25*dur)*u.s
            bc_short=target.radial_velocity_correction(obstime=test_time).to_value(u.km/u.s)
            assert np.isfinite(bc)and abs(bc-float(r['bc']))<.2,(k,bc,r['bc'])
        u0=dict(**z,**r,use=int(use),tdb=t.jd,tcb=t.tcb.jd,tRC=t.tcb.jd-2455197.5,
            span=sec,light=dur,frames=frames,bc_short=bc_short,bc_start=bc_start,bc_check=bc,bc_delta=bc-float(r['bc']),xc_delta=float(r['xcorr_vhelio'])-float(r['vhelio']))
        B.append(u0)
        if use:by[k].append(u0)
    summary('field_visits',B)
    assert len(by)==5 and sum(len(x)for x in by.values())==19
    return by
def plate(by):
    from scipy.optimize import nnls
    data=rows('plate69')
    assert len(data)==len(set(r['visit_id']for r in data))==5025
    orig={r['visit_id']:r for r in data};T=[];field=[];a=[];c=[];tags=[]
    for key in EXT:
        g=by[key];u=len(g);m=[r['mjd']for r in g];pairs=list(combinations(range(u),2))
        names=set(r['apogee_id']for r in g)
        assert len(names)==1 and len(set(m))==u
        for z in g:
            r=orig[z['visit_id']]
            assert all(r[t]==z[t]for t in r)
        def extract(rule):
            d=defaultdict(dict)
            for r in data:
                if r['mjd']not in m or r['apogee_id'] in names or not quality(r,rule):continue
                i=m.index(r['mjd'])
                assert r['plate']==g[i]['plate'] and i not in d[r['apogee_id']]
                d[r['apogee_id']][i]=float(r['vhelio']),float(r['vrelerr'])
            return d
        def robust(d,rule):
            obs=[];disp=[];W=[];H=[];base=[]
            for i,j in pairs:
                t=[(z[j][0]-z[i][0],np.hypot(z[i][1],z[j][1]))for z in d.values() if j in z and i in z]
                if len(t)<6:continue
                y,dy=np.array(t).T;offset=np.median(y);dev=abs(y-offset);s=1.4826*np.median(dev)
                lo=0.;hi=1.
                for step in range(44):
                    k=.5*(lo+hi)
                    if 1.4826*np.median(dev/np.sqrt(dy**2+2.*k*k))>1.:lo=k
                    else:hi=k
                H.append(np.eye(u)[j]-np.eye(u)[i])
                W.append(np.sqrt(len(y))/(1.2533*s))
                obs.append(offset);disp.append(hi)
                v=dict(key=key,rule=rule,i=i,j=j,mjd0=m[i],mjd1=m[j],n=len(y),offset=offset,mad=s,formal=np.median(dy),
                    extra=hi,standard=1.4826*np.median(dev/dy),formal_se=1./W[-1],
                    target=float(g[j]['vhelio'])-float(g[i]['vhelio']))
                base.append(v)
            if not H or np.linalg.matrix_rank(H)!=u-1:return
            W=np.asarray(W)
            H=np.array(H);W/=W.mean()
            proj=np.linalg.pinv(W[:,None]*H)*W[None,:]
            zero=proj@obs
            assert abs(zero.mean())<1.e-8
            pernight=np.sqrt(nnls(W[:,None]*abs(H),2.*W*np.square(disp))[0])
            for b,u0 in zip(base,H@zero):
                b['consistent']=u0;b['corrected']=b['target']-u0
            field.extend(base)
            for z,r in enumerate(g):
                tags.append(dict(key=key,rule=rule,i=z,mjd=m[z],zero=zero[z],floor=np.median(disp),nnls=pernight[z],
                           controls=len(d),common=sum(len(t)==u for t in d.values())))
            return zero,pernight,float(np.median(disp)),proj
        d=extract('main')
        zero,other,floor,proj=robust(d,'main')
        for rule in ('cool','bright','precise','narrow'):robust(extract(rule),rule)
        # Resample whole stars. This respects correlations between pairs
        # that share stars and between the corrections inferred for visits.
        rng=np.random.default_rng(103924+EXT.index(key))
        names0=sorted(k for k,x in d.items()if len(x)>1)
        dr=rng.integers(len(names0),size=(2048,len(names0)))
        draws=[]
        for i,j in pairs:
            y=np.array([d[b][j][0]-d[b][i][0] if i in d[b]and j in d[b]else np.nan for b in names0])
            assert np.isfinite(y).sum()>=10
            draws.append(np.nanmedian(y[dr],axis=1))
        delta=np.array(draws).T@proj.T
        ok=np.isfinite(delta).all(1)
        assert ok.mean()>.99
        C=np.cov(delta[ok].T)
        assert max(abs(C.sum(axis=1)))<1.e-8
        v=np.array([float(r['vhelio'])for r in g])
        e=np.array([float(r['vrelerr'])for r in g])
        # Avoid artificially small extra noise if E < formal errors.
        # The free-dispersion and wide alternatives address stellar jitter.
        add=max(.030,floor)
        for i,r in enumerate(g):
            t={k:r[k]for k in 'key source_id apogee_id visit_id file mjd jd bc snr starflag span light tRC plate bc_delta'.split()}
            t.update(i=i,v=v[i],error=e[i],zero=zero[i],v_cal=v[i]-zero[i],night=sqrt(C[i,i]),raw_floor=floor,extra=add,
                alternate=other[i],sigma=np.sqrt(e[i]**2+C[i,i]+add**2))
            a.append(t)
            for j in range(u):c.append(dict(key=key,i=i,j=j,cov=C[i,j]))
        for rule,y,cov in [('published',v,np.diag(e**2)),('raw',v,np.diag(e**2+add**2)),
            ('cal',v-zero,C+np.diag(e**2+add**2)),('wide',v-zero,C+np.diag(e**2+.25**2)),
            ('night',v-zero,C+np.diag(e**2+np.maximum(.03,other)**2))]:
            H=np.eye(u)[1:]-np.eye(u)[0]
            s=H@cov@H.T;z=H@y
            v0=z@np.linalg.solve(s,z)
            T.append(dict(key=key,n=u,variant=rule,floor=add,offset=np.ptp(zero),baseline=float(g[-1]['jd'])-float(g[0]['jd']),
                    range=np.ptp(y),X2=v0,df=u-1,p=chi2.sf(v0,u-1),max_delta=abs(z).max(),flags=sum(r['starflag']!='0'for r in g)))
            if rule=='cal':print(key,'n',u,'scatter',add, 'raw span',np.ptp(v),'span',np.ptp(y),'constant p',T[-1]['p'],flush=True)
    for k,v in [('field_pairs',field),('field_levels',tags),('field_cal',a),('field_cov',c),('field_constant',T)]:summary(k,v)
if __name__=='__main__':
    plate(audit())
