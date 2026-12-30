"""Calibrate RVS against the observed astrometric displacement in DR4.

Use a comparison set chosen without the fitted coupling. A linear
astrometric solution used in wavelength calibration is not observed
here. Eliminate any shift in its five parameters and a colour term
before comparing the *remaining curvature* to velocities. The NSS
period supplies the clock. Neither its RV amplitude nor its fitted
astrometric residuals are added as independent observations.
"""
from epochs import arr,sha,rd,save,P,np,Y
from pathlib import Path
from urllib.parse import quote
import os,sys,subprocess
from collections import defaultdict
H=P/'rvs_control'/'reference'
TAP='https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY='
DATA='https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE='
def get(path,url,header):
    if not path.exists():
        sub=path.with_suffix('.part')
        subprocess.run(['curl','-L','-fsS','--connect-timeout','15','--max-time','220','-o',str(sub),url],check=True)
        assert header in sub.open().readline(),path
        sub.rename(path)
    assert header in path.open().readline()
    return dict(file=path.name,url=url,sha256=sha(path),bytes=path.stat().st_size)
def query(code):
    records=[get(H/f'{code}.csv',TAP+quote((H/f'{code}.adql').read_text().strip(),safe=''),'source_id')]
    rows=rd(H/f'{code}.csv')
    assert len(rows)==len({r['source_id']for r in rows})>0
    for j in range(0,len(rows),10):
        s=','.join(q['source_id']for q in rows[j:j+10])
        for k,t in [('a','EPOCH_ASTROMETRY'),('v','EPOCH_PARAMETERS_RVS_SINGLE')]:
            url=DATA+t+'&RELEASE=Gaia+DR4&ID='+s+'&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
            f=H/f'{code}_{k}_{j//10}.csv'
            rec=get(f,url,'source_id')
            data=rd(f);ok={r['source_id']for r in data}
            assert ok<=set(s.split(','))
            print(code,k,j,len(ok),len(data),flush=True)
            records.append(rec)
    save(H/f'resources_{code}.csv',records)
if __name__=='__main__'and sys.argv[1]=='get':
    for k in sys.argv[2:]:query(k)
def observation(row):
    t,y,e,h,cf,ac=map(lambda z:arr(row[z]),('obs_time_tcb','centroid_pos_al','centroid_pos_error_al','scan_pos_angle','colour_factor_al','used_by_agis_al'))
    ok=(ac==1.)&(t>0.)&(e>0.)&np.isfinite(t+y+e+h+cf)
    if not ok.any():return
    w=e[ok]**-2
    def av(z):return w@z[ok]/w.sum()
    v=av(y)
    ang=np.radians(h)
    day=(av(t)+float(row['obs_time_bary_corr']))/8.64e13
    return dict(tid=row['transit_id'],source_id=row['source_id'],day=day,y=v,u=av(np.sin(ang)),v=av(np.cos(ang)),
       colour=av(cf),pf=float(row['parallax_factor_al']),n=ok.sum(),formal=w.sum()**-.5,chi=w@((y[ok]-v)**2)/max(1,sum(ok)-1))
def flag(row):
    # DR4 STAMTA section 6.4.6. Parse decimal strings as integers to
    # preserve the lowest bits of the 64-bit field.
    value=row['radial_velocity_status']
    return (int(value)>>54)&1 if value else -1
def RV(row):
    if row['rv_validity_flag']!='true':return
    y,e=[float(row[k])for k in ('radial_velocity','radial_velocity_error')]
    if not np.isfinite(y+e)or e<=0:return
    return dict(tid=row['transit_id'],source_id=row['source_id'],vday=float(row['obs_time_rv']),rv=y,err=e,processed=flag(row),solution=row['solution_id'],
        correction=float(row['rv_systematic_corr']or 0.),bary=float(row['rad_vel_bary_corr']or 0.),out=row['outlier_status'],
        sb2=int(row['rv_assumed_sb2']=='true'),grvs=row['grvs_mag'])
def orbit(nss,t,u,v):
    ep,p,e=[float(nss[k])for k in ('t_periastron','period','eccentricity')]
    M=2.*np.pi*(t-ep)/p
    E=M+.75*np.sign(np.sin(M))*e
    for _ in range(15):
        step=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
        E-=step
        if np.max(abs(step))<5.e-14:break
    assert np.max(abs(E-e*np.sin(E)-M))<1.e-9
    c=np.cos(E);s=np.sin(E)
    o,w,i=np.deg2rad([float(nss[k])for k in ('pos_ascending_node','arg_periastron','inclination')])
    x=np.sqrt(1.-e*e)*s
    h=(c-e)*np.cos(w)-x*np.sin(w)
    k=((c-e)*np.sin(w)+x*np.cos(w))*np.cos(i)
    sky=float(nss['semi_major_axis'])*(u*(np.sin(o)*h+np.cos(o)*k)+v*(np.cos(o)*h-np.sin(o)*k))
    kepler=np.c_[(1.-e*e)*c,-x]/(1.-e*c[:,None])
    return sky,kepler
def matrix(m):
    t=np.array([float(v['day']) for v in m])-7.5*Y
    def c(k):return np.array([float(v[k])for v in m])
    u,v=c('u'),c('v')
    return t,np.c_[u,v,u*t/Y,v*t/Y,c('pf'),c('colour')],c('y')
def pack(nss,meta,ast,vel):
    a=sorted(ast,key=lambda r:float(r['day']))
    if len(a)<12:return [],{}
    t,X,y=matrix(a)
    def center(z):return z-X@np.linalg.lstsq(X,z,rcond=None)[0]
    obj,_=orbit(nss,t,X[:,0],X[:,1])
    s=center(obj);r=center(y)
    shape=float(s@r/(s@s))
    out=[];vk={q['tid']:q for q in vel}
    assert len(vk)==len(vel)
    for j,v in enumerate(a):
        if v['tid']not in vk:continue
        h=vk[v['tid']]
        assert h['source_id']==v['source_id']
        q=dict(**meta,**v)
        q.update(h)
        q.update(dt_s=86400.*(h['vday']-float(v['day'])),al=r[j],model_al=s[j],full=obj[j])
        # AF positions and RVS have distinct times and fiduciary lines.
        assert abs(q['dt_s'])<110.,(q['dt_s'],q['source_id'])
        out.append(q)
    flags=set(u['processed']for u in vel)
    sol=set(u['solution']for u in vel)
    a=dict(**meta,source_id=nss['source_id'],processed=next(iter(flags))if len(flags)==1 else -1,
       solution=' '.join(sorted(sol)),period=nss['period'],a=nss['semi_major_axis'],ecc=nss['eccentricity'],
       nA=len(ast),nV=len(vel),matched=len(out),sky=np.std(r),predicted=np.std(s),physical=shape,
       sky_error=np.sqrt(np.mean((r-shape*s)**2)),sky_mad=np.median(abs(r-shape*s))/.67449)
    return out,a
def source(code):
    cat=rd(H/f'{code}.csv')
    ast=defaultdict(list);vel=defaultdict(list)
    for rec in rd(H/f'resources_{code}.csv')[1:]:
        file=H/rec['file']
        assert rec['sha256']==sha(file)
        sky=('_a_'in rec['file'])
        for row in rd(file):
            q=observation(row)if sky else RV(row)
            if q is None:continue
            (ast if sky else vel)[row['source_id']].append(q)
    for nss in cat:
        key=nss['source_id']
        meta=dict(code=code,sub=key,origin=nss['radial_velocity_origin'],class0=nss['solution_type'],
              mag=nss['phot_g_mean_mag'],sb2flag=nss['rv_assumed_sb2'],peaks=nss['ipd_frac_multi_peak'])
        yield nss,*pack(nss,meta,ast[key],vel[key])
def targets():
    for key in ['w05','w07','w13']:
        sid=next(v['a_id']for v in rd(P/'targets.csv') if v['key']==key)
        cat=[v for v in rd(P/'data/nss_two_body_orbit.csv')if v['source_id']==sid]
        nss=next((r for r in cat if r['solution_type']=='AstroSpectroSB1'),cat[0])
        if not nss['semi_major_axis']:continue
        r=next(u for u in rd(P/'data/gaia.csv')if u['source_id']==sid)
        meta=dict(code='targets',sub=key,origin=r['radial_velocity_origin'],class0=nss['solution_type'],
              mag=r['phot_g_mean_mag'],sb2flag=r['rv_assumed_sb2'],peaks=r['ipd_frac_multi_peak'])
        a=[dict(tid=u['transit_id'],**{k:u[k]for k in ('source_id','day','u','v','y','colour','pf','n','formal','chi')})for u in
            rd(P/'input'/f'{key}.csv') if u['body']=='A'and u['mode']=='agis']
        b=list(filter(None,map(RV,rd(P/'data/surveys'/f'{key}prv.csv'))))
        yield nss,*pack(nss,meta,a,b)
def partial(X,z,y,s,extras=False):
    # Least squares after whitening and projection with independent
    # verification by solving the unprojected full design.
    u=X/s[:,None]
    U,d,V=np.linalg.svd(u,full_matrices=False)
    good=d>max(d)*1.e-8
    if sum(good)+3>=len(u):return
    U=U[:,good]
    def rem(x):return (x/s)-U@(U.T@(x/s))
    x=rem(z);b=rem(y);D=x@x
    if D<1.e-8:return
    a=x@b/D
    t=b-a*x
    h=np.sum(U*U,axis=1)+x*x/D
    diag=np.linalg.lstsq(np.column_stack((u,z/s)),y/s,rcond=1.e-8)[0]
    check=abs(a-diag[-1])
    assert check<2.e-6,check
    noise=np.sqrt((t@t)/(len(x)-sum(good)-1.))
    f=1./np.sqrt(D)
    score=x*t/(np.maximum(1.-h,1.e-7)*D)
    cal=dict(estimate=a,formal=f,noise=noise,hc3=np.linalg.norm(score),error=max(f,noise*f,np.linalg.norm(score)),
          rank=sum(good)+1,max_h=max(h),test=check,dof=len(x)-sum(good)-1,
          vrms=np.sqrt(np.mean((s*t)**2)),s0=np.std(s*b),x0=np.std(s*x),min_drop=a-max(score),max_drop=a-min(score))
    for key,g in [('plus',.146),('minus',-.146)]:
        cal[key]=g*a*D-.5*g*g*D
    if extras:return cal,t*s,x*s,b*s,score
    return cal
def analyse(nss,points,base,kind='published',data=None):
    if len(points)<12:return [],[]
    if data is not None:
        points=[dict(r,rv=data[r['tid']][0],err=data[r['tid']][1]) for r in points if r['tid']in data]
        if len(points)<12:return [],[]
    t,X,s=matrix(points)
    def c(k):return np.array([float(v[k])for v in points])
    h,V=orbit(nss,c('vday')-7.5*Y,X[:,0],X[:,1])
    y=c('rv');e=c('err')
    one=np.ones(len(t));x=c('al');z=c('model_al')
    A=np.c_[one,V];Z=np.c_[A,X]
    out=[];more=[]
    for name,B,q,w in [('static',A,x,e),('full',Z,x,e),('model',Z,z,e),('basic',np.c_[A,X[:,:5]],x,e),('linear',np.c_[Z,t/Y],x,e),
          ('annual',np.c_[Z,np.sin(2*np.pi*t/Y),np.cos(2*np.pi*t/Y)],x,e),
          ('system',np.c_[Z,c('correction'),c('bary')],x,e),('equal',Z,x,np.full(len(t),np.median(e)))]:
        result=partial(B,q,y,w,True)
        if result is None:continue
        d,err,res,response,a=result
        out.append(dict(**base,method=kind,n=len(t),mode=name,**d))
        if name=='full':
            for j,r in enumerate(points):
                more.append(dict(**r,method=kind,weight=w[j],residual=err[j],projected=res[j],response=response[j],leverage_delta=a[j]))
    return out,more
def calculate(name,cases):
    ds=[];meas=[];all0=[]
    for code in cases:
        for nss,q,base in (targets()if code=='targets'else source(code)):
            if not base:continue
            all0.append(base)
            r,h=analyse(nss,q,base);ds+=r;meas+=h
            if code=='targets':
                key=base['sub']
                for fn in sorted((P/'rvs_control/diagnostic').glob('single_'+key+'_w21_*_main_clean.csv')):
                    v=rd(fn)
                    data={a['tid']:(float(a['v50']),.5*(float(a['v84'])-float(a['v16'])))for a in v}
                    r,h=analyse(nss,q,base,'grid_'+v[0]['mask'],data);ds+=r;meas+=h
                p=H/f'own_{key}.csv'
                if p.exists():
                    for method in sorted(set(a['method']for a in rd(p))):
                        v=[a for a in rd(p)if a['method']==method]
                        data={a['tid']:(float(a['shift']),float(a['sigma']))for a in v}
                        r,h=analyse(nss,q,base,method,data)
                        ds+=r;meas+=h
                        data={a['tid']:(float(a['shift'])-float(a['v']),float(a['sigma']))for a in v}
                        r,h=analyse(nss,q,base,'difference_'+method,data);ds+=r;meas+=h
    for k,t in [('check',ds),('measure',meas),('systems',all0)]:
        save(H/f'{k}_{name}.csv',t)
    for r in ds:
        if r['mode']=='full' and r['method']in ('published','own_all','difference_own_all','grid_all'):
            print(r['sub'],r['method'],r['n'],*[round(r[k],4)for k in ('physical','sky_error','estimate','formal','noise','hc3','min_drop','max_drop')])
if __name__=='__main__'and sys.argv[1]=='model':calculate(sys.argv[2],sys.argv[3:])
