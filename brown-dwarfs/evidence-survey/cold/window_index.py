"""Cross-identify Gaia positions, per-transit and per-CCD flux, image
windows and the contamination estimates in the XP epoch table.

Keep the official centroid of a visit, as well as the individual accepted
CCD rows. Flux and image estimates are diagnostics on the same transits.
Gaia identifiers are integers throughout. Extraction runs locally.
"""
from epochs import *
from urllib.parse import urlparse,parse_qs
import warnings
N=P/'windows'
def array(z,k):
    return np.ma.array(z[k],dtype=float).filled(np.nan)
def nflag(z,k):
    a=array(z,k)
    return np.where(np.isfinite(a),a,-1).astype(int)&65535
def value(a):
    return np.nan if np.ma.is_masked(a)else float(a)
def index(p,only):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        root=parse(str(p))
    for tab in root.iter_tables():
        a=tab.to_table(use_names_over_ids=True)
        assert dict((x.name,str(x.value))for x in tab.params)['release']=='Gaia DR4'
        for j in np.flatnonzero(np.isin(a['source_id'],only)):
            r=a[j];yield (str(r['source_id']),str(r['transit_id'])),r
def gather(rows,only,root=D,strict=True):
    data={};report=[]
    for r in rows:
        f=root/r['file']
        if not f.is_file() and not strict:continue
        q=parse_qs(urlparse(r['url']).query)
        ids=set(q['ID'][0].split(','))
        want=set(only)&ids
        if not want:continue
        kind=q['RETRIEVAL_TYPE'][0].removeprefix('EPOCH_')
        store=data.setdefault(kind,{})
        c=Counter()
        for (i,j),z in index(f,[int(i)for i in want]):
            assert i in want and (i,j)not in store
            store[i,j]=z;c[i]+=1
        report.append(dict(file=r['file'],type=kind,rows=sum(c.values()),sources=len(c),bytes=f.stat().st_size,sha256=sha(f),url=r['url']))
    return data,report
def trim(x):
    return int(sum(x)) if len(x) else 0
def robust_avg(x,s):
    if not len(x):return np.nan,np.nan
    w=s**-2;z=x@w/w.sum()
    chi=np.sum(w*(x-z)**2)/max(1,len(x)-1)
    return z,np.sqrt(max(1.,chi)/w.sum())
def write(f,r):
    if not r:return
    save(f,r,list(dict.fromkeys(k for v in r for k in v)))
def crowdmeta(z,r,aid):
    z['cx']=int(r is not None)
    if r is None:return
    for band in ('bp','rp'):
        z[band+'_cx_flag']=int(r[band+'_proc_flags'])
        for phase in ('untreated','treated'):
            for kind in ('contaminating','blending'):
                lab=band+'_'+phase+'_'+kind
                v=value(r[lab+'_flux'])
                ids=[str(int(i))for i in np.ma.compressed(r[lab+'_sources']) if int(i)>0]
                z[lab]=v;z[lab+'_A']=int(aid in ids);z[lab+'_n']=len(ids)
                if ids:z[lab+'_ids']=' '.join(sorted(ids))
def images(m,label,quality):
    u={}
    if m is None:return u
    n=nflag(m,'n_samp_al');b=nflag(m,'n_samp_ac');shape=array(m,'shape_af')
    data=array(m,'af19_samples')
    k=int(m['ccd_row'])
    assert k==label['row']
    ng=int(m['g_class'])
    assert ng==label['gclass']
    if n.max()>=65535 or b.max()>=65535:return u
    limits=np.r_[0,np.cumsum((n*b)[1:])]
    if len(data)!=limits[-1] and not (k==4 and len(data)==limits[-2]):return u
    length={3:12,2:18}.get(ng,0)
    valid=(length>0 and len(shape)==length and np.all(shape==11))
    label['rect']=int(valid)
    if not valid:return u
    gates=nflag(m,'gates');pos=array(m,'sample_pos_al');width=array(m,'sample_size_al')
    for j in quality:
        if j<2 or n[j]!=length or b[j]!=1 or gates[j]!=0 or not 58.8<width[j]<59.1:continue
        y=data[limits[j-1]:limits[j]]
        if len(y)!=length or not np.isfinite(y).all() or min(y)<0.:continue
        u[j]=(pos[j],width[j],y)
    return u
def unpack(target,side,visit,data,flux):
    sid=visit['source_id'];tid=visit['transit_id']
    i=(sid,tid)
    pick=lambda k:data.get(k,{}).get(i)
    a=pick('ASTROMETRY');m=pick('IMAGE');p=pick('PHOTOMETRY');c=pick('PHOTOMETRY_CCD')
    pt=flux.get(i)
    assert (pt is None)==(p is None)
    cf,tt,sa,y,e,ag=map(lambda k:array(a,k),('colour_factor_al','obs_time_tcb','scan_pos_angle','centroid_pos_al','centroid_pos_error_al','used_by_agis_al'))
    ok=(ag==1.)&(tt>0.)&(e>0.)&np.isfinite(tt+sa+y+e+cf)
    assert ok.sum()>=4
    ok&=abs(y-np.median(y[ok]))<=5.*np.hypot(e,np.median(e[ok]))
    used=np.flatnonzero(ok)
    assert len(used)==int(visit['n']),(i,ok.sum(),visit['n'])
    av,err=robust_avg(y[ok],e[ok])
    assert abs(av-float(visit['raw']))<.0001 and abs(err-float(visit['scaled']))<.0001,(sid,tid,av,err,visit['raw'],visit['scaled'])
    t=int(tid);fov=1+((t>>15)&3);srow=(t>>12)&7
    assert fov in (1,2)and 1<=srow<=7
    q=dict(key=target['key'],body=side,source_id=sid,transit_id=tid,day=visit['day'],row=srow,fov=fov,pixel=t&4095,
           n=len(used),pos_err=av-float(visit['raw']),sigma_err=err-float(visit['scaled']),gclass=int(a['g_class']),
           pho=int(p is not None),img=int(m is not None),ccd=int(c is not None),rect=0,
           proc=int(a['transit_proc_flags'])&65535,acq=int(a['transit_acq_flags'])&65535,
           nu=value(a['nu_eff_used_in_astrometry']),zeta=value(a['zeta']),ac_rate=value(a['ac_rate']))
    crowdmeta(q,pick('SPECTRUM_XP_CROWDING'),target['a_id'])
    if p is not None:
        v=nflag(p,'phot_ccd_proc_flags')
        q['g_rej']=int(sum((v[1:10]&448)!=0))
        q['g_bad']=int(sum((v[1:10]&511)!=0));q['ng']=int(p['g_n_obs'])
        for band in ('g','bp','rp'):
            for k in ('flux','flux_error','obs_time','bjd'):
                a0=band+'_'+k
                if pt[a0]:q[a0]=float(pt[a0])
        if q.get('g_obs_time'):q['dt']=(q['g_obs_time']-float(q['day']))*86400.
        for l,band in [(10,'bp'),(11,'rp')]:
            q[band+'_phot_flag']=v[l]
            q[band+'_ok']=int(not v[l]&(511|8192) and int(p['xp_ccd_info_flags'][l-10]or 0)==0 and q.get(band+'_flux_error',0.)>0.)
    if c is not None:
        j=nflag(c,'phot_ccd_proc_flags')
        if p is not None:q['phot_flags_same']=int(np.array_equal(j,v))
        a1=array(c,'af_flux');s1=array(c,'af_flux_error')
        assert len(a1)==len(s1)==9
        clean=(j[1:10]&511==0)&np.isfinite(a1+s1)&(s1>0.)
        q['g_used']=sum(clean)
        q['g_clean'],q['g_sigma']=robust_avg(a1[clean],s1[clean])
        if sum(clean)>=2:q['g_med']=np.median(a1[clean])
    corr=value(a['obs_time_bary_corr'])
    b=coords(a['ra0'],a['dec0'])
    if side=='A':ref=b
    else:
        other=next(w for (s,_),w in data['ASTROMETRY'].items()if s==target['a_id'])
        ref=coords(other['ra0'],other['dec0'])
    th=np.radians(sa)
    east,north,offset=(np.c_[np.sin(th),np.cos(th)]@(b[:2]@ref.T)).T
    clean=lambda a:np.average(a[ok],weights=e[ok]**-2)
    check=max(abs(clean(east)-float(visit['u'])),abs(clean(north)-float(visit['v'])),
             abs(clean(y-offset*MAS)-float(visit['y'])),abs(clean(cf)-float(visit['colour'])))
    q['rotation_check']=check
    assert check<.002,(check,tid,sid)
    gflags=nflag(a,'ccd_proc_flags')
    ipderr=array(a,'ipd_error_al')
    gate=nflag(a,'gates')
    unit=array(a,'sub_pixel_coord')
    ci=array(a,'source_dist_to_last_ci')
    q['ast_flag']=int(sum((gflags[ok]!=0)))
    q['gate']=np.median(gate[ok])
    q['ipd']=np.nanmedian(ipderr[ok]);q['ci']=np.nanmedian(ci[ok])
    pre={}
    if m is not None:
        h=array(m,'background');imflag=nflag(m,'ccd_proc_flags')[:10]
        q['sky']=np.nanmedian(h[ok])
        q['same_flags']=int(np.array_equal(gflags,imflag))
        pre=images(m,q,used)
    parts=[]
    for j in used:
        d=dict(key=q['key'],body=side,transit_id=tid,j=j,flag=gflags[j],time=(tt[j]+corr)/8.64e13,
               y=y[j]-offset[j]*MAS,u=east[j],v=north[j],cf=cf[j],
               center=y[j],err=e[j],offset=y[j]-av,ac=unit[j],ipd=ipderr[j],ci=ci[j],gate=gate[j])
        if c is not None and j>=1:d.update(flux=a1[j-1],sflux=s1[j-1],photflag=nflag(c,'phot_ccd_proc_flags')[j])
        if m is not None:d.update(imflag=imflag[j],sky=h[j])
        if j in pre:
            org,size,x=pre[j];pix=(y[j]-org)/size
            if 2.<=pix<=len(x)-3.:
                d.update(start=org,width=size,length=len(x),pixel=pix,
                     shear=(sum(x[-2:])-sum(x[:2]))/np.sqrt(100.+sum(x[:2])+sum(x[-2:])),
                     rim=.25*(sum(x[-2:])+sum(x[:2])))
                d.update({'s'+str(k):b for k,b in enumerate(x)})
        parts.append(d)
    for col in ['shear','rim']:
        arr=[t[col]for t in parts if col in t];q['sampled']=len(arr)
        if arr:q[col]=np.median(arr)
    return q,parts
def main(mode):
    all0=rd(P/'targets.csv')
    want=[(t,s)for t in all0 for s in 'AB' if (s=='B'or t['key']=='w27')and (mode!='one' or (t['key']=='w27' and s=='B'))]
    only=[t[s.lower()+'_id']for t,s in want]
    obs,_=gather(rd(P/'queries.csv'),sorted(set(only)|{t['a_id']for t,s in want}))
    extra,report=gather(rd(N/'requests.csv')+rd(N/'crowding.csv'),only,D/'windows',strict=mode=='full')
    obs.update(extra)
    pk={(r['source'],r['transit']):r for r in rd(I/'epoch_flux.csv')}
    sums=[];rows=[];parts=[]
    for t,side in want:
        key=t['key']
        scans=[r for r in rd(I/(key+'.csv'))if r['body']==side and r['mode']=='standard']
        g=[];a=[]
        for v in scans:
            out,cc=unpack(t,side,v,obs,pk)
            a.append(out);g.extend(cc)
        ident=t[side.lower()+'_id']
        z=dict(key=key,body=side,source_id=ident,n=len(a),accepted_ccd=len(g))
        for f in ('img','ccd','pho','cx','rect','bp_ok','rp_ok','sampled'):z[f]=sum(r.get(f,0)for r in a)
        z.update(n_current=sum(r.get('g_used',0)>=3 for r in a),
           row_warn=sum(r.get('same_flags',1)==0 for r in a),max_err=max(abs(r['pos_err'])for r in a),
           max_sigma=max(abs(r['sigma_err'])for r in a))
        if mode=='full':assert z['img']>=.88*z['n'] and z['ccd']>=.70*z['n'],z
        print(key,side,len(a),z['img'],z['ccd'],z['cx'],z['n_current'],z['sampled'],flush=True)
        sums.append(z);rows.extend(a);parts.extend(g)
    stem=N if mode=='full'else N/mode;stem.mkdir(exist_ok=True)
    for name,data in [('sources',report),('index',sums),('visits',rows),('strips',parts)]:write(stem/(name+'.csv'),data)
def slim():
    # The panel-level detector splits use only the reduced diagnostics.
    # Keep measured pixels in the full file on the reduction computer.
    import shutil
    base=N/'reduced'
    base.mkdir(exist_ok=True)
    shutil.copyfile(N/'visits.csv',base/'visits.csv')
    keep='key body transit_id j flag time y u v cf center err sflux photflag imflag shear'.split()
    save(base/'strips.csv',[{k:r[k]for k in keep}for r in rd(N/'strips.csv')],keep)
if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'full'
    if mode!='slim':main(mode)
    if mode in ('full','slim'):slim()
