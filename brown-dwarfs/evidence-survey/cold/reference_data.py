"""Check the ZTF field comparison stars, their identities and exposure matches."""
from ground_data import *
from urllib.parse import urlencode,quote,parse_qs,urlsplit
import shutil
TAP="https://irsa.ipac.caltech.edu/TAP/sync?"
SQL="SELECT oid,ra,dec,field,filtercode,ngoodobs,nobs,weightedmeanmag FROM ztf_objects_dr24 WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',351.39744871,46.13769307,0.060))=1 AND nobs>=5"
def lookup(tmp):
    u=TAP+urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=SQL),quote_via=quote)
    path=A/'w30_objects.csv'
    if not path.exists():
        if tmp and (tmp/'irsm58.csv').exists():shutil.copyfile(tmp/'irsm58.csv',path)
        else:subprocess.run(['curl','-fL','-sS','--max-time','220','--retry','1','-o',str(path),u],check=True)
    a=rd(path)
    assert len(a)>1100 and len({r['oid'] for r in a})==len(a)
    save(U/'reference_catalog.csv',[dict(url=u,query=SQL,rows=len(a),file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest())])
    return a
def catalog(q,objs):
    x,y=map(float,unquote(q['url']).split('CIRCLE ')[1].split()[:2])
    sep=lambda a:3600.*np.hypot((float(a['ra'])-x)*np.cos(np.deg2rad(y)),float(a['dec'])-y)
    return [dict(site=q['site'],dist=sep(r),**r)for r in objs if sep(r)<3.96]
def fetch(q,source,tmp):
    tag=q['key']+q['site'];url=q['url'];file=A/f'{tag}_ztf.csv'
    if q['key']=='w30':
        ids=[r['oid']for r in source];assert ids and len(ids)==len(set(ids))
        if q['site'] in 'EG':
            # Query directly by the unique nearby ZTF object identifiers.
            url=url.split('?')[0]+'?ID='+'&ID='.join(ids)+'&FORMAT=CSV'
            code='id'
        else:
            assert all(int(r['nobs'])>=12 for r in source)
            url=url.replace('NOBS_MIN=5','NOBS_MIN=12')
            code='nobs'
        if tmp and (tmp/f'{tag}_{code}_ztf.csv').exists()and not file.exists():
            b=tmp/f'{tag}_{code}_ztf.csv'
            obs=rd(b)
            if {x['oid']for x in obs}==set(ids):shutil.copyfile(b,file)
    if not file.exists():
        temp=file.with_suffix('.part')
        subprocess.run(['curl','-fL','-sS','--max-time','290','--retry','2','-o',str(temp),url],check=True)
        assert temp.read_text()[:9]=='oid,expid'
        temp.rename(file)
    if source:
        assert {r['oid']for r in rd(file)}==set(ids),(tag,set(ids),{r['oid']for r in rd(file)})
    # Positions are checked against the pre-specified catalogue cone and
    # again, exposure by exposure, against the propagated Gaia position.
    MAP[tag]=q['id']
    g,x,b=readobs({k:v for k,v in q.items()if k!='id'})
    g.update(request=url)
    return g,x,b
def main(tmp):
    objects=lookup(tmp)
    stats=[];oids=[];raw={};match=[]
    for q in rd(U/'reference_queries.csv'):
        key=q['key'];tag=key+q['site']
        a=catalog(q,objects)if key=='w30'else []
        g,x,b=fetch(q,a,tmp)
        print(tag,len(a),g.get('kept',0),round(g.get('max_bjd',0.),4),flush=True)
        stats.append(g);oids+=b;raw.update(x);match+=a
    save(U/'reference_sources.csv',stats)
    save(U/'reference_objects.csv',oids)
    save(U/'reference_matches.csv',match)
    # Center each reference on its own filter and object intercept.
    # Control the influence of occasional outliers and naturally noisy
    # variables using the observed robust scatter with a 0.005 mag floor.
    field=defaultdict(list);detail=[]
    for g in stats:
        key=g['key'];site=g['site'];tag=key+site
        if not g.get('kept'):continue
        col=lambda k:raw[tag+'_'+k]
        for oid in np.unique(col('oid')):
            ii=np.flatnonzero(col('oid')==oid)
            if len(ii)<15:continue
            band=col('band')[ii[0]]
            y=col('m')[ii];e=col('e')[ii]
            mu=np.median(y);sig=1.4826*np.median(abs(y-mu))
            floor=np.sqrt(max(.005**2,sig**2-np.median(e)**2))
            err=np.hypot(e,floor)
            keep=abs(y-mu)<6.*max(sig,.005)
            detail.append(dict(key=key,site=site,id=g['id'],band=band,oid=oid,n=len(ii),used=sum(keep),
                        median=mu,sigma=sig,formal=np.median(e),floor=floor))
            for j in np.flatnonzero(keep):
                i=ii[j]
                field[key,col('expid')[i]].append((site,band,col('t')[i],y[j]-mu,err[j]))
    inp=np.load(U/'pack/ground.npz')
    env={};d=[]
    for f in sorted(x for x in inp.files if x.endswith('_expid')):
        target=f[:4];key=target[:3];dates=inp[f]
        z=[];bands=inp[target+'_band'];t=inp[target+'_t']
        for i,ex in enumerate(dates):
            items=field[key,ex];n=len(items)
            if not items:z.append([0,0.,0.,0.,0.,0.]);continue
            assert len(set(r[0]for r in items))==n and all(r[1]==bands[i]for r in items)
            delta=max(abs(r[2]-t[i])for r in items)*86400.
            assert delta<.9,(target,ex,delta)
            m,e=np.array([r[3:]for r in items]).T
            mid=np.median(m);w=1./np.maximum(e,.008)**2
            w*=np.minimum(1.,1.5*e/np.maximum(abs(m-mid),1.e-9))
            wt=w/w.sum();y=wt@m
            err=max(np.linalg.norm(e*wt),np.sqrt(wt@((m-y)**2)/max(n-1,1)))
            z.append([n,y,err,mid,delta,1./(wt@wt)])
        z=np.array(z)
        env[target]=z
        for band in np.unique(bands):
            i=bands==band;j=i&(z[:,0]>=2)
            if not any(j):continue
            d.append(dict(target=target,band=band,n=sum(i),quality2=sum(j),quality3=sum(i&(z[:,0]>=3)),
                          max_dt=max(z[j,4]),median_N=np.median(z[j,0]),eff=np.median(z[j,5]),err=np.median(z[j,2]),
                          scatter=1.4826*np.median(abs(z[j,1]-np.median(z[j,1])))))
    save(U/'reference_info.csv',detail);save(U/'reference_coverage.csv',d)
    np.savez_compressed(U/'pack/references.npz',**env)
    print(len(stats),len(oids),len(match),len(detail),len(d))
if __name__=='__main__':main(Path(sys.argv[1])if len(sys.argv)>1 else None)

