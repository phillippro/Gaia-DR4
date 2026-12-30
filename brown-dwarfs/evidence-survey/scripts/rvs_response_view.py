"""Validate the direction and size of the DR4 wavelength response.

Use separate rows for models and sources. The unit for uncertainty
on the population summaries is the star. The reference samples are
purposive, with no claim to population completeness.
"""
from ground_view import *
from scipy.stats import binomtest
from scipy.optimize import minimize
from urllib.parse import quote
import sys,zlib
R=S/'cold/rvs_control/reference'
BASE='https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY='
def f(d,k):return np.array([n(r,k)for r in d])
def read(k):return rd(R/(k+'.csv'))
def unpack(text):return [v.strip()for v in text.strip('()').split(',')]
def status(cats,red):
    def receipt(x,u):
        p=R/(x+'.csv')
        return dict(file=p.name,url=u,sha256=sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size)
    tables=['67','Red'] if red else ['67']
    sid={};ccd=defaultdict(dict);rv=defaultdict(dict);notes=[]
    for g in tables:
        for code in ('dis'+g,'ccd'+g):
            query=(R/(code+'.adql')).read_text().strip()
            notes.append(receipt(code,BASE+quote(query,safe='')))
        for r in read('dis'+g):
            key=r['source_id']
            assert key not in sid and r['astrometric_motion_corrected']in ('true','false')
            sid[key]=int(r['astrometric_motion_corrected']=='true')
        for x in read('ccd'+g):
            k=x['source_id'];t=x['transit_id']
            assert t not in ccd[k]
            a=unpack(x['ccd_status']);b=unpack(x['is_ccd_valid'])
            assert len(a)==len(b)==3
            # Parse as integers, without round-tripping through binary64.
            flags=[(int(i)>>38)&1 for i in a]
            good=[j=='true'for j in b]
            assert all(q==sid[k]for q,v in zip(flags,good)if v)
            ccd[k][t]=(sum(good),sum(q for q,v in zip(flags,good)if v),sum(q for q,v in zip(flags,good)if not v))
    assert set(sid)==set(ccd)
    catalog=defaultdict(list);stars={};rows={}
    def add(r):
        k=r['source_id'];j=r['transit_id']
        assert j in ccd[k]and int(r['radial_velocity_status'])>>54&1==sid[k],(k,j)
        if j in rv[k]:assert rv[k][j]==r
        rv[k][j]=r
    for code in cats:
        meta=read(code)
        for i,row in enumerate(meta):
            catalog[row['source_id']].append(code[0]+str(i))
            rows.setdefault(row['source_id'],row)
        resources=read('resources_'+code)
        for rec in resources:
            assert sha256((R/rec['file']).read_bytes()).hexdigest()==rec['sha256']
            notes.append(rec)
            if '_v_'in rec['file']:
                for r in rd(R/rec['file']):add(r)
    for path in sorted((S/'cold/data/surveys').glob('w*prv.csv')):
        a=rd(path);k=a[0]['source_id']
        assert k not in catalog and k not in stars
        stars[k]=path.name[:3]
        for r in a:add(r)
    assert set(sid)==set(stars)|set(catalog)
    pilot={r['source_id']:r['key']for r in read('calfile')}
    d={}
    for k in sorted(sid):
        t=rows.get(k,{})
        c=catalog[k]
        checks={s for s in c if s[0]in 'ASO' and int(s[1:])<10}
        data=list(rv[k].values())
        n_ok=sum(x['rv_validity_flag']=='true'for x in data)
        recs=list(ccd[k].values())
        type0='target'if k in stars else ('red'if any(s[0]in 'RF'for s in c)else 'bright')
        d[k]=dict(source_id=k,code_list=' '.join(c),type0=type0,target=stars.get(k,''),bit=sid[k],
            selected=pilot.get(k,''),early=int(bool(checks)),grvs_catalog=t.get('grvs_mag',''),colour=t.get('bp_rp',''),
            expected_snr=t.get('rv_expected_sig_to_noise',''),ccdt=len(recs),nvalid=sum(x[0]for x in recs),
            n38=sum(x[1]for x in recs),invalid38=sum(x[2]for x in recs),epochs=len(data),nrv=n_ok,
            n54=sum(int(x['radial_velocity_status'])>>54&1 for x in data))
        assert d[k]['n38']==sid[k]*d[k]['nvalid'] and d[k]['n54']==sid[k]*len(data)
    assert Counter(r['type0'] for r in d.values())==dict(bright=117,target=13,**(dict(red=73)if red else {}))
    output('rvs_flags',list(d.values()))
    return d,notes
def check_projection(v,d):
    x=f(v,'projected')/f(v,'weight')
    y=f(v,'response')/f(v,'weight')
    r=f(v,'residual')/f(v,'weight')
    assert len(x)==int(d['n'])and len(set(t['tid']for t in v))==len(x)
    assert max(abs(y-r-n(d,'estimate')*x))<1.e-7
    assert abs((x@y)/(x@x)-n(d,'estimate'))<2.e-6
    assert abs((x@x)**-.5-n(d,'formal'))<1.e-7
    assert abs(np.linalg.norm(f(v,'leverage_delta'))-n(d,'hc3'))<1.e-7
    assert max(abs(f(v,'dt_s')))<110.
def assess(q,lab):
    # A median on independent stars is insensitive to a single
    # underestimated transit error. Also report fixed-effect results,
    # HC3, a robust t4 random-effects sensitivity and deletion checks.
    n0=len(q);bit=int(lab['bit'])
    y=f(q,'estimate');e=f(q,'error')
    w=e**-2;w/=w.sum()
    mu=w@y
    assert len(set(t['source_id']for t in q))==n0
    theory=(1-bit)*.146
    mode=lab['mode']
    rng=np.random.default_rng(zlib.crc32(str(sorted(lab.items())).encode()))
    N=8192 if mode=='full'else 2048
    j=rng.integers(0,n0,size=(N,n0))
    med=np.median(y);t=np.median(y[j],axis=1)
    t0=np.sum((w*y)[j],axis=1)/w[j].sum(1)
    ref=np.sum((y-.073)*(1.-2.*bit)>0.)
    r=dict(**lab,stars=n0,visits=int(sum(f(q,'n'))),target_slope=theory,expected=sum(abs(y-theory)<.073),
        usable=ref,binom=binomtest(ref,n0,.5,alternative='greater').pvalue,
        med=med,iv=mu,iv_se=np.linalg.norm(w*e),iv_peak=w.max(),effective=1./(w@w),
        sky_scale=np.median(f(q,'physical')),sky_residual=np.median(f(q,'sky_error')),median_formal=np.median(f(q,'formal')),
        max_h=np.max(f(q,'max_h')),nboot=N)
    for k,v in [('med',t),('iv',t0)]:
        for p in (2.5,16.,84.,97.5):r[k+'_'+str(int(p*10))]=np.percentile(v,p)
    if n0>1:
        m=(mu-w*y)/(1.-w);b=np.array([np.median(np.delete(y,i))for i in range(n0)])
        r.update(iv_drop_min=min(m),iv_drop_max=max(m),med_drop_min=min(b),med_drop_max=max(b))
    if n0>=5:
        def t4(v):
            s=e**2+v[1]**2
            return np.sum(.5*np.log(s)+2.5*np.log1p((y-v[0])**2/(4.*s)))
        pred=min([minimize(t4,[start,scale],method='Nelder-Mead',options=dict(maxiter=1200))
                  for start,scale in [(med,0.),(mu,.025)]],key=lambda x:x.fun)
        assert pred.success
        r.update(center=pred.x[0],scatter=abs(pred.x[1]))
    return r
def reduce(red):
    cats=['AstroSpectroSB1','Orbital','Single']+(['Red','Faint']if red else [])
    control,notes=status(cats,red)
    data=read('check_allref')+(read('check_redref')if red else [])
    visits=read('measure_allref')+(read('measure_redref')if red else [])
    key='source_id code method'
    at=by(visits,key)
    out=[];done={};target=[]
    check(data,'test',2.e-6)
    for a in data:
        sid=a['source_id'];d=control[sid]
        assert int(a['processed'])==d['bit']
        if a['mode']=='full':
            check_projection(at[tuple(a[k]for k in key.split())],a)
        if a['code']=='targets':
            target.append(dict(**d,**{k:v for k,v in a.items()if k!='source_id'}));continue
        j=sid,a['mode']
        if j in done:
            first=done[j]
            assert abs(n(first,'estimate')-n(a,'estimate'))<2.e-6 and a['n']==first['n']
            continue
        done[j]=a
        assert int(a['n'])<=d['nrv'] and a['method']=='published'
        out.append({**d,**a,'close':int(abs(n(a,'estimate')-.146*(1-d['bit']))<.073)})
    unique(out,'source_id mode')
    output('rvs_control_stars',out);output('rvs_control_targets',target)
    def split(q):
        for lab,g in grouped(q,'type0 mode bit'):
            # Define groups before aggregating, using flag, catalogue
            # and geometry, with no selection on a measured RV slope.
            groups=dict(all=g,other=[a for a in g if not a['selected']],late=[a for a in g if not a['early']],
                astrometry=[a for a in g if not a['selected'] and a['class0']=='Orbital'],
                stable=[a for a in g if not a['selected'] and a['sb2flag']=='false'and n(a,'max_h')<.9],
                precision=[a for a in g if not a['selected'] and a['sb2flag']=='false'and n(a,'formal')<.05])
            if lab['type0']=='red':
                groups=dict(all=g,new=[a for a in g if n(a,'grvs_catalog')>=12.],
                  faint=[a for a in g if n(a,'grvs_catalog')>=13.4])
            for k,z in groups.items():
                if len(z)>1:yield assess(z,dict(**lab,subset=k))
    output('rvs_control_summary',list(split(out)))
    cal=read('calibration');ser=by(read('calseries'),'sub mask method')
    info=read('calfile')
    check(cal,'test',2.e-6);check(info,'check',1.e-5)
    assert len(cal)==10*4*4*8 and len(info)==40
    for row in info:
        p=R/row['file']
        if row['mask']=='all':
            assert p.stat().st_size==int(row['size'])and sha256(p.read_bytes()).hexdigest()==row['sha256']
            notes.append(dict(file=p.name,bytes=row['size'],sha256=row['sha256'],url=row['url']))
        b=read('local_'+row['key']+'_'+row['mask'])
        a=f(b,'added');v=f(b,'returned')
        assert abs((a@v)/(a@a)-n(row,'response'))<1.e-7 and abs(np.std(v-a)-n(row,'rms'))<1.e-7
    one={(a['key'],a['mask']):a for a in info}
    fit=[]
    for lab,a in grouped(cal,'sub mask mode'):
        k=lab['sub'];mask=lab['mask'];file=one[k,mask]
        q={t['method']:t for t in a}
        r=q['pixels'];sid=r['source_id'];bit=control[sid]['bit']
        assert control[sid]['selected']==k and int(r['processed'])==bit
        panel=dict(**lab,source_id=sid,bit=bit,n=r['n'],max_h=r['max_h'],snr=file['snr'],response=file['response'],
            rms=file['rms'],edge=file['edge'],sky=r['physical'],formal=r['formal'])
        for s,t in q.items():
            if r['mode']=='full':check_projection(ser[k,mask,s],t)
            panel[s]=t['estimate'];panel[s+'_err']=t['error']
        assert abs(n(panel,'pixels')-n(panel,'pipeline')-n(panel,'difference'))<1.e-6
        fit.append(panel)
    output('rvs_control_spectra',fit)
    output('rvs_control_inputs',notes)
if __name__=='__main__':reduce('--bright'not in sys.argv)
