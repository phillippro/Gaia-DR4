"""Validate the unchanged magnitude curves on separate stars, including a new sample."""
from levels import regression, central, huber
from scans import *
from windows import digest,url
from urllib.parse import urlencode,parse_qs,urlsplit
from data import vector
import csv, gzip, itertools
RAW=M/'raw'
CACHED=RAW/'comparison.csv.gz'
QUERY="SELECT source_id,phot_g_mean_mag,astrometric_primary_flag,ipd_gof_harmonic_amplitude,ipd_frac_multi_peak FROM gaiadr4.gaia_source WHERE phot_g_mean_mag<6"
def primary_url():
    return 'https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=2000000,QUERY=QUERY))
def primary():
    a=pd.read_csv(RAW/'primary.csv',dtype=KEYS)
    b=pd.read_csv(ROOT/'raw/bright6.csv',dtype=KEYS)
    assert set(a.source_id)==set(b.source_id) and a.source_id.is_unique and len(a)==6595
    np.testing.assert_allclose(a.set_index('source_id').loc[b.source_id].phot_g_mean_mag,b.phot_g_mean_mag,atol=1e-6)
    assert a.astrometric_primary_flag.notna().all()
    a=a.rename(columns={'astrometric_primary_flag':'primary','ipd_gof_harmonic_amplitude':'harmonic','ipd_frac_multi_peak':'multiple'})
    records=[]
    for lo,hi in [(0,2.81),(0,3),(3,3.31),(3.2,3.4),(2.81,3.81),(3.31,3.81),(3.81,4),(4,5),(5,6)]:
        u=a[(a.phot_g_mean_mag>=lo)&(a.phot_g_mean_mag<hi)]
        records.append(dict(lo=lo,hi=hi,n=len(u),primary=u.primary.sum(),fraction=u.primary.mean()))
    save('primary_counts',records)
    return a[['source_id','primary','harmonic','multiple']]

def select():
    f=tab(ROOT/'out/field_frame.tsv')
    assert len(f)==6595 and f.source_id.is_unique
    earlier=f[(~f.selected)&((f.phot_g_mean_mag<4)|((f.band=='4.0')&f.previous&~f.census))].copy()
    assert (len(earlier),sum(earlier.phot_g_mean_mag<4))==(321,257)
    fresh=pd.concat([f[f.frame&(f.band==x)].sort_values('rank_hash').iloc[40:120] for x in ['4.0','4.5']])
    assert not fresh.selected.any() and len(fresh)==160
    p=tab(ROOT/'out/orbits.tsv').source_id[:8]
    assert set(p)<=set(earlier.source_id)
    earlier['subset']=np.select([earlier.source_id.isin(p),earlier.census],['case','census'],'previous')
    x=pd.concat([earlier,fresh.assign(subset='fresh')],ignore_index=True)
    assert x.source_id.is_unique and not set(x.source_id)&set(load('stars').query('role=="field"').source_id)
    bright=pd.read_csv(ROOT/'raw/bright6.csv',dtype=KEYS)
    rv=pd.read_csv(ROOT/'raw/rvflags.csv',dtype=KEYS)
    x=x.merge(bright[['source_id','parallax','astrometric_n_good_obs_al']],on='source_id',validate='1:1')
    x=x.merge(rv[['source_id','radial_velocity']],on='source_id',validate='1:1')
    x=x.merge(primary(),on='source_id',validate='1:1')
    assert len(x)==481
    x=x.rename(columns={'phot_g_mean_mag':'G'})
    ids=fresh.source_id.tolist()
    plan={'new_%02d'%(i//12):url(ids[i:i+12]).replace('EPOCH_IMAGE','EPOCH_ASTROMETRY') for i in range(0,len(ids),12)}
    assert json.loads((DATA/'fresh.json').read_text())==plan
    return x,plan

def collect():
    """Collect previously available public CCDs outside this branch into one portable input."""
    x,_=select()
    want=set(x[~x.subset.isin(['case','fresh'])].source_id)
    paths=[(ROOT/'raw'/k) for k in sorted(tab(ROOT/'out/epoch_provenance.tsv').batch.unique())]
    paths+=sorted((ROOT.parent/'validation/work/bright').glob('[0-9]*.csv'))
    for folder in ['brightness','captest','outer','observation']:
        paths+=sorted((ROOT.parent/'independent_validation'/folder/'cache').glob('*.raw'))
    paths.append(ROOT.parent/'independent_validation/raw/betapic_epoch.csv')
    content={};src={}
    for path in paths:
        part=path.read_bytes().splitlines()
        header=part[0]
        assert header.startswith(b'solution_id,source_id,transit_id,') and b'used_by_agis_al' in header
        used=set()
        for line in part[1:]:
            sid=line.split(b',',2)[1].decode()
            if sid not in want:continue
            content.setdefault(sid,[header])
            assert content[sid][0]==header
            content[sid].append(line)
            used.add(sid)
        if used:
            ck=digest(path.read_bytes())
            for sid in used:
                src[sid]=dict(source_id=sid,origin=path.relative_to(ROOT.parent).as_posix(),packet_sha256=ck,
                              n=len(content[sid])-1,request=url([sid]).replace('EPOCH_IMAGE','EPOCH_ASTROMETRY'))
            want-=used
    assert not want and len(content)==313
    assert len({v[0] for v in content.values()})==1
    dump=[next(iter(content.values()))[0]]
    for sid in sorted(content):dump.extend(sorted(content[sid][1:],key=lambda line:line.split(b',',3)[2]))
    raw=b'\n'.join(dump)+b'\n'
    CACHED.write_bytes(gzip.compress(raw,compresslevel=4,mtime=0))
    save('comparison_sources',[src[sid] for sid in sorted(src)])
    print('Cached previously observed non-pilot stars:',len(content),len(dump)-1)

def table_of(path,ids):
    x=pd.read_csv(path,dtype=KEYS,low_memory=False)
    assert set(x.source_id)==set(ids) and not x.duplicated(['source_id','transit_id']).any()
    return x.groupby('source_id',sort=True)

def one(row,data):
    n_all=int((array(data.used_by_agis_al)==1).sum())
    record=dict(source_id=row.source_id,subset=row.subset,primary=row.primary,harmonic=row.harmonic,
                multiple=row.multiple,G=row.G,ccd_all=n_all,nominal=row.astrometric_n_good_obs_al,
                ccd_difference=n_all-row.astrometric_n_good_obs_al,status='insufficient')
    if not ((array(data.used_by_agis_al)==1).sum(1)>=5).any():return record
    f=io.BytesIO(data.to_csv(index=False,lineterminator='\n').encode())
    d=Epochs(f,row.source_id,plx=np.nan_to_num(row.parallax),rv=np.nan_to_num(row.radial_velocity))
    m=d.mask&(d.gate==4)&d.sat
    take=m.sum(1)>=5
    u=d.h[take];ff=d.fov[take]
    info=dict(visits=int(sum(take)),groups=len(set(d.groups[take])),nccd=int(m[take].sum()),
              g_model=d.d.g_mag.median(),nu=d.d.nu_eff_used_in_astrometry.median())
    record.update(info)
    if len(u)<20 or info['groups']<10 or np.linalg.matrix_rank(np.c_[u,np.ones(len(u)),ff])<7:return record
    if not np.isfinite(info['g_model']+info['nu']):return dict(record,status='missing_magnitude_or_color')
    _,r,_,_=d.reduce()
    y=np.nanmedian(np.where(m[take],r[take],np.nan),axis=1)*1e3
    return dict(record,status='ok',**regression(u,y,ff))

def build_external(group):
    x,jobs=select()
    meta=x.set_index('source_id',drop=False)
    a=[]
    if group=='previous':
        packs=[(CACHED,x[~x.subset.isin(['case','fresh'])].source_id)]
    else:
        packs=[(RAW/(k+'.csv'),parse_qs(urlsplit(u).query)['ID'][0].split(',')) for k,u in jobs.items()]
    for p,ids in packs:
        for sid,sub in table_of(p,ids):
            a.append(one(meta.loc[sid],sub))
            if len(a)%60==0:print(group,len(a))
    t=save(group+'_fits',a)
    assert t.source_id.is_unique
    print(t.groupby(['subset','status']).size())
    print('Catalog CCD count differences',t.ccd_difference.describe().round(2))

def matrix(g,u):
    return np.column_stack([np.ones(len(g)),u-1.5,(u-1.5)**2,g-4.,(g-4.)**2])

def external():
    z=load('stars')
    lev=load('levels').query("selection=='sat'")
    both=lev.merge(z[['source_id','role','G','g_model','nu']],on='source_id',validate='1:1').merge(primary(),on='source_id',validate='1:1')
    tr=both.query('role=="field" and G<5').copy().assign(subset='train',status='ok')
    case=both.query('role=="case"').copy().assign(subset='case',status='ok')
    test=pd.concat([load('previous_fits'),load('fresh_fits'),case],ignore_index=True)
    assert (len(tr),len(test))==(391,481) and set(select()[0].source_id)==set(test.source_id)
    te=test[test.status=='ok'].copy()
    assert not set(te.source_id)&set(tr.source_id)
    train=matrix(tr.g_model,tr.nu)
    obs=matrix(te.g_model,te.nu)
    coef=[];summary=[];frozen=[]
    for key in ['common','delta','single']:
        for model,n in [('color',3),('line',4),('curve',5)]:
            b=huber(train[:,:n],tr[key].values)
            te[key+'_'+model]=obs[:,:n]@b
            coef.append(dict(quantity=key,model=model,n=len(tr),**dict(zip(['intercept','nu','nu2','mag','mag2'],b))))
        for name,sub in list(te.groupby('subset'))+[('earlier',te[te.subset.isin(['previous','census'])]),('external',te[te.subset!='case']),('all',te),
              ('under4',te[(te.G<4)&(te.subset!='case')]),('under4_excl_orbits',te[(te.G<4)&(te.subset=='previous')]),
              ('quiet',te[(te.subset=='previous')&(te.multiple==0)&(te.harmonic<.1)]),
              ('primary',te[(te.subset!='case')&te.primary]),('secondary',te[(te.subset!='case')&(~te.primary)])]:
            for new,base in [('curve','line'),('curve','color')]:
                x=sub[key];a=abs(x-sub[key+'_'+base]);b=abs(x-sub[key+'_'+new])
                summary.append(dict(quantity=key,subset=name,baseline=base,model=new,old=np.median(a),new=np.median(b),
                                 improved=(a>b).sum(),**central(a-b)))
    pred=save('test_predictions',te.sort_values('source_id'))
    save('coefficients',coef)
    r=save('test_summary',summary)
    tau=te[te.source_id==TAU].iloc[0]
    check=load('held_magnitude').query('role=="case" and var=="g_model" and selection=="sat"')
    for m in ['line','curve']:
        for key in ['common','delta','single']:
            b=check[check.quantity==key].iloc[0][m]
            np.testing.assert_allclose(b,tau[key+'_'+m],atol=1.e-4)
    cov=tab(ROOT/'out/field_coverage.tsv')
    full=pd.concat([tr,te],ignore_index=True)
    cut=full[full.G<4]
    assert len(cut)==cut.source_id.nunique() and len(cut)+sum((cov.status!='ok')&(cov.G<4))+sum((test.status!='ok')&(test.G<4))==632
    save('bright_all',cut[['source_id','G','g_model','nu','primary','harmonic','multiple','subset','visits','nccd','common','delta','single','first','second']].sort_values('G'))
    print('G below 4',len(cut),'of 632')
    results=[]
    for (name,q) in [('all',full),('training',tr),('external',te)]:
        for low,high in [(0,2.81),(2.81,3.81),(3.81,4),(4,5)]:
            u=q[(q.G>=low)&(q.G<high)]
            for k,a in [('all',u),('primary',u[u.primary]),('secondary',u[~u.primary]),('clean',u[(u.multiple==0)&(u.harmonic<.1)])]:
                for key in ['common','delta','single']:
                    if len(a):results.append(dict(sample=name,group=k,low=low,high=high,quantity=key,**central(a[key])))
    save('primary_offsets',results)
    print(r.query('baseline=="line" and quantity!="single"').round(2).to_string(index=False))
if __name__=='__main__':
    for arg in sys.argv[1:] or ['previous','fresh','test']:
        if arg=='collect':collect()
        elif arg=='test':external()
        elif arg in ['previous','fresh']:build_external(arg)
        else:raise ValueError(arg)
