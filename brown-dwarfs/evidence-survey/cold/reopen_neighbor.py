"""Independent catalogues for the faint source adjacent to J1316 B."""
from ground_data import *
from dip_external import measure,trial,write
from astropy.io.votable import parse
from astropy.time import Time
from collections import Counter
SID='1566378730381121664'
GURL='https://gea.esac.esa.int/data-server/data?ID=1566378730381121664&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&FORMAT=VOTABLE&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
ZURL='https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE%20199.14729274%2057.59195866%200.0011&NOBS_MIN=5&FORMAT=CSV'
def gaia(site='N',SID=SID,GURL=GURL):
    f=D/('surveys' if site=='N' else 'field')/f'w33{site}_EPOCH_PHOTOMETRY.vot'
    if not f.exists():subprocess.run(['curl','-fL','-sS','--max-time','110','--retry','1','-o',str(f),GURL],check=True)
    a=parse(f)
    tab=a.get_first_table()
    assert dict((p.name,str(p.value))for p in tab.params)['release']=='Gaia DR4'
    t=a.get_timesys_by_id('time_frame')
    assert t.timescale=='TCB'and t.timeorigin==2455197.5 and t.refposition=='BARYCENTER'
    r=tab.to_table(use_names_over_ids=True)
    assert {str(i)for i in r['source_id']}=={SID}
    assert len(set(r['transit_id']))==len(r)
    d=[];series=[]
    for band in ('g','bp','rp'):
        def field(k):return np.ma.asarray(r[band+'_'+k],float).filled(np.nan)
        x=field('obs_time');y=field('flux');err=field('flux_error')
        w=np.isfinite(x+y+err)&(err>0.)
        times=Time(x[w]+2455197.5,format='jd',scale='tcb')
        bt=times.tdb.jd-2457000.
        test=abs(bt-((x[w]+2455197.5-2457000.)-(x[w]+2455197.5-2443144.5003725)*1.550519768e-8-6.55e-5/86400.))
        assert max(test,default=0.)*86400.<.001
        for j,k in enumerate(np.flatnonzero(w)):
            d.append(dict(site=site,band=band,source=SID,transit=int(r['transit_id'][k]),time=x[k],btjd=bt[j],
                       flux=y[k],error=err[k],usable=int(y[k]>0),check=test[j]*86400.))
        z=y[w]>0.
        if sum(z)>0:
            k=np.flatnonzero(w)[z];v=-2.5*np.log10(y[k]);s=2.5/np.log(10.)*err[k]/y[k]
            m=len(k);series.append(('Gaia',band,bt[z],v,s,np.full(m,4.42*(9 if band=='g'else 1)/86400.),
                       np.full(m,band),np.asarray(r['transit_id'])[k],np.full(m,np.nan)))
    out=dict(key='w33',site=site,id=SID,n=len(r),url=GURL,bytes=f.stat().st_size,
        sha256=hashlib.sha256(f.read_bytes()).hexdigest(),file=str(f.relative_to(P)),survey='Gaia')
    return out,d,series
def ground(site='N',SID=SID,ZURL=ZURL):
    key='w33'+site
    MAP[key]=SID
    v,o,obs=readobs(dict(key='w33',site=site,url=ZURL))
    v['survey']='ZTF';v['file']=str((A/v['file']).relative_to(P))
    d=[];series=[]
    for j,b in enumerate(o.get(key+'_band',[])):
        d.append({k[5:]:y[j]for k,y in o.items()})
    if d:
        for band in ['zg','zr','zi','all']:
            hit=np.array([r['band']==band or band=='all'for r in d])
            if not any(hit):continue
            g=lambda k:o[key+'_'+k][hit]
            series.append(('ZTF',band,g('t'),g('m'),g('e'),g('exposure')/86400.,g('oid'),g('expid'),g('limitmag')-g('m')))
    return v,d,obs,series
def main(site='N'):
    prefix='neighbor_'
    if site=='N':
        u,obs,a=gaia()
        v,zt,cat,b=ground()
    else:
        assert site=='M'
        prefix='edge_'
        sid='1566378356718650880'
        u,obs,a=gaia(site,sid,'https://gea.esac.esa.int/data-server/data?ID=1566378356718650880&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false')
        v,zt,cat,b=ground(site,sid,'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE%20199.1827003952249%2057.585268841175136%200.0011&NOBS_MIN=5&FORMAT=CSV')
    row=rd(U/'reBlind/peaks_w33_every_B_main_all_1.csv')[0]
    p={**trial(),'new':(float(row['P']),float(row['epoch']),float(row['duration']),0.)}
    out=[];vis=[]
    for name,z in p.items():
        for o in a+b:
            k,m=measure(o,'fixed',*z,name,site)
            out.append(k)
            if k['band']!='all':vis+=m
    print('Neighbor',len(obs),'Gaia photometric entries and',len(zt),'ZTF measurements',Counter(h['band']for h in zt))
    for r in out:
        if r['band']in ('g','all'):
            print(r['name'],r['source'],r['inside'],r['groups'],r.get('depth_mag'),r.get('err_mag'),r.get('nearest_h'))
    for key,rows in [('gaia',obs),('ztf',zt),('objects',cat),('source',[u,v]),('timing',out),('visits',vis)]:
        if rows:write(prefix+key,rows)
if __name__=='__main__':main(*sys.argv[1:])
