"""Catalogue, data requests and fixed inclusion criteria for the capped brightness check."""
from study import *
from urllib.parse import urlencode
from bright_archive import table_map
from bright import collect
D=ROOT/'captest'
CACHE=D/'cache'
def selected():
    for line in (ROOT/'checks/cap_lock.sha256').read_text().splitlines():
        h,file=line.split()
        assert digest(ROOT/file)==h
    a=table('candidates',D)
    assert len(a)==a.source_id.nunique()==61
    ids=set(a.source_id)
    assert ids.isdisjoint(set(table('next',I).source_id)|{TAU,BETA})
    assert ids.isdisjoint(set(table('selection',ROOT/'annual/inputs').source_id))
    assert ids.isdisjoint(set(table('pilot',ROOT/'annual/inputs').source_id))
    catalogue=pd.read_csv(CACHE/'sources.csv',dtype={'source_id':str})
    assert set(catalogue.source_id)<=ids and len(catalogue)
    a=a.merge(catalogue,on='source_id',how='left',validate='one_to_one',indicator=True)
    dt=(a.ref_epoch-2016.)*.001
    ra=((a.ra-a.dr3_ra+180.)%360.)-180.
    d=np.hypot(3600.*np.cos(np.deg2rad(a.dr3_dec))*ra-dt*a.dr3_pmra,3600.*(a.dec-a.dr3_dec)-dt*a.dr3_pmdec)
    assert ids.isdisjoint(set(table('candidates',ROOT/'outer').source_id))
    assert ids.isdisjoint(set(table('candidates',ROOT/'brightness').source_id))
    mag=a.phot_g_mean_mag.between(3.81,4.31,inclusive='right')
    side=((a.side=='blue')&a.bp_rp.between(.545,.845,inclusive='left'))|((a.side=='red')&a.bp_rp.between(1.245,1.545,inclusive='right'))
    a['separation_arcsec']=d
    a['status']=np.select([a._merge!='both',~np.isfinite(d),d>1.,~mag,~side],
            ['no_id','no_motion','position','G','color'],default='candidate')
    return a.drop(columns='_merge')
def queries(a):
    ids=list(a.loc[a.status=='candidate','source_id'])
    for j in range(0,len(ids),8):
        slice_ids=ids[j:j+8]
        url='https://gea.esac.esa.int/data-server/data?'+urlencode(dict(ID=','.join(slice_ids),RELEASE='Gaia DR4',
            RETRIEVAL_TYPE='EPOCH_ASTROMETRY',FORMAT='csv',DATA_STRUCTURE='DATAMODEL_GAIA'))
        yield f'packet_{j:02d}.raw',slice_ids,url
def reduce():
    a=selected()
    stamp={'sources.csv':dict(sha256=digest(CACHE/'sources.csv'),url=meta('request',D)['source_url'])}
    for file,ids,url in queries(a):
        p=CACHE/file
        stamp[file]=dict(sha256=digest(p),url=url)
        for sid,buf in table_map(p.read_bytes(),ids).items():
            q=CACHE/(sid+'.csv')
            if q.exists():assert q.read_bytes()==buf
            else:q.write_bytes(buf)
            stamp[q.name]=dict(sha256=digest(q))
    if (D/'manifest.json').exists():assert meta('manifest',D)==stamp
    else:dump('manifest',stamp,D)
    pool=collect(a,CACHE)
    store_table('roster',a,D)
    print('Final roster',pd.crosstab(a.side,a.status),flush=True)
    assert set(pool)==set(a.loc[a.status=='included','source_id'])
    return a
def cap_stars():
    a=table('roster',D)
    stars=[]
    for r in a[a.status=='included'].itertuples():
        x=epoch_star(r.source_id,r.side,r.phot_g_mean_mag,r.bp_rp,r.parallax,
                     r.radial_velocity if np.isfinite(r.radial_velocity) else 0.,r.hip_id,CACHE/(r.source_id+'.csv'))
        assert x.st.n==r.visits and x.st.groups==r.groups and x.st.gate>=.95
        stars.append(x)
    return stars
if __name__=='__main__':
    if '--prepare' in sys.argv:
        a=selected()
        print(pd.crosstab(a.side,a.status))
        dump('requests',{k:url for k,ids,url in queries(a)},D)
    else:reduce()
