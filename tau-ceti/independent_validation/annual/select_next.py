"""Freeze the adjacent-colour sample before accessing its DR4 observations."""
from prepare import (np,pd,ROOT,D,read,save,digest,json,Path,argparse)
from urllib.parse import urlencode
PLAN='7ca82f5e7b007e32ec61c50778c50266a5806deabd4225d9fdf66d3e2c42cbb0'
SERVER='https://gea.esac.esa.int/'
COLS=['dr3_source_id','Gmag_dr3','bp_rp_dr3','dr3_ra','dr3_dec','dr3_pmra','dr3_pmdec']

def matches(d):
    return d.between(.245,.545,inclusive='left')|d.between(1.545,1.845,inclusive='right')

def query(s):
    return ('SELECT source_id,ra,dec,ref_epoch,phot_g_mean_mag,bp_rp,parallax,pmra,pmdec,radial_velocity,ruwe '
            'FROM gaiadr4.gaia_source WHERE source_id IN ('+','.join(s)+')')

def catalog_url(s):
    return SERVER+'tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query(s)))

def epoch_url(s):
    return SERVER+'data-server/data?'+urlencode(dict(ID=','.join(s),RELEASE='Gaia DR4',RETRIEVAL_TYPE='EPOCH_ASTROMETRY',
         FORMAT='csv',DATA_STRUCTURE='DATAMODEL_GAIA'))

def check():
    assert digest(ROOT/'Replication.md')==PLAN
    d=read(D/'next.tsv')
    m=json.loads((D/'next.json').read_text())
    assert m['cohort']==digest(D/'next.tsv')
    assert m['adql']==query(d.source_id) and m['catalog']==catalog_url(d.source_id)
    assert len(d)==d.source_id.nunique()==48 and (d.side=='blue').sum()==21
    for file in ['selection','pilot']:
        assert set(d.source_id).isdisjoint(read(D/(file+'.tsv')).source_id)
    assert d.Gmag_dr3.between(2.81,3.81).all() and matches(d.bp_rp_dr3).all()
    return d

def select(path):
    assert digest(ROOT/'Replication.md')==PLAN
    d=pd.read_csv(path,sep='|',usecols=COLS,dtype={'dr3_source_id':str})[COLS]
    d=d.drop_duplicates('dr3_source_id').rename(columns={'dr3_source_id':'source_id'})
    d=d[d.Gmag_dr3.between(2.81,3.81)&~d.source_id.isin(read(D/'pilot.tsv').source_id)]
    prior=set(read(D/'selection.tsv').source_id)
    assert set(d[abs(d.bp_rp_dr3-1.045)<=.5].source_id)==prior and len(prior)==93
    d=d[matches(d.bp_rp_dr3)&~d.source_id.isin(prior)].sort_values('source_id').copy()
    d['side']=np.where(d.bp_rp_dr3<.545,'blue','red')
    if (D/'next.tsv').exists():
        pd.testing.assert_frame_equal(check().reset_index(drop=True),d.reset_index(drop=True))
        return
    save('next',d)
    info=dict(plan=PLAN,cohort=digest(D/'next.tsv'),crossmatch_sha256=digest(path),parent='HIP_DR3.csv',
              adql=query(d.source_id),catalog=catalog_url(d.source_id))
    (D/'next.json').write_text(json.dumps(info,indent=2)+'\n')
    print(check().side.value_counts(),info['cohort'])

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('crossmatch',type=Path)
    select(p.parse_args().crossmatch)
