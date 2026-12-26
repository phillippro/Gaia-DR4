"""Select previously unused bright stars inside the training colours for a test of capping before querying their DR4 observations."""
from study import *
from urllib.parse import urlencode
import argparse
D=ROOT/'captest'
D.mkdir(exist_ok=True)
(D/'cache').mkdir(exist_ok=True)
def select(path):
    assert meta('next',I)['crossmatch_sha256']==digest(path)
    x=pd.read_csv(path,sep='|',usecols=['dr3_source_id','hip_id','Gmag_dr3','bp_rp_dr3',
        'dr3_ra','dr3_dec','dr3_pmra','dr3_pmdec'],dtype={'dr3_source_id':str})
    x=x.drop_duplicates('dr3_source_id').rename(columns={'dr3_source_id':'source_id'})
    old=set(table('next',I).source_id)|set(table('selection',ROOT/'annual/inputs').source_id)|set(
        table('pilot',ROOT/'annual/inputs').source_id)|{BETA}
    old.update(table('candidates',ROOT/'outer').source_id)
    old.update(table('candidates',ROOT/'brightness').source_id)
    t=x[x.Gmag_dr3.between(3.81,4.31,inclusive='right')&
        (~x.source_id.isin(old))&(x.bp_rp_dr3.between(.545,.845,inclusive='left')|
        x.bp_rp_dr3.between(1.245,1.545,inclusive='right'))&x.source_id.notna()].copy()
    assert t.hip_id.nunique()==t.source_id.nunique()==len(t)
    t['side']=np.where(t.bp_rp_dr3<.845,'blue','red')
    t=t.sort_values('source_id')
    p=D/'candidates.tsv'
    data=t.to_csv(index=False,sep='\t',float_format='%.17g').encode()
    if p.exists():assert p.read_bytes()==data
    else:p.write_bytes(data)
    print(t.groupby('side').bp_rp_dr3.agg(['size','min','max']))
    q=meta('next',I)['adql'].split(' IN (')[0]+' IN ('+','.join(t.source_id)+')'
    url='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
    dump('request',dict(query=q,source_url=url,sha256=digest(p),parent=digest(path)),D)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('crossmatch',type=Path)
    select(ap.parse_args().crossmatch)
