"""Cross-check the archived tables, including each available input product."""
import json
import pandas as pd,numpy as np
from pathlib import Path
def check(root=Path('results')):
    def csv(key):return pd.read_csv(root/f'{key}.csv',dtype={'transit_id':str,'linked_transit':str})
    audit=json.loads((root/'audit.json').read_text())['totals']
    archive=json.loads((root/'archive.json').read_text())
    summary=json.loads((root/'summary.json').read_text())
    assert sum(x['usable'] for x in archive['files'])==audit['queries']==csv('counts').queried.sum()
    assert csv('counts').pairs.sum()==audit['pairs']
    grid=csv('shift_grid').set_index('shift_mas')
    assert grid.loc[0,'pairs']==summary['A']['targets']
    for s,k in [(-1500,'negative'),(1500,'positive')]:
        assert grid.loc[s,'pairs']==summary['sky'][k]
    bw=csv('b_windows')
    published=csv('published_b')
    assert set(bw.linked_transit.dropna())<=set(published.transit_id)
    assert bw.linked_transit.notna().sum()==bw.linked_transit.nunique()
    b=csv('b_physical')
    assert b.idx.max()<len(bw) and (b.number_mp.to_numpy()==bw.number_mp.to_numpy()[b.idx]).all()
    assert set(b.loc[b.margin<=0,'star'])<=set(csv('external').star)
    s=csv('products')
    a=csv('audit_events').set_index('star')
    assert len(s)==3*len(a) and not s.duplicated(['star','product']).any()
    for key,group in s.groupby('product'):
        col=dict(EPOCH_ASTROMETRY='ast',EPOCH_PHOTOMETRY_CCD='phot',EPOCH_IMAGE='image')[key]
        assert np.array_equal(group.exists,(a.loc[group.star,col]>0))
    assert a.index.is_unique
    c=csv('contact')
    assert ((c.overlap_s>=0)&(c.overlap_s<c.E+1.e-6)).all()
    assert c.loc[c.overlap_s>0,'af'].tolist()==[1,8,9]
    assert len(csv('phase_null'))==len(csv('null3'))==summary['noise']['transits']
    print('PASS',archive['asteroids'],'asteroids;',audit['queries'],'transits;',len(bw),'predicted windows; available products',int(s.exists.sum()))
if __name__=='__main__':check()
