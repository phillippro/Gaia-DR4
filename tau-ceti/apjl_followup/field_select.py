"""Define control stars before reading any new CCD files."""
import json
from paths import *
from select_epochs import urls

def bin_g(x):
    return np.select([x<2.81,x<=3.81,x<4.,x<4.5,x<5.,x<5.5],
         ['under','range','edge','4.0','4.5','5.0'],'5.5')
def choose():
    w=inp('bright6').merge(inp('rvflags')[['source_id','has_epoch_astrometry']],how='left',on='source_id',validate='one_to_one')
    assert len(w)==6595 and (w.phot_g_mean_mag<4).sum()==632
    earlier=set(read(UP/'output/comparison_stars.tsv').source_id)
    d=set(out('targets').source_id)|set(out('extra_targets').source_id)
    assert len(earlier)==284 and len(d)==226
    w['previous']=w.source_id.isin(earlier)
    w['census']=w.source_id.isin(d)
    w['frame']=~(w.census|w.previous)&w.has_epoch_astrometry.eq(True)
    w['selected']=False
    w['band']=bin_g(w.phot_g_mean_mag)
    w['rank_hash']=[hashlib.sha256(('field26:'+x).encode()).hexdigest() for x in w.source_id]
    for band,t in w[w.frame].groupby('band'):
        k=t.sort_values('rank_hash')
        if float(k.phot_g_mean_mag.min())>=4.:k=k.head(40)
        w.loc[k.index,'selected']=True
    w=w.sort_values('source_id')
    save('field_frame',w[['source_id','phot_g_mean_mag','bp_rp','band','has_epoch_astrometry','previous','census','frame','selected','rank_hash']])
    summary=save('field_counts',w.groupby('band').agg(n=('source_id','size'),epoch=('has_epoch_astrometry','sum'),census=('census','sum'),
      previous=('previous','sum'),available=('frame','sum'),targeted=('selected','sum')).reset_index())
    print(summary.to_string(index=False))
    ids=w[w.selected].sort_values('rank_hash').source_id.tolist()
    packets={f'field_{i:02d}.raw':u for i,u in enumerate(urls(ids,chunk=12))}
    (OUT/'field_requests.json').write_text(json.dumps(packets,indent=2)+'\n')
    print(len(ids),'targets',len(packets),'packets')
if __name__=='__main__':choose()
