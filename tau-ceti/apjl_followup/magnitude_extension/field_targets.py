"""Freeze the post-selection audit and 12-star public archive requests."""
import argparse,json
from select_sample import read, save, epochs, exclusion_ids, G_BINS, band, RAW, DATA, np, pd

def make(partial=False):
    groups=[]
    jobs={}
    window=exclusion_ids()
    assert set(read(DATA/'sample.tsv').source_id)<=window
    for low in G_BINS:
        p=RAW/f'group_{low}.csv'
        if partial and not p.is_file():continue
        d=read(p)
        assert d.random_index.is_monotonic_increasing and d.random_index.is_unique
        assert d.phot_g_mean_mag.map(band).eq(low).all() and d.has_epoch_astrometry.all()
        assert len(d)==96 and d.source_id.is_unique
        d['band']=low
        d['use']=~d.source_id.isin(window)
        ids=d.loc[d.use,'source_id'].tolist()
        jobs.update({f'field_{low:02d}_{j//12:02d}.raw':epochs(ids[j:j+12]) for j in range(0,len(ids),12)})
        groups.append(d)
        print('G',low,'requested',len(d),'eligible',len(ids),'largest random_index',int(d.random_index.max()))
    a=pd.concat(groups,ignore_index=True)
    assert a.source_id.is_unique
    if not partial:
        save('field_roster',a)
        (DATA/'field_jobs.json').write_text(json.dumps(jobs,indent=2)+'\n')
    else:
        (RAW/'field_jobs.tmp.json').write_text(json.dumps(jobs,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--partial',action='store_true')
    make(p.parse_args().partial)
