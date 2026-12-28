"""Rebuild the nonoverlap rule for the alternative CLS-only survey."""
from pathlib import Path
import pandas as pd,numpy as np,pyarrow.parquet as pq,sys

def run(proj,out):
    inputs=proj/'selection/inputs'
    h=pq.read_table(inputs/'volume/catalogue.parquet',use_threads=False).to_pandas()
    seq=pd.read_csv(inputs/'dwarf_G.csv').sort_values('m_msun')
    g=h.phot_g_mean_mag+5*np.log10(h.parallax/100)
    m=np.interp(g,seq.M_G_monotone.to_numpy()[::-1],seq.m_msun.to_numpy()[::-1])
    delta=h.bp_rp-np.interp(m,seq.m_msun,seq.bp_rp)
    h['sky']=h.source_id//(1<<59)
    h['stratum']=4*np.searchsorted([.8,1.],m,side='right')+2*(h.parallax>=10).astype(int)+(~h.sky.isin([0,1,3,5,6,10])).astype(int)
    cells=h[(m>=.6)&(m<=1.4)&(abs(delta)<=.15)].set_index('source_id')['stratum']
    t=pd.read_csv(out/'california.csv',dtype=str)
    t=t.loc[t.match=='pass'].copy()
    t['source_id']=t.dr4.astype('int64')
    assert len(t)==493 and t.source_id.is_unique
    t['stratum']=t.source_id.map(cells).fillna(-1).astype(int)
    extra=pd.read_csv(out/'field_removed.csv',dtype=str)
    t['already_removed']=t.dr4.isin(extra.source_id)
    t['extra']=(t.stratum>=0)&~t.already_removed
    t['selected']=t.dr4.isin(pd.read_csv(out/'field_events.csv',dtype=str).source_id)
    t['window']=t.dr4.isin(pd.read_csv(out/'schedules.csv',dtype=str).source_id)
    assert not t.selected.any()
    assert (t.stratum>=0).sum()==348
    t[['idx','name','dr4','stratum','already_removed','extra','selected','window']].to_csv(out/'legacy_links.csv',index=False)
    print('CLS total 493',sum(t.extra),'additional field removals',sum(t.extra&t.window),'extra schedules')
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
