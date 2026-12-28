"""Test the frozen visit predictor on short-interval F2−F1 differences."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from select_sample import BASE, ROOT, DATA, read, save, digest
from detector_pairs import order_stat, METHODS

def pair_indices(vis):
    # Re-derive the close pair selection with vector dot products.
    hour = vis.year_offset.to_numpy() * (365.25 * 24)
    f = vis.fov.to_numpy()
    l = vis[['east','north']].to_numpy()
    l /= np.linalg.norm(l,axis=1)[:,None]
    distinct = ~vis.year_offset.duplicated(keep=False).to_numpy()
    k = np.flatnonzero(distinct[1:] & distinct[:-1] & (f[1:]!=f[:-1]) &
        (np.diff(hour)>0) & (np.diff(hour)<5) &
        ((l[:-1]*l[1:]).sum(axis=1)>np.cos(np.deg2rad(1))))
    return np.where(f[k]==1,k,k+1),np.where(f[k]==1,k+1,k)

def main():
    h,file=(ROOT/'Diagnostics.sha256').read_text().split()
    assert digest(ROOT/file)==h
    stars=read(BASE/'out/field_coverage.tsv').set_index('source_id')
    visits=read(BASE/'out/field_visits.tsv')
    known=read(DATA/'pairs.tsv').set_index(['source_id','method'])
    rows=[]
    for sid,vis in visits.groupby('source_id'):
        i,j=pair_indices(vis)
        star=stars.loc[sid]
        for m in METHODS:
            p=known.loc[(sid,m)]
            assert len(i)==p.all_pairs_n
            y=vis[m].to_numpy()
            raw=y[j]-y[i]
            if len(i)>=5:
                np.testing.assert_allclose(np.median(raw),p.all_pairs,atol=2.e-7)
            x=vis[m+'_visits'].to_numpy()
            if np.isnan(x).all():continue
            assert np.isfinite(x).all() and 2.81<=star.G<=3.81
            assert np.ptp(vis[m+'_old'])<1.e-8
            row=dict(source_id=sid,G=star.G,color=star.color,inside=.545<=star.color<=1.545,
                     method=m,n_pairs=len(i))
            if len(i)>=5:
                pred=x[j]-x[i]
                adj=raw-pred
                mr=np.median(raw)
                ma=np.median(adj)
                row.update(before=mr,expected=np.median(pred),after=ma,
                    gain_abs_star=abs(mr)-abs(ma),gain_abs_pair=np.median(abs(raw))-np.median(abs(adj)),
                    absolute_before=np.median(abs(raw)),absolute_after=np.median(abs(adj)))
            rows.append(row)
    a=pd.DataFrame(rows)
    assert len(a)==278 and a.source_id.nunique()==139
    save('transfer',a)
    rows=[]
    for (method,inside),frame in a.groupby(['method','inside']):
        g=frame[frame.n_pairs>=5]
        r=spearmanr(g.before,g.expected)[0]
        for stat in ['before','expected','after','gain_abs_star','gain_abs_pair','absolute_before','absolute_after']:
            v=g[stat].to_numpy()
            lo,hi=order_stat(v)
            rows.append(dict(method=method,inside=inside,chosen=len(frame),used=len(g),pairs=g.n_pairs.sum(),
                stat=stat,positive=(v>0).sum(),median=np.median(v),lower=lo,upper=hi,spearman=r))
    t=pd.DataFrame(rows)
    save('transfer_summary',t)
    print(t[t.method=='median'].round(2).to_string(index=False))

if __name__=='__main__':main()
