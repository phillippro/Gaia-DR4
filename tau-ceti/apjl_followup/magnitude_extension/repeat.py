"""Independent half-mission reductions and prediction of a star's own offset."""
import io, json, sys
from urllib.parse import urlparse, parse_qs
from scipy.stats import rankdata, spearmanr
from select_sample import ROOT, BASE, DATA, read, save, digest, np, pd
from detector_pairs import METHODS, BANDS, order_stat
sys.path.insert(0,str(BASE.parent/'independent_validation'/'epoch'))
from data import Epochs
from bright_archive import table_map
SEED=20261228

def correlation(x,y,rng):
    n=len(x)
    r=spearmanr(x,y)[0]
    k=rng.integers(0,n,size=(5000,n))
    # Rerank each bootstrap draw, including exact ties from resampling.
    def norm(v):
        ranks=rankdata(v[k],axis=1)
        ranks-=ranks.mean(1,keepdims=True)
        return ranks/np.linalg.norm(ranks,axis=1,keepdims=True)
    rb=(norm(x)*norm(y)).sum(1)
    assert np.isfinite(rb).all()
    return r,*np.percentile(rb,[2.5,97.5])

def split(d,vis):
    assert list(vis.transit_id)==list(d.ids)
    X=np.c_[d.h,np.ones(len(d.h))]
    pred=vis[[m+'_visits' for m in METHODS]].to_numpy()
    data={}
    for key,test in [('early',d.time<0),('late',d.time>=0)]:
        if test.sum()<10 or np.linalg.matrix_rank(X[test])<6:return
        y=d.reduce(train=test)[-1]
        Y=np.c_[y['median'],y['weighted']]*1.e3
        # The final least-squares row gives the intercept as a linear map.
        w=np.linalg.pinv(X[test])[-1]
        np.testing.assert_allclose(w@X[test],np.eye(6)[-1],atol=1.e-8)
        b=w@Y[test]
        p=w@pred[test]
        data[key]=b
        data[key+'_pred']=p
        data[key+'_resid']=b-p
        if np.isfinite(p).all():
            check=np.linalg.lstsq(X[test],Y[test]-pred[test],rcond=None)[0][-1]
            np.testing.assert_allclose(check,b-p,atol=1.e-6)
    return data

def main():
    h,file=(ROOT/'Repeat.sha256').read_text().split()
    assert digest(ROOT/file)==h
    frames=read(BASE/'out/field_coverage.tsv').set_index('source_id')
    views={sid:g for sid,g in read(BASE/'out/field_visits.tsv').groupby('source_id')}
    packets=json.loads((BASE/'out/field_requests.json').read_text())
    rows=[]
    for name,url in packets.items():
        ids=parse_qs(urlparse(url).query)['ID'][0].split(',')
        sources=table_map((BASE/'raw'/name).read_bytes(),ids)
        for sid in ids:
            if sid not in views:continue
            m=frames.loc[sid]
            d=Epochs(io.BytesIO(sources[sid]),sid,plx=m.plx,rv=m.rv)
            z=split(d,views[sid])
            if z is None:continue
            for j,method in enumerate(METHODS):
                rows.append(dict(source_id=sid,G=m.G,color=m.color,band=m.band,method=method,
                       inside=.545<=m.color<=1.545,n_early=(d.time<0).sum(),n_late=(d.time>=0).sum(),
                       **{k:v[j] for k,v in z.items()}))
    a=pd.DataFrame(rows)
    prev=read(BASE/'out/field_split.tsv').query("split=='time'")[['source_id','method','offset1','offset2']]
    assert set(prev.source_id)==set(a.source_id)
    a=a.merge(prev,on=['source_id','method'],validate='one_to_one')
    a['gain']=abs(a.late_resid)-abs(a.late_resid-a.early_resid)
    assert (a.early_pred.notna()==(a.band=='range')).all()
    save('repeat_halves',a)
    rows=[]
    rng=np.random.default_rng(SEED)
    for method in METHODS:
        h=a[a.method==method]
        for band in ['under','range','inside','outside','edge','all4to6']:
            if band in ['under','range','edge']:g=h[h.band==band]
            elif band=='all4to6':g=h[h.G>=4]
            else:g=h[(h.band=='range') & h.inside.eq(band=='inside')]
            for stage in ['raw','resid']:
                k='' if stage=='raw' else '_resid'
                x=g['early'+k].values
                y=g['late'+k].values
                if not np.isfinite(x).all():continue
                r,lo,hi=correlation(x,y,rng)
                info=dict(method=method,band=band,stage=stage,n=len(x),same=(x*y>0).sum(),
                    first=np.median(x),second=np.median(y),med_abs=np.median(abs(y-x)),rho=r,lo=lo,hi=hi)
                if stage=='resid':
                    low,high=order_stat(g.gain)
                    info.update(improved=(g.gain>0).sum(),gain=g.gain.median(),gain_lo=low,gain_hi=high)
                rows.append(info)
    t=pd.DataFrame(rows)
    save('repeat_summary',t)
    print(t[(t.band.isin(['range','inside','outside']))].round(3).to_string(index=False))
if __name__=='__main__':main()
