"""Transfer of field-star AL offsets across epochs and fields of view."""
from paths import *
import field as f
import io,json
from scipy.stats import spearmanr,binomtest
COLUMNS=['east','north','mu_e','mu_n','pf']
METHODS=['median','weighted']
def summary(visits,stars):
    split=[]
    for sid,t in visits.groupby('source_id'):
        X=np.column_stack([t[COLUMNS].values,np.ones(len(t))])
        y=t[METHODS].values
        for name,pre in [('time',t.year_offset<0.),('field',t.fov==1)]:
            u,v=pre.to_numpy(),~pre.to_numpy()
            a,b=u.sum(),v.sum()
            if min(a,b)<10 or min(np.linalg.matrix_rank(X[i]) for i in (u,v))<6:continue
            coef=[np.linalg.lstsq(X[i],y[i],rcond=None)[0][-1] for i in (u,v)]
            for j,key in enumerate(METHODS):
                split.append(dict(source_id=sid,split=name,method=key,band=stars.loc[sid,'band'],
                                   n1=a,n2=b,offset1=coef[0][j],offset2=coef[1][j]))
    s=save('field_split',split)
    tab=[]
    for (me,k,b),t in s.groupby(['method','split','band']):
        corr=spearmanr(t.offset1,t.offset2)[0] if len(t)>2 else np.nan
        tab.append(dict(method=me,split=k,band=b,n=len(t),same=(t.offset1*t.offset2>0).sum(),
              first=t.offset1.median(),second=t.offset2.median(),paired=(t.offset2-t.offset1).median(),
              abs_paired=abs(t.offset2-t.offset1).median(),r_s=corr))
    a=save('field_split_summary',tab)
    print(a.query("method=='median' and band=='range'").round(2).to_string(index=False))

def held(d,view):
    # Refit the initial CCD solution and the five nuisance columns for each fold.
    keys=METHODS+[k+'_'+model for model in ['old','visits'] for k in METHODS]
    corr=view[keys[2:]].values
    assert np.isfinite(corr).all()
    n=len(view)
    errors=np.zeros((n,6))
    for k in np.unique(d.groups):
        keep=d.groups!=k
        if np.linalg.matrix_rank(d.h[keep])<5:return None
        m=d.reduce(keep)[-1]
        y=np.tile(np.column_stack([m[key]*1000 for key in METHODS]),(1,3))
        y[:,2:]-=corr
        b=np.linalg.lstsq(d.h[keep],y[keep],rcond=None)[0]
        errors[~keep]=y[~keep]-d.h[~keep]@b
    return np.sqrt((errors**2).mean(0)).reshape(3,2)
def predictions(visits,stars):
    pool=set(out('field_measurements').query('eligible').source_id)
    req=json.loads((OUT/'field_requests.json').read_text())
    records=[];lost=[]
    for name,u in req.items():
        ids=f.source_ids(u)
        if not pool.intersection(ids):continue
        data=f.table_map((RAW/name).read_bytes(),ids)
        for sid in ids:
            if sid not in pool:continue
            row=stars.loc[sid]
            d=f.st.Epochs(io.BytesIO(data[sid]),sid,plx=row.plx,rv=row.rv)
            view=visits[visits.source_id==sid]
            assert list(d.ids.astype(str))==list(view.transit_id)
            z=held(d,view)
            if z is None:
                lost.append(sid);continue
            for j,m in enumerate(METHODS):
                records.append(dict(source_id=sid,G=row.G,color=row.color,inside=Czone(row.color),
                  method=m,raw=z[0,j],old=z[1,j],visits=z[2,j],gain_old=z[0,j]-z[1,j],
                  gain_visits=z[0,j]-z[2,j],increment=z[1,j]-z[2,j]))
    assert not lost,lost
    x=save('field_holdout',records)
    rows=[]
    for (m,group),s in x.groupby(['method','inside']):
        for case in ['gain_old','gain_visits','increment']:
            a=s[case].values
            rng=np.random.default_rng(20261226)
            sims=np.median(rng.choice(a,(5000,len(a))),axis=1)
            rows.append(dict(method=m,inside=group,score=case,n=len(a),pos=(a>0).sum(),median=np.median(a),
                         lo=np.quantile(sims,.025),hi=np.quantile(sims,.975)))
    t=save('field_holdout_summary',rows)
    print(t[t.method=='median'].round(1).to_string(index=False))
def main():
    view=out('field_visits')
    stars=out('field_coverage').set_index('source_id')
    assert set(view.source_id)==set(stars.index[stars.status=='ok'])
    summary(view,stars)
    predictions(view,stars)
if __name__=='__main__':main()

