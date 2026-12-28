"""Estimate star-level contrasts between Gaia's two fields of view, in microarcseconds."""
from select_sample import read, save, digest, ROOT, BASE, DATA
import numpy as np
import pandas as pd
from scipy.stats import binom
import sys
METHODS=['median','weighted']
SKY=['east','north','mu_e','mu_n','pf']
BANDS=['under','range','edge','4.0','4.5','5.0','5.5']

def med(y):
    return np.median(y,axis=0) if len(y)>=5 else np.full(2,np.nan)

def contrasts(d):
    fov=d.fov.to_numpy(int)
    X=d[SKY].to_numpy()
    y=d[METHODS].to_numpy()
    field=fov-1.5
    t=d.year_offset.to_numpy()*365.25*24.
    dt=np.diff(t)
    duplicate=d.year_offset.duplicated(keep=False).to_numpy()
    assert np.all(dt>=0) and np.isin(fov,[1,2]).all()
    theta=np.arctan2(X[:,0],X[:,1])
    rot=np.abs(np.rad2deg(np.diff(np.unwrap(theta))))
    use=(dt>0)&(dt<5.)&(rot<1.)&(np.diff(fov)!=0)&~duplicate[1:]&~duplicate[:-1]
    sign=np.diff(fov)
    delta=np.diff(y,axis=0)*sign[:,None]
    cols={'all_pairs':use,'first_1':use&(sign==1),'first_2':use&(sign==-1),
          'same_row':use&(np.diff(d.row.to_numpy())==0)}
    values={k:med(delta[mask]) for k,mask in cols.items()}
    counts={k+'_n':int(mask.sum()) for k,mask in cols.items()}
    # F2-F1 after interpolating the outer two observations of the same field.
    trip=use[1:]&use[:-1]
    assert np.all(dt[1:]+dt[:-1]>0)
    w=dt[:-1]/(dt[1:]+dt[:-1])
    interp=y[1:-1]-(1.-w[:,None])*y[:-2]-w[:,None]*y[2:]
    triple=interp*sign[:-1,None]
    # Equivalently, average the neighboring contrasts with barycentric weights.
    np.testing.assert_allclose(triple[trip],((1-w[:,None])*delta[:-1]+w[:,None]*delta[1:])[trip],
                               rtol=1e-10,atol=1e-7)
    for k,mask in [('triplet',trip),('outer_1',trip&(sign[:-1]==1)),('outer_2',trip&(sign[:-1]==-1))]:
        values[k]=med(triple[mask])
        counts[k+'_n']=int(mask.sum())
    # The signed contrast is fit simultaneously with the five astrometric terms.
    # Field 1 and field 2 intercepts = common - contrast/2 and common + contrast/2.
    B=np.c_[X,np.ones(len(X)),field]
    coef,_,rank,_=np.linalg.lstsq(B,y,rcond=None)
    values['raw_constant']=np.linalg.lstsq(B[:,:6],y,rcond=None)[0][5]
    if rank==7:
        values.update(common=coef[5],contrast=coef[6],f1=coef[5]-.5*coef[6],f2=coef[5]+.5*coef[6])
        values['sky_resid_pair']=med((np.diff(y-X@coef[:5],axis=0)*sign[:,None])[use])
        rows=pd.get_dummies(d.row,drop_first=True).to_numpy(dtype=float)
        Br=np.c_[B,rows]
        rb,_,rnk,_=np.linalg.lstsq(Br,y,rcond=None)
        if rnk==Br.shape[1]:values['contrast_rows']=rb[6]
    result=[]
    for j,m in enumerate(METHODS):
        result.append(dict(method=m,**counts,**{k:float(v[j]) for k,v in values.items()}))
    return result

def order_stat(values):
    # Equal-tailed distribution-free interval for the population median
    # under independent sampling of stars. Never assign pair-level error bars.
    v=np.sort(np.asarray(values,float))
    n=len(v)
    q=np.arange(1,n//2+1)
    ok=q[2*binom.cdf(q-1,n,.5)<=.05]
    if not len(ok):return np.nan,np.nan
    j=ok[-1]-1
    return v[j],v[-1-j]

def summarize(frame,keylist):
    rows=[]
    for method in METHODS:
        u=frame[frame.method==method]
        for tag in BANDS+['all4to6']:
            chosen=u[u.band.isin(BANDS[3:])] if tag=='all4to6' else u[u.band==tag]
            for k in keylist:
                v=chosen[k].dropna().to_numpy()
                if not len(v):continue
                lo,hi=order_stat(v)
                q1,mid,q3=np.percentile(v,[25,50,75])
                rows.append(dict(method=method,band=tag,stat=k,n=len(v),positive=(v>0).sum(),median=mid,
                    lower=lo,upper=hi,q25=q1,q75=q3))
    return pd.DataFrame(rows)

def main():
    h,name=(ROOT/'Pairs.sha256').read_text().split()
    assert digest(ROOT/name)==h
    stars=read(BASE/'out/field_coverage.tsv').set_index('source_id')
    v=read(BASE/'out/field_visits.tsv')
    assert len(v)==31121 and v.source_id.nunique()==471 and not v.duplicated(['source_id','transit_id']).any()
    pairs=[]
    for sid,d in v.groupby('source_id'):
        r=stars.loc[sid]
        assert len(d)==r.visits and r.status=='ok'
        pairs.extend(dict(source_id=sid,band=r.band,G=r.G,**x) for x in contrasts(d.sort_values('year_offset',kind='stable')))
    a=pd.DataFrame(pairs)
    orig=read(BASE/'out/field_measurements.tsv').set_index(['source_id','method'])
    np.testing.assert_allclose(a.raw_constant,orig.loc[pd.MultiIndex.from_frame(a[['source_id','method']]),'offset'],atol=1.e-6)
    for key in ['first_1','first_2']:
        a['both_'+key]=a[key].where(a.first_1.notna()&a.first_2.notna())
    a['triplet_common']=a.common.where(a.triplet.notna())
    a['triplet_contrast']=a.contrast.where(a.triplet.notna())
    a['triplet_diff']=a.triplet-a.contrast
    keylist=[k for k in a if k not in ['source_id','band','G','method'] and not k.endswith('_n')]
    tab=summarize(a,keylist)
    save('pairs',a)
    save('pair_summary',tab)
    print(a.query("method=='median'")[[c for c in a if c.endswith('_n')]].sum())
    for k in ['all_pairs','triplet','common','contrast','contrast_rows']:
        print(tab.query("method=='median' and stat==@k")[['band','stat','n','positive','median','lower','upper']].round(1).to_string(index=False))

if __name__=='__main__':main()
