"""Spatial and timing controls for paired-field along-scan contrasts (mas)."""
import os
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import HuberRegressor
from itertools import product
def evaluate(df, comparisons, name):
    out=[]
    for x,y in comparisons:
        p=df[[x,y,'source_id','region']].copy()
        p[[x,y]]=p[[x,y]].abs()*1000
        g=p.groupby('source_id')[[x,y]].mean()
        r=p.groupby('region')[[x,y]].mean()
        assert len(r)==12
        rr=r[x]-r[y]
        flip=np.array(list(product([-1,1],repeat=len(rr))))
        pflip=(np.abs(flip@rr.values)>=abs(rr.sum())-1e-10).mean()
        B=np.random.default_rng(552).integers(0,len(r),(20000,len(r)))
        lo,hi=np.percentile(100*(1-r[x].to_numpy()[B].mean(1)/r[y].to_numpy()[B].mean(1)),[2.5,97.5])
        out.append(dict(sample=name,model=x,base=y,n_pairs=len(p),stars=len(g),improved_regions=int((rr<0).sum()),improved_stars=int((g[x]<g[y]).sum()),region_mae_uas=r[x].mean(),region_mae_base_uas=r[y].mean(),region_gain_pct=100*(1-r[x].mean()/r[y].mean()),star_gain_pct=100*(1-g[x].mean()/g[y].mean()),pairs_gain_pct=100*(1-p[x].mean()/p[y].mean()),median_star_gain_uas=np.median(g[y]-g[x]),region_lo_pct=lo,region_hi_pct=hi,paired_flip_p=pflip))
    return out
    
def subgroups(d, comparisons):
    out=[]
    use=d.groupby('source_id').selected.transform('any')
    for desc,mask in {'all':d.G<16,'G<12':d.G<12,'12<=G<14':d.G.between(12,14,inclusive='left'),'14<=G<16':d.G>=14,
                      'selected fold':d.selected,'unselected fold':~d.selected,'ever selected star':use,
                      'never selected star':~use, 'short interval':d.t0<d.t1,'long interval':d.t0>d.t1,
                      'n10<5':d.n10<5,'5<=n10<32':(d.n10>=5)&(d.n10<32),'n10>=32':d.n10>=32}.items():
        sub=d.loc[mask]
        for x,y in comparisons:
            a,b=sub[x].abs()*1000,sub[y].abs()*1000
            out.append(dict(group=desc,model=x,base=y,pairs=len(sub),stars=sub.source_id.nunique(),mae_uas=a.mean(),base_mae_uas=b.mean(),pair_gain_pct=100*(1-a.mean()/b.mean()),contrib_to_whole_pool_uas=(b-a).sum()/len(d)))
    return out

def main():
    q=Path(sys.argv[1] if len(sys.argv)>1 else '../input/contrasts.parquet')
    d=pd.read_parquet(q)
    y=d.dbase.to_numpy()
    c=np.clip(d.colour.fillna(1.9).to_numpy()-1.4,-2,2.5)
    g=d.G.to_numpy()-14.
    l=d.logg.fillna(4).to_numpy()-4.
    A=np.column_stack([d.dT*b for b in (np.ones(len(d)),c,c*c,g,l,c*l,c*g)])
    local=d[['local10','local60']].fillna(0).to_numpy()
    # Swap first and second chronological halves within source, FoV order and availability.
    key=[d.source_id, d.t0<d.t1, d.n10>=5, d.n60>=5]
    grp=d.groupby(key,sort=False)
    order=np.lexsort((d.t0,grp.ngroup()))
    size=grp.t0.transform('size').to_numpy()[order]
    idx=grp.t0.rank(method='first').to_numpy()[order].astype(int)-1
    swap=order.copy()
    swap[order]=order[np.arange(len(d))-idx+(idx+size//2)%size]
    assert np.array_equal(np.sort(swap),np.arange(len(d)))
    for a in key:assert np.array_equal(a.to_numpy(),a.to_numpy()[swap])
    lag=np.abs(d.t0.to_numpy()-d.t0.to_numpy()[swap])*365.25
    eligible=(lag>=1)&(d.n60>=5)
    # Filter whole permutation cycles to retain exactly the same peer values in the matched comparison.
    eligible=eligible.groupby(key).transform('all').to_numpy()
    assert np.array_equal(eligible,eligible[swap])
    print('matched',eligible.sum(),np.percentile(lag[eligible],[0,50,100]),flush=True)
    frozen=np.full(len(y),np.nan)
    pred=np.full((len(y),3),np.nan)
    coefs=[]
    for reg in sorted(set(d.region)):
        test=d.region.to_numpy()==reg
        for i,X in enumerate([A,np.c_[A,local],np.c_[A,local[swap]]]):
            fit=HuberRegressor(epsilon=1.35,alpha=.001,max_iter=300)
            fit.fit(X[~test],np.clip(y[~test],-.6,.6))
            pred[test,i]=fit.predict(X[test])
            if i==1:frozen[test]=fit.predict(np.c_[A[test],local[swap[test]]])
            if i>0:coefs.append(dict(region=reg,model='real' if i==1 else 'shift',w10=fit.coef_[-2],w60=fit.coef_[-1]))
        print(reg,flush=True)
    d['global']=y-pred[:,0]
    d['real']=y-pred[:,1]
    d['shift_refit']=y-pred[:,2]
    d['shift_frozen']=y-frozen
    allpairs=[('global','dbase'),('real','dbase'),('real','global')]
    matchpairs=[('real','global'),('real','shift_refit'),('real','shift_frozen'),('shift_refit','global')]
    res=evaluate(d,allpairs,'full')+evaluate(d[eligible],matchpairs,'matched')
    pd.DataFrame(res).to_csv('comparison.csv',index=False,float_format='%.8f')
    print(pd.DataFrame(res).to_string(),flush=True)
    pd.DataFrame(coefs).to_csv('weights.csv',index=False,float_format='%.8f')
    pd.DataFrame(subgroups(d,allpairs)).to_csv('subgroups.csv',index=False,float_format='%.8f')
    pd.DataFrame(dict(timing_lag_days=lag[eligible])).describe().to_csv('lag.csv',float_format='%.7f')
    def regtab(d,z):
        q=d.groupby('region')[['dbase','global','real','shift_refit','shift_frozen']].agg(lambda v:v.abs().mean()*1000)
        q.insert(0,'sample',z)
        return q
    pd.concat([regtab(d,'full'),regtab(d[eligible],'matched')]).to_csv('regional_mae_uas.csv',float_format='%.8f')
if __name__=='__main__':main()
