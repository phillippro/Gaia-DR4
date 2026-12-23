"""Measured differential position and outlier-risk tests. No correction is applied to archived positions."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor, HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline
from sklearn.metrics import average_precision_score,roc_auc_score,brier_score_loss
P=Path(__file__).resolve().parent
def build(file,pares):
    o=pd.read_parquet(file).sort_values(['source_id','t']).reset_index(drop=True)
    ids=o.source_id
    b=ids.ne(ids.shift(fill_value=-1))
    idx=(b|(o.t.diff()*365.25>.3)).groupby(ids).cumsum()
    o['fold']=(idx-1)%3
    d=pd.read_csv(P/'selection.csv',dtype={'region':str}).set_index('source_id')
    d=d.loc[ids].reset_index()
    print(len(o),int(o.nccd.sum()),o.source_id.nunique(),o.region.unique())
    # Centre across the contributing CCDs of each transit. Constrain the residual coefficient
    # through a zero-centred 0.02 inverse-micron Gaussian penalty. Exclude the scoring fold.
    def other(a):
        return a.groupby(ids).transform('sum')-a.groupby([ids,o.fold]).transform('sum')
    o['bhat']=other(o.cross)/(other(o['info'])+2500.)
    o['G']=d.phot_g_mean_mag
    o['colour']=d.bp_rp
    o['logg']=d.logg
    o['ruwe']=d.ruwe
    o['ipd']=d.ipd_gof_harmonic_amplitude
    o['multi']=d.ipd_frac_multi_peak
    o['u']=np.sqrt(np.maximum(0,o.chi/np.maximum(o.nc-1,1)))
    o['other_u']=np.sqrt(other(o.chi)/other(o.nc-1).clip(lower=1))
    o['key']=(o.t*1e8).round().astype('int64')
    assert not o.duplicated(['source_id','key']).any()
    x=pd.read_parquet(pares)
    x=x[x.region.isin(o.region.unique())].copy()
    for j in [0,1]:
        s=str(j)
        x['key']=(x['t'+s]*1e8).round().astype('int64')
        fields=['source_id','key','fold','fov','C','u','nc','nu','nue','bhat','other_u','acrate','gclass','gate','ruwe','ipd','multi','chi','row','zeta']
        matches=o[fields].rename(columns={k:k+'_'+s for k in fields[3:]})
        x=x.merge(matches,on=['source_id','key','fold'],how='left',validate='1:1')
        assert (x['fov_'+s]==j).all()
    assert np.allclose(x.bhat_0,x.bhat_1)
    x['dcol']=x.C_0-x.C_1
    x['dchrom']=x.bhat_0*x.dcol
    o=o[o.valid & (o.nc>=4)&(o.groupby(ids).t.transform('size')>=30)].copy()
    o=o[o.groupby('source_id').t.transform(lambda a: a.max()-a.min())>=1].reset_index(drop=True)
    return o,x
def coupled(o,x):
    o['original']=o.dY
    o['slope']=o.dY-o.bhat*o.dC
    x['original']=x.d5
    x['slope']=x.d5-x.dchrom
    x['template']=x.dbase
    x['combined']=np.where(x.selected,x.dbase,x.slope)
    for table,label,outcome,features in [
        (o,'CCD','slope',['G','colour','logg','dC','t','nu','gclass','gate','fov','row','acrate','zeta','bhat']),
        (x,'FoV','combined',['G','colour','logg','dcol','dchrom','t0','nu_0','row_0','row_1','acrate_0','acrate_1','u0','u1','dT','bhat_0','selected'])]:
        table['plus_tree']=np.nan
        for r in sorted(table.region.unique()):
            m=table.region==r
            mod=HistGradientBoostingRegressor(max_iter=64,max_leaf_nodes=10,learning_rate=.075,min_samples_leaf=120,l2_regularization=1,random_state=7,early_stopping=False)
            z=table[features].astype(float).values
            mod.fit(z[~m],np.clip(table.loc[~m,outcome].values,-.5,.5))
            table.loc[m,'plus_tree']=table.loc[m,outcome].values-mod.predict(z[m])
    return o,x
def offsets(o,x):
    out=[]
    for table,label,base in [(o,'CCD','original'),(x,'FoV','template')]:
        for group,select in [('all',table.G<16),('G<14',table.G<14),('G>=14',table.G>=14)]+[(s,table.region==s) for s in sorted(table.region.unique())]:
            a=table[select]
            for method in ['original','slope','template','combined','plus_tree']:
                if method not in table.columns:continue
                v=a[method].abs()*1000
                b=a[base].abs()*1000
                by=(b-v).groupby(a.source_id).mean()
                out.append(dict(test=label,subset=group,model=method,stars=len(by),n=len(v),mean_abs_uas=v.mean(),median_abs_uas=v.median(),pooled_gain_pct=100*(1-v.mean()/b.mean()),star_gain_pct=100*by.mean()/b.groupby(a.source_id).mean().mean(),n_improved=int((by>0).sum())))
    pd.DataFrame(out).to_csv('offsets.csv',index=False,float_format='%.7f')
def risk(x):
    x=x.copy()
    x['max_u']=x[['u_0','u_1']].max(axis=1)
    x['min_nc']=x[['nc_0','nc_1']].min(axis=1)
    x['u_pair']=np.sqrt((x.chi_0+x.chi_1)/(x.nc_0+x.nc_1-2))
    x['absz']=(x.dbase/x.sigma).abs()
    core=['G','colour','logg','sigma','t0','u0','u1','dT']
    per=['u_pair','max_u','min_nc','nc_0','nc_1','acrate_0','acrate_1','dcol','nu_0','nue_0','gclass_0','gate_0']
    quality=['ipd_0','multi_0']
    x['excess']=x.absz>5
    x['bad']=x.absz>3
    x['lin_u']=np.log(x.u_pair.clip(.01))
    x['lin_s']=np.log(x.sigma)
    x['lin_max']=np.log(x.max_u.clip(.01))
    x['lnipd']=np.log(x.ipd_0.clip(lower=.001))
    x['lnmulti']=np.log1p(x.multi_0)
    records=[]
    for tag,cols in [('scatter',None),('logit',['lin_u','lin_max','min_nc','lin_s','G','colour']),('logit_ipd',['lin_u','lin_max','min_nc','lin_s','G','colour','lnipd','lnmulti']),('catalog',core+quality),('ccd',core+per),('ccd_ipd',core+per+quality)]:
        x['prob']=np.nan
        for r in sorted(x.region.unique()):
            m=x.region==r
            if tag=='scatter':
                x.loc[m,'prob']=x.loc[m,'u_pair']
                continue
            if tag.startswith('logit'):
                model=make_pipeline(SimpleImputer(strategy='median'),StandardScaler(),LogisticRegression(C=1.,max_iter=800))
            else:
                model=HistGradientBoostingClassifier(max_iter=50,max_leaf_nodes=8,min_samples_leaf=90,learning_rate=.08,l2_regularization=2.,random_state=7,early_stopping=False)
            z=x[cols].values
            model.fit(z[~m],x.excess.values[~m])
            x.loc[m,'prob']=model.predict_proba(z[m])[:,1]
        assert np.isfinite(x.prob).all()
        for fraction in [.01,.05]:
            # Give each sky region the same review fraction.
            x['flag']=x.groupby('region').prob.rank(method='first',ascending=False)<=np.ceil(x.groupby('region').prob.transform('size')*fraction)
            for label,g in [('all',x)]+list(x.groupby('region'))+[('RUWE<=1.4',x[x.ruwe_0<=1.4])]:
                hit=g.excess&g.flag
                records.append(dict(model=tag,subset=label,budget=fraction,n=len(g),flags=g.flag.sum(),extreme=g.excess.sum(),caught=hit.sum(),extreme_stars=g[g.excess].source_id.nunique(),flag_stars=g[g.flag].source_id.nunique(),caught_stars=g[hit].source_id.nunique(),recall5=hit.sum()/max(1,g.excess.sum()),precision5=hit.sum()/max(1,g.flag.sum()),recall3=(g.bad&g.flag).sum()/max(1,g.bad.sum()),ap=average_precision_score(g.excess,g.prob) if g.excess.any() else np.nan))
        x['score_'+tag]=x.prob
    pd.DataFrame(records).to_csv('screen.csv',index=False,float_format='%.7f')
    x[['source_id','region','t0','t1','sigma','absz','ruwe_0','ipd_0','u_pair','d5','dbase','combined','plus_tree']+[k for k in x.columns if k.startswith('score_')]].to_parquet('pair_predictions.parquet',index=False,compression='zstd')
if __name__=='__main__':
    o,x=build(sys.argv[1],sys.argv[2])
    print('rows and pairs',len(o),len(x),flush=True)
    coupled(o,x)
    offsets(o,x)
    risk(x)
