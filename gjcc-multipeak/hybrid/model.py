"""Train on historical regions, set thresholds in separate regions. No external data read."""
from pathlib import Path
import os,sys,json,time,argparse
from features import R,H,plan,filehash,KEYS,NATIVE
import numpy as np,pandas as pd,joblib,sklearn
from sklearn.ensemble import HistGradientBoostingClassifier as HGB

SCORE=['ml','hy','local','plain']
PEAK=['f_a_period','f_b_period','o_oo_period']
SEED=271226

def classifier(it=160,seed=SEED):
    return HGB(max_iter=it,max_leaf_nodes=15,min_samples_leaf=50,learning_rate=.085,
               l2_regularization=1.5,early_stopping=False,random_state=seed)
def data():
    tbl=pd.read_parquet(H/'development_features.parquet')
    truth=pd.read_parquet(R/'science/field_pairs.parquet',columns=KEYS+['kind','region','noise','oo','P','positive','G','g_bin','p_bin','m_bin','pair','ml','ml_period','oo_period'],filters=[('kind','<',2)])
    z=truth.merge(tbl,on=KEYS,validate='1:1').sort_values(KEYS,ignore_index=True)
    assert len(z)==200000 and (z.ml==z.f_ml4).all()
    assert set(z.region)==set(plan['train_regions']+plan['cal_regions'])
    return z
def columns(df):
    features=[c for c in df if c.startswith(('f_','o_'))]
    assert set(features).isdisjoint(['P','period','ecc','region','trial','positive','noise','hash','kind','oo','source_id','first_pass','rule_A','scan_z','snr','a0','m2_mj'])
    return features
def mine(t,cols):
    """Three-fold region-cross-fitted preliminary detector, never mining on calibration or test."""
    folds={u:j%3 for j,u in enumerate(plan['train_regions'])}
    f=t.region.map(folds).to_numpy()
    assert np.isfinite(f).all()
    y=t.positive.to_numpy(bool)
    prob=np.zeros(len(t));hard=np.zeros(len(t),bool)
    for k in range(3):
        m=classifier(80,SEED+1+k)
        tr=f!=k; va=~tr
        m.fit(t.loc[tr,cols],y[tr])
        prob[va]=m.predict_proba(t.loc[va,cols])[:,1]
        mask=np.flatnonzero(va & ~y)
        idx=mask[np.argsort(-prob[mask],kind='stable')[:int(np.ceil(.02*len(mask)))]]
        hard[idx]=True
    mlhard=(t.ml.to_numpy()>.9995)&~y
    result=t.loc[~y,KEYS+['region','noise']].copy()
    result['mine_fold']=f[~y]
    result['oof_score']=prob[~y]
    result['oof_hard']=hard[~y];result['ml4_hard']=mlhard[~y]
    result['hard']=hard[~y]|mlhard[~y]
    result.to_parquet(H/'training_negatives.parquet',index=False,compression='zstd')
    print('hard negatives',result.groupby('noise').hard.sum().to_dict(),flush=True)
    return np.where(hard|mlhard,3.,1.)
def learn(t,cols,w,suffix,full=True,reference=None):
    """Detector + probability that at least one predicted orbit has the right period.
    For choosing the final period, fit a distinct reliability head per candidate."""
    y=t.positive.to_numpy(bool); truth=t.P.to_numpy(float)
    peaks=PEAK if full else PEAK[:2]
    p=t[peaks].to_numpy(float)
    good=(np.abs(p/truth[:,None]-1)<.05)&y[:,None]
    x=t[cols]
    obj={'features':cols,'peaks':peaks}
    print('training',suffix,len(x),x.shape[1],good.sum(axis=0),flush=True)
    for key,target in [('presence',y),('reliable',good.any(axis=1))]:
        model=classifier()
        model.fit(x,target,sample_weight=w)
        obj[key]=model
    if reference is not None:
        obj['rank']=reference['rank']
    else:
        rank=[]
        for j in range(len(peaks)):
            rows=y & (p[:,j]>0) & np.isfinite(p[:,j])
            # Fit conditional period correctness only on systems containing injected companions.
            m=classifier(110,SEED+10+j)
            m.fit(x.loc[rows],good[rows,j])
            rank.append(m)
        obj['rank']=rank
    return obj
def score(x,obj,tag):
    """No labels or IDs, only observed quantities from explicitly listed features."""
    z=x[obj['features']]
    p=x[obj['peaks']].to_numpy(float)
    det=obj['presence'].decision_function(z)
    cre=obj['reliable'].decision_function(z)
    # Fixed design choice, prior to external testing. A ranking statistic, not a posterior.
    score=.65*det+.35*cre
    rank=np.column_stack([m.predict_proba(z)[:,1] for m in obj['rank']])
    rank[~np.isfinite(p)|(p<=0)]=-1
    chosen=rank.argmax(axis=1)
    assert np.isfinite(score).all()
    res={tag:score,tag+'_period':p[np.arange(len(z)),chosen],tag+'_peak':chosen.astype('int8')}
    if tag=='hy':
        res.update(logit_detection=det,logit_credible=cre,r_raw=rank[:,0],r_clean=rank[:,1],r_oo=rank[:,2])
    return res
def predict(x,models):
    # Pure feature table, no trial keys, masks or labels required.
    d={'ml':x.f_ml4.to_numpy(),'ml_period':x.f_mp.to_numpy()}
    for tag,obj in models.items():
        if tag=='plain':
            z=x[obj['features']]
            d['plain']=.65*obj['presence'].decision_function(z)+.35*obj['reliable'].decision_function(z)
            d['plain_period']=d['hy_period']
        else:d.update(score(x,obj,tag))
    return pd.DataFrame(d)
def calibrate(c,models):
    y=c.positive.to_numpy(bool)
    budget=int(c.oo[~y].sum())
    result=predict(c[columns(c)],models)
    cuts={}
    for k in SCORE:
        neg=result[k].to_numpy()[~y]
        cut=float(np.sort(neg)[-budget-1])
        assert int((neg>cut).sum())==budget
        cuts[k]=cut
    table=pd.concat([c[KEYS+['positive','region','noise','oo','oo_period','P']].reset_index(drop=True),result],axis=1)
    table.to_parquet(H/'calibration.parquet',index=False,compression='zstd')
    return cuts,budget
def main():
    start=time.monotonic()
    z=data()
    t=z[z.region.isin(plan['train_regions'])].reset_index(drop=True)
    c=z[z.region.isin(plan['cal_regions'])].reset_index(drop=True)
    assert len(t)==135724 and len(c)==64276 and not set(t.source_id)&set(c.source_id)
    cols=columns(t);small=[u for u in cols if u.startswith('f_')]
    w=mine(t,cols)
    models={'hy':learn(t,cols,w,'hy')}
    models['local']=learn(t,small,w,'local',False)
    models['plain']=learn(t,cols,np.ones(len(t)),'plain',True,models['hy'])
    cuts,k=calibrate(c,models)
    joblib.dump(models,H/'frozen.joblib',compress=3)
    trained=dict(training_stars=t.source_id.nunique(),training_rows=len(t),training_neg=int((~t.positive).sum()),
        hard_negatives=int((w>1).sum()),cal_stars=c.source_id.nunique(),cal_negatives=int((~c.positive).sum()),
        cal_fp=k,cuts=cuts,features=cols,sklearn=sklearn.__version__,seed=SEED,
        sha256={f:filehash(H/f) for f in ['frozen.joblib','design.json','features.py','orbits.py','orbits.cpp','model.py',
                  'development_features.parquet','training_negatives.parquet','calibration.parquet','../mixed/mixed.joblib','../epoch/run.py','../openorbit/run.py']})
    (H/'lock.json').write_text(json.dumps(trained,indent=2))
    print('locked',k,cuts,'elapsed',round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':main()
