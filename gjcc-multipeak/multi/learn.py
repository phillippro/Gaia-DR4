"""Scoring and training. Development regions only when fitting. Test truth never enters this module."""
from peaks import M,V,E,R,fields,labels,gate,version4,partition,plan,KEYS,filehash,checklock,json,np,pd,joblib
from sklearn.ensemble import HistGradientBoostingClassifier as HGB
from pathlib import Path
import time
seed=271229
oldcols=['f_a_period','f_b_period','o_oo_period']
branches=['old_raw','old_clean','openorbit']+labels
def arr(x):return x.to_numpy(float)
def logratio(x,y):return np.abs(np.log(x/y))
def load(which):
    path=M/(which+'_orbit.npz')
    meta=json.loads((M/(which+'_receipt.json')).read_text())
    _,_,native,feat=partition(which)
    assert filehash(path)==meta['orbit'] and meta['keys']==labels and meta['fields']==fields
    assert filehash(feat)==meta['features'] and filehash(native)==meta['native']
    x=pd.read_parquet(feat)
    assert set(x)==set(checklock()['features']+KEYS)
    with np.load(path) as data:
        idx=data['idx'];z=data['z'];pp=data['period']
    assert idx.size==meta['routed'] and z.shape==(len(idx),len(labels),len(fields)) and np.isfinite(z).all()
    return x,idx,z,pp
def extra(x,idx,z,pp):
    # The six best-fit statistics are profiled separately in the two astrometric baselines.
    out={'multi_gate':np.isin(np.arange(len(x)),idx).astype('int8')}
    flat=z[:,:,fields.index('rchi')]
    ch=z[:,:,fields.index('clean')]
    w=np.arange(len(idx))
    for k,pre in enumerate(['f_a_','f_b_']):
        ar=np.where(ch==k,flat,np.inf)
        best=ar.argmin(1)
        def put(name,val):
            u=np.full(len(x),np.nan,np.float32);u[idx]=val
            out['m'+str(k)+'_'+name]=u
        for j,f in enumerate(fields):
            if f not in ['seed','clean']:put(f,z[w,best,j])
        r=flat[w,best]
        put('better',arr(x[pre+'rchi'])[idx]-r)
        put('new_P',logratio(pp[w,best],arr(x[pre+'period'])[idx]))
        put('vs_oo',logratio(pp[w,best],arr(x.o_oo_period)[idx]))
        put('cvmax',np.where(ch==k,z[:,:,fields.index('cvgain')],-np.inf).max(1))
        put('sig_ratio',np.maximum(arr(x[pre+'rchi'])[idx],1)/np.maximum(r,1))
    return pd.concat([x[checklock()['features']].reset_index(drop=True),pd.DataFrame(out)],axis=1).replace([np.inf,-np.inf],np.nan)
def rankmatrix(x,z,pp):
    """One row per viable candidate. No labels, identifiers or previous final decisions."""
    def v(k):return arr(x[k])[:,None]
    def old(k):return np.column_stack([arr(x['f_a_'+k]),arr(x['f_b_'+k])])
    def expand(k,q=None,u=None):
        if q is None:q=old(k)
        if u is None:u=np.full((len(x),1),np.nan)
        return np.column_stack((q,u,z[:,:,fields.index(k)]))
    p=np.column_stack([x[oldcols].to_numpy(float),pp])
    n=v('f_n');span=v('f_span')
    sig=expand('sigp',u=v('o_rel_sig'));e=expand('ecc',u=v('o_eccentricity'))
    chi=expand('rchi',u=v('o_reduced_chi2_orbit'))
    ch=expand('clean',q=np.tile([0,1],(len(x),1)))
    origin=expand('seed',q=x[['f_x_period','f_x_clean_period']].to_numpy(),u=v('o_oo_period'))
    l=np.log(p)
    val=dict(P=p,seed=origin,code=np.arange(p.shape[1])[None,:],dseed=logratio(p,origin),
             channel=ch,cycles=span/p,e=e,rchi=chi,sigp=sig,annual=logratio(p,365.25),
             phasegap=expand('phasegap'),boundary=expand('boundary'),cond=expand('cond'),
             cv=expand('cvgain'),snr=expand('snr'),vmax=expand('vmax'),robust=expand('robust'),
             outlier=expand('outlier'),gap=expand('gap'),gain=expand('gain'))
    for tag,ref in [('a',p[:,0:1]),('b',p[:,1:2]),('oo',p[:,2:3]),('ml',v('f_mp'))]:
        val['d_'+tag]=logratio(p,ref)
    val.update(n=n,G=v('f_G'),span=span,chi5=v('f_x_chi5nu'),ang=v('f_x_scan_fraction'),
               rawquality=v('f_x_peak_fraction'),slope=v('f_x_accel_gain'),ml4=v('f_ml4'),
               best_a=v('f_a_rchi'),best_b=v('f_b_rchi'),oosig=v('o_rel_sig'),
               ooa=v('o_a0_over_error'),oochi=v('o_reduced_chi2_orbit'),ooe=v('o_eccentricity'))
    for j in (0,1):
        best=np.where(ch==j,chi,np.inf).argmin(axis=1)
        target=p[np.arange(len(x)),best][:,None]
        r=chi[np.arange(len(x)),best][:,None]
        val['mindiff'+str(j)]=logratio(p,target)
        val['relative'+str(j)]=(chi-r)/np.maximum(.1,r)
        val['rmin'+str(j)]=r
    val['dc']=np.where(ch==1,val['relative1'],val['relative0'])
    for tol in [.01,.05,.15]:
        val['support'+str(tol)]=sum(np.abs(l-l[:,i:i+1])<np.log1p(tol) for i in range(l.shape[1]))
    feats=np.empty((len(x),p.shape[1],len(val)),dtype='float32')
    for j,a in enumerate(val.values()):feats[:,:,j]=a
    feats[~np.isfinite(feats)]=np.nan
    return feats,p,list(val)
def fit_rank(x,idx,z,pp,pos,mask,truth):
    ii=np.flatnonzero(pos[idx]&mask[idx])
    xx=x.iloc[idx[ii]]
    f,p,names=rankmatrix(xx,z[ii],pp[ii])
    ok=np.isfinite(p)&(p>0)
    y=np.abs(p/truth[idx[ii],None]-1)<.05
    # Duplicate converged peaks should not dominate learning. Partial inverse multiplicity weighting.
    multiple=f[:,:,names.index('support0.01')]
    weights=1/np.sqrt(np.maximum(multiple,1))
    m=HGB(max_iter=155,max_leaf_nodes=21,min_samples_leaf=80,learning_rate=.09,l2_regularization=3,early_stopping=False,random_state=seed)
    m.fit(f[ok],y[ok],sample_weight=weights[ok])
    print('learned rank',len(xx),ok.sum(),len(names),flush=True)
    return m,names
def ranking(x,idx,z,pp,m,names):
    out=[]
    for j in range(0,len(idx),4500):
        sl=slice(j,j+4500)
        f,p,order=rankmatrix(x.iloc[idx[sl]],z[sl],pp[sl])
        assert order==names
        good=np.isfinite(p)&(p>0)
        r=np.full(p.shape,-1.)
        r[good]=m.predict_proba(f[good])[:,1]
        out.append(r)
    return np.concatenate(out) if out else np.zeros((0,len(branches)))
def train():
    start=time.monotonic()
    x,idx,z,pp=load('development')
    t=pd.read_parquet(R/'science/field_pairs.parquet',columns=KEYS+['P','region','positive','oo'],filters=[('kind','<',2)]).sort_values(KEYS,ignore_index=True)
    assert t[KEYS].equals(x[KEYS])
    train=t.region.isin(plan['train_regions']).to_numpy()
    cal=t.region.isin(plan['cal_regions']).to_numpy()
    assert (train!=cal).all() and train.sum()==135724 and cal.sum()==64276
    truth=arr(t.P);pos=t.positive.to_numpy(bool)
    negatives=pd.read_parquet(V/'training_negatives.parquet')
    hard=x[KEYS].merge(negatives[KEYS+['hard']],on=KEYS,how='left',validate='one_to_one').hard.eq(True).to_numpy()
    assert not hard[~train].any() and hard.sum()==1597
    weights=np.where(hard[train],3.,1.)
    o=x[oldcols].to_numpy()
    valid=(np.abs(o/truth[:,None]-1)<.05).any(1)
    valid[idx]|=(np.abs(pp/truth[idx,None]-1)<.05).any(1)
    print('training',train.sum(),train[idx].sum(),valid[train].sum(),flush=True)
    r,names=fit_rank(x,idx,z,pp,pos,train,truth)
    mat=extra(x,idx,z,pp)
    models={'rank':r,'columns':names,'detcols':mat.columns.tolist()}
    for j,(name,y) in enumerate([('presence',pos),('credible',valid)]):
        m=HGB(max_iter=160,max_leaf_nodes=15,min_samples_leaf=50,learning_rate=.085,l2_regularization=1.5,early_stopping=False,random_state=seed+1+j)
        m.fit(mat.loc[train],y[train],sample_weight=weights)
        models[name]=m
        print('learned',name,round(time.monotonic()-start,2),flush=True)
    joblib.dump(models,M/'frozen.joblib',compress=3)
    del mat
    # Score a calibration sample that was never used to fit models.
    selected=cal[idx];xcal=x.loc[cal].reset_index(drop=True)
    pred,_,_=apply(models,xcal,np.cumsum(cal)[idx[selected]]-1,z[selected],pp[selected])
    neg=~pos[cal]
    budget=int(t.oo.to_numpy()[cal][neg].sum())
    cut=float(np.sort(pred.v5.to_numpy()[neg])[-budget-1])
    assert (pred.v5.to_numpy()[neg]>cut).sum()==budget==5
    pred['v5_deploy']=pred.v5>cut
    tab=pd.concat([t.loc[cal].reset_index(drop=True),pred],axis=1)
    tab.to_parquet(M/'calibration.parquet',index=False,compression='zstd')
    for tag in ('v4','v5'):
        a=tab[tag+'_deploy'];good=(tab[tag+'_period']/tab.P-1).abs()<.05
        print(tag, 'cal', (a&~tab.positive).sum(),(a&tab.positive).sum(),(a&good).sum())
    receipt=json.loads((M/'development_receipt.json').read_text())
    lock=dict(cut=cut,cal_fp=budget,cal_negative=int(neg.sum()),train_rows=int(train.sum()),seed=seed,development=receipt,
      sha={s:filehash(M/s) for s in ['frozen.joblib','design.json','learn.py','peaks.py','refine.py','refine.cpp','calibration.parquet','../hybrid/lock.json','../science/inject.py','../science/run_field.py','external_trials.py','evaluation5.py','cases4590.csv']})
    (M/'lock.json').write_text(json.dumps(lock,indent=2))
    print('Frozen',cut,'time',time.monotonic()-start,flush=True)
def check():
    checklock()
    lock=json.loads((M/'lock.json').read_text())
    for f,h in lock['sha'].items():assert filehash(M/f)==h,'Changed file '+f
    return lock
def apply(models,x,idx,z,pp):
    y=version4(x)
    assert np.array_equal(idx,np.flatnonzero(gate(x,y)))
    mat=extra(x,idx,z,pp)
    assert mat.columns.tolist()==models['detcols']
    fresh=.65*models['presence'].decision_function(mat)+.35*models['credible'].decision_function(mat)
    vote=ranking(x,idx,z,pp,models['rank'],models['columns'])
    val=y[['hy','hy_period','hy_deploy']].rename(columns={'hy':'v4','hy_period':'v4_period','hy_deploy':'v4_deploy'}).copy()
    val['v4_peak']=y.hy_peak
    val['v4_rel']=y[['r_raw','r_clean','r_oo']].max(axis=1)
    # Pre-registered model average. Preserve all base candidates. No catalogue inclusion flag.
    val['v5']=.5*val.v4+.5*fresh
    val['v5_peak']=val.v4_peak.astype('int16')
    val['v5_period']=val.v4_period.to_numpy()
    val['v5_rel']=val.v4_rel.to_numpy()
    val['multi']=False
    val.loc[idx,'multi']=True
    best=vote.argmax(1)
    val.loc[idx,'v5_peak']=best
    val.loc[idx,'v5_period']=np.column_stack((x.iloc[idx][oldcols].to_numpy(),pp))[np.arange(len(idx)),best]
    val.loc[idx,'v5_rel']=vote.max(1)
    assert np.isfinite(val.v5_period).all()
    return val,vote,fresh
if __name__=='__main__':train()
