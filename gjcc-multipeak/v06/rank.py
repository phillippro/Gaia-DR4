"""GJCC 0.6: use the same 15 solutions, learn scores at the sequence level separately."""
from common import *
from sklearn.ensemble import HistGradientBoostingClassifier as HGB, HistGradientBoostingRegressor as HGR
from sklearn.isotonic import IsotonicRegression
import warnings
SEED=281230
def matrix(x,z,pp,aux):
    """No injection inputs. Within-baseline diagnostics, co-convergence, signed edge distance and arc extrapolation."""
    old,p,names=v5.rankmatrix(x,z,pp)
    val={n:old[:,:,j] for j,n in enumerate(names)}
    n,m=p.shape;span=x.f_span.to_numpy(float)[:,None];N=x.f_n.to_numpy(float)[:,None]
    log=np.log(p)
    chi=val['rchi'];ch=val['channel'];sig=val['sigp']
    new={}
    f=span/p;f0=span/val['seed']
    left=np.maximum.reduce([f0-.5,.5*f0,np.broadcast_to(span/6500,p.shape)])
    right=np.minimum.reduce([f0+.5,1.65*f0,np.broadcast_to(span/7,p.shape)])
    new['lower']=f-left;new['upper']=right-f;new['fmove']=f-f0
    edge=(np.minimum(np.abs(f-left),np.abs(f-right))<1e-4)&(np.arange(m)[None,:]>=3)
    new['freqedge']=edge;new['high_e_edge']=val['e']>=.96999
    new['to_annual']=np.abs(f-span/365.25)
    new['lower_span']=np.log(p/10);new['upper_span']=np.log(4000/p)
    new['quarter']=np.minimum(f,1.)/(1+np.abs(sig))
    new['cv_rob']=val['robust']/np.maximum(val['gain'],.01)
    new['cv_fit']=val['cv']-1+chi/np.maximum(.01,val['chi5'])
    # Each local channel has its own linear baseline. Do not compare raw chi-square across them.
    dd=log[:,:,None]-log[:,None,:];ad=np.abs(dd)
    inv=1/np.maximum(1,(ad<np.log(1.01)).sum(2))
    for b in (0,1):
        keep=(ch==b)&np.isfinite(chi)
        kk=np.where(keep,chi,np.inf);ix=np.argmin(kk,axis=1)
        best=kk[np.arange(n),ix][:,None]
        dchi=np.where(keep,(chi-best)*(N-12-4*b)/np.maximum(1,best),np.inf)
        good=keep&~edge&(val['e']<.96999)
        key='ch'+str(b)
        s=log[np.arange(n),ix][:,None]
        new[key+'signed']=log-s
        new[key+'min']=np.min(np.where(keep[:,None,:]&(ad<np.log(1.05)),dchi[:,None,:],1e6),axis=2)
        new[key+'closest']=np.min(np.where(keep[:,None,:]&np.isfinite(ad),ad,50),axis=2)
        new[key+'free']=np.min(np.where(good[:,None,:]&np.isfinite(ad),ad,50),axis=2)
        new[key+'evidence']=np.sum(np.nan_to_num(np.exp(-.5*dchi[:,None,:]-.5*(ad/.05)**2))*inv[:,None,:],axis=2)
        new[key+'dc']=np.where(keep,dchi,np.nan)
        new[key+'strength']=np.sum((dchi<4)*inv,axis=1)[:,None]
    for j,name in enumerate(('raw','clean','oo')):
        new['signed_'+name]=log-log[:,j:j+1]
    for width in (.05,.12):
        W=np.nan_to_num(np.exp(-.5*(dd/width)**2))*inv[:,None,:]
        new['votes'+str(width)]=W.sum(2)
        new['freevotes'+str(width)]=(W*((~edge)&(val['boundary']!=1))[:,None,:]).sum(2)
        new['pull'+str(width)]=(W*np.nan_to_num(dd)).sum(2)
    new['close_precise']=((ad<.05)&(sig[:,None,:]<.05)).sum(2)
    new['asym']=np.nan_to_num((dd>0)&(dd<.2)).sum(2)-np.nan_to_num((dd<0)&(dd>-.2)).sum(2)
    new['gap_freq']=np.min(np.where((ad>.02)&np.isfinite(dd),abs(f[:,:,None]-f[:,None,:]),1e4),axis=2)
    for b in (0,1):
        for degree in [4,5]:
            k='j%d_%d'%(b,degree)
            new[k+'proj']=log-np.log(np.maximum(aux[k+'period'].to_numpy()[:,None],.1))
            new[k+'opp']=aux[k+'opp'].to_numpy()[:,None]
            new[k+'tratio']=chi/np.maximum(.05,aux[k+'chi'].to_numpy()[:,None])
        for code in ('3press','5press','3gain','5gain','2gain','4partial','5partial'):
            k='j%d_'%b+code
            new[k]=aux[k].to_numpy()[:,None]
    out=np.empty((n,m,len(new)+len(names)),np.float32)
    out[:,:,:len(names)]=old
    for j,a in enumerate(new.values(),len(names)):out[:,:,j]=a
    out[~np.isfinite(out)]=np.nan
    return out,p,names+list(new)
def classifier(key,it=170):
    return HGB(max_iter=it,learning_rate=.073,max_leaf_nodes=21,min_samples_leaf=65,l2_regularization=3,early_stopping=False,random_state=SEED+key)
def fit_rank(x,idx,z,pp,aug,t,train):
    sel=np.flatnonzero(train[idx]&t.positive.to_numpy()[idx])
    rows=[];periods=[]
    for i in range(0,len(sel),2000):
        pick=sel[i:i+2000];ii=idx[pick]
        a,b,names=matrix(x.iloc[ii],z[pick],pp[pick],aug.iloc[ii])
        rows.append(a);periods.append(b)
    f=np.concatenate(rows);del rows
    p=np.concatenate(periods);good=np.isfinite(p)&(p>0)
    r=p/t.P.to_numpy()[idx[sel],None]
    ok=np.abs(r-1)<.05
    near=np.maximum(1,f[:,:,names.index('support0.01')])
    w=good/near;w/=w.sum(1)[:,None]
    # The first model predicts an actual 5% window hit. The second uses a smooth local target.
    # Equal total mass per series suppresses dense repetitions of a single optimum.
    a=classifier(0,178)
    f=f[good];sw=w[good];sw/=sw.mean()
    a.fit(f,ok[good],sample_weight=sw)
    b=HGR(max_iter=160,max_leaf_nodes=20,min_samples_leaf=65,learning_rate=.08,l2_regularization=2,
          early_stopping=False,random_state=SEED+1)
    b.fit(f,np.exp(-.5*(np.log(r[good])/.068)**2),sample_weight=sw)
    print('Candidate rankers trained',f.shape,'from',len(sel),'series',flush=True)
    return dict(names=names,rank=a,smooth=b)
def detmat(x,idx,z,pp,aug):
    a=v5.extra(x,idx,z,pp)
    return pd.concat([a.reset_index(drop=True),aug.reset_index(drop=True)],axis=1)
def rank(m,x,idx,z,pp,aug,old,votes):
    votes=votes.copy()
    for i in range(0,len(idx),1600):
        sl=slice(i,i+1600);ii=idx[sl]
        f,p,names=matrix(x.iloc[ii],z[sl],pp[sl],aug.iloc[ii])
        assert names==m['names']
        ok=np.isfinite(p)&(p>0)
        assert np.array_equal(p,old[ii],equal_nan=True)
        a=m['rank'].predict_proba(f[ok])[:,1]
        b=np.clip(m['smooth'].predict(f[ok]),0,1)
        v=votes[ii].copy()
        v[ok]=.22*v[ok]+.55*a+.23*b
        votes[ii]=v
    return votes
def apply(m,x,idx,z,pp,aug,full=False):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FutureWarning)
        p,old,votes=base.make_scores(x,idx,z,pp)
    now=rank(m,x,idx,z,pp,aug,old,votes)
    pick=now.argmax(1)
    j=np.arange(len(p))
    p['v6_peak']=pick.astype('int8')
    p['v6_period']=old[j,pick]
    p['v6_raw']=now.max(1)
    same=(np.abs(old/p.v6_period.to_numpy()[:,None]-1)<.05)
    rival=np.where(~same,now,-1).max(1)
    p['margin']=p.v6_raw-np.maximum(rival,0)
    a=detmat(x,idx,z,pp,aug)
    assert list(a)==m['detcols']
    fresh=.78*m['presence'].decision_function(a)+.22*m['covered'].decision_function(a)
    p['v6']=.4*p.v5+.6*fresh
    assert np.isfinite(p.v6).all() and np.isfinite(p.v6_period).all()
    if 'cut' in m:
        p['v6_deploy']=p.v6>m['cut']
        p['reliability']=m['calibrator'].predict(p.v6_raw.to_numpy())
        p['grade']=np.select([~p.v6_deploy,p.reliability.ge(.95),p.reliability.ge(.70)],['N','A','B'],default='C')
    if full:return p,old,votes,now
    return p
def train():
    start=time.monotonic()
    v5.check()
    x,idx,z,pp,aug,t=archive('development')
    tr=t.region.isin(v5.plan['train_regions']).to_numpy()
    ca=t.region.isin(v5.plan['cal_regions']).to_numpy()
    assert (tr!=ca).all() and tr.sum()==135724 and ca.sum()==64276
    m=fit_rank(x,idx,z,pp,aug,t,tr)
    a=detmat(x,idx,z,pp,aug);m['detcols']=list(a)
    prior=pd.read_parquet(R/'hybrid/training_negatives.parquet')
    hard=x[KEYS].merge(prior[KEYS+['hard']],on=KEYS,how='left',validate='1:1').hard.eq(True).to_numpy()
    assert hard.sum()==1597 and not hard[ca].any()
    true=t.P.to_numpy()
    hit=(abs(x[v5.oldcols].to_numpy()/true[:,None]-1)<.05).any(1)
    hit[idx]|=(abs(pp/true[idx,None]-1)<.05).any(1)
    pos=t.positive.to_numpy()
    for i,(key,y) in enumerate([('presence',pos),('covered',hit)]):
        model=classifier(i+2,180)
        model.fit(a.loc[tr],y[tr],sample_weight=np.where(hard[tr],3.,1.))
        m[key]=model
        print('Detected',key,'training',len(a[tr]),a.shape[1],time.monotonic()-start,flush=True)
    del a
    use=ca[idx]
    pred=apply(m,x.loc[ca].reset_index(drop=True),np.cumsum(ca)[idx[use]]-1,z[use],pp[use],aug.loc[ca].reset_index(drop=True))
    budget=int(t.oo.to_numpy()[ca&~pos].sum());assert budget==5
    cut=float(np.sort(pred.v6.to_numpy()[~pos[ca]])[-budget-1])
    keep=pred.v6.to_numpy()>cut
    right=np.abs(pred.v6_period.to_numpy()/true[ca]-1)<.05
    assert (keep&~pos[ca]).sum()==budget
    # Conditional on acceptance, including control false positives as failures.
    iso=IsotonicRegression(y_min=0,y_max=1,out_of_bounds='clip')
    iso.fit(pred.v6_raw.to_numpy()[keep],right[keep].astype(float))
    m.update(cut=cut,calibrator=iso)
    pred['v6_deploy']=keep;pred['reliability']=iso.predict(pred.v6_raw)
    pd.concat([t.loc[ca].reset_index(drop=True),pred],axis=1).to_parquet(D/'calibration.parquet',compression='zstd',index=False)
    joblib.dump(m,D/'frozen.joblib',compress=3)
    for tag in ['v5','v6']:
        yes=pred[tag+'_deploy'].to_numpy()
        print(tag,'calibration',budget,int((yes&pos[ca]).sum()),int((yes&(np.abs(pred[tag+'_period'].to_numpy()/true[ca]-1)<.05)).sum()),flush=True)
    files=['frozen.joblib','calibration.parquet','protocol.json','rank.py','arc.py','common.py','native6.py','../multi/lock.json','../multi/bench.py','../multi/learn.py','../multi/peaks.py','../multi/refine.cpp','../science/inject.py','../science/run_field.py','../openorbit/run.py']
    receipt=dict(sha256={k:filehash(D/k) for k in files},cut=cut,ncal=int(ca.sum()),calibration_fp=budget,seed=SEED)
    (D/'lock.json').write_text(json.dumps(receipt,indent=2))
    print('Frozen',cut,time.monotonic()-start,flush=True)
def load():
    v5.check();receipt=json.loads((D/'lock.json').read_text())
    for k,h in receipt['sha256'].items():assert filehash(D/k)==h,k
    m=joblib.load(D/'frozen.joblib');assert m['cut']==receipt['cut']
    return m
if __name__=='__main__':train()
