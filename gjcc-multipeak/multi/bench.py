"""Fully score inputs and commit the prediction hash before any joins to test labels."""
from learn import M,V,E,R,KEYS,branches,oldcols,apply,check,load,filehash,joblib,np,pd,json,partition
import argparse
from evaluation5 import evaluate
Pcols=['p_'+k for k in branches]
Scols=['r_'+k for k in branches]
def paths(which):
    folder=M/'former' if which=='historic' else M
    folder.mkdir(exist_ok=True)
    return folder,folder/'results'
def make_scores(x,idx,z,pp):
    lock=check()
    models=joblib.load(M/'frozen.joblib')
    pred,vote,stage=apply(models,x,idx,z,pp)
    pred['v5_deploy']=pred.v5.gt(lock['cut'])
    pred['second_model']=stage
    pred['primary_origin']=np.asarray(branches)[pred.v5_peak.to_numpy(int)]
    candidates=np.full((len(x),len(branches)),np.nan)
    candidates[:,:3]=x[oldcols].to_numpy()
    candidates[idx,3:]=pp
    scores=np.full(candidates.shape,-1.)
    scores[idx]=vote
    # Unrouted sequences carry their selected baseline vote for reporting only.
    j=np.flatnonzero(~pred.multi.to_numpy())
    scores[j,pred.v4_peak.to_numpy(int)[j]]=pred.v4_rel.to_numpy()[j]
    assert np.array_equal(scores.argmax(1),pred.v5_peak.to_numpy())
    assert np.array_equal(candidates[np.arange(len(x)),scores.argmax(1)],pred.v5_period.to_numpy())
    return pred,candidates,scores
def predict(which):
    folder,out=paths(which)
    x,idx,z,pp=load(which)
    pred,cands,votes=make_scores(x,idx,z,pp)
    pr=pd.concat([x[KEYS],pred],axis=1)
    assert len(pr)==len(x) and not pr.duplicated(KEYS).any()
    pr.to_parquet(folder/'predictions.parquet',index=False,compression='zstd')
    cand=pd.concat([x[KEYS],pd.DataFrame(cands,columns=Pcols),pd.DataFrame(votes,columns=Scols)],axis=1)
    cand.to_parquet(folder/'candidates.parquet',index=False,compression='zstd')
    receipt=dict(n=len(x),n_multi=len(idx),pred=filehash(folder/'predictions.parquet'),
        candidates=filehash(folder/'candidates.parquet'),model=filehash(M/'lock.json'),
        receipt=filehash(M/(which+'_receipt.json')))
    (folder/'predicted.json').write_text(json.dumps(receipt,indent=2))
    print('Scores committed before outcome join',which,receipt,flush=True)
def assembled(which):
    check()
    folder,out=paths(which)
    lock=json.loads((folder/'predicted.json').read_text())
    assert lock['model']==filehash(M/'lock.json') and lock['pred']==filehash(folder/'predictions.parquet')
    assert lock['candidates']==filehash(folder/'candidates.parquet')
    assert lock['receipt']==filehash(M/(which+'_receipt.json'))
    src=partition(which)[2]
    assert filehash(src)==json.loads((M/(which+'_receipt.json')).read_text())['native']
    t=pd.read_parquet(src).sort_values(KEYS,ignore_index=True)
    pred=pd.read_parquet(folder/'predictions.parquet')
    assert t[KEYS].equals(pred[KEYS]) and len(t)==lock['n']
    t=t.merge(pred,on=KEYS,validate='one_to_one')
    assert (t.oo.eq(1)==t.reason.eq('passed')).all()
    assert t.positive.sum()*2==len(t) and len(t)==t['hash'].nunique()
    if which=='fresh':
        for past in [V/'external/native.parquet',R/'science/field_pairs.parquet']:
            z=pd.read_parquet(past,columns=['source_id','hash'])
            assert not (set(t['hash'])&set(z['hash'])) and not (set(t.source_id)&set(z.source_id))
    return t
def top_different(cand,votes,k=5):
    # Filter repeated solutions within 2% of a higher ranked peak, no matching to truth.
    order=np.argsort(-votes,axis=1,kind='stable')
    out=np.full((len(cand),k),np.nan)
    n=np.zeros(len(cand),int);base=np.arange(len(cand))
    for i in range(order.shape[1]):
        val=cand[base,order[:,i]]
        use=(n<k)&(votes[base,order[:,i]]>=0)&~(np.abs(val[:,None]/out-1)<.02).any(1)
        out[use,n[use]]=val[use]
        n+=use
    return out
def outcomes(which,t,dec):
    folder,out=paths(which)
    c=pd.read_parquet(folder/'candidates.parquet')
    assert t[KEYS].equals(c[KEYS]) and np.array_equal(t[KEYS].to_numpy(),dec[KEYS].to_numpy())
    z=t.merge(dec.drop(columns=['region','positive','pair','noise']),on=KEYS,validate='one_to_one')
    yy=z.positive.to_numpy()
    v=z[yy].copy().reset_index(drop=True)
    c=c[yy].reset_index(drop=True)
    p=c[Pcols].to_numpy();votes=c[Scols].to_numpy()
    rt=v.P.to_numpy()[:,None]
    good=np.abs(p/rt-1)<.05
    ranked=top_different(p,votes)
    assert np.array_equal(ranked[:,0],v.v5_period.to_numpy())
    for j in range(1,6):v['rank_'+str(j)]=ranked[:,j-1]
    v['top1']=np.abs(v.v5_period/v.P-1)<.05
    v['top3']=(np.abs(ranked[:,:3]/rt-1)<.05).any(1)
    v['top5']=(np.abs(ranked/rt-1)<.05).any(1)
    v['old_any']=good[:,:3].any(1)
    v['any_correct']=good.any(1)
    v['v5_matched']=v.matched_v5
    v['right_match']=v.matched_v5_correct
    v['right_deploy']=v.deploy_v5_correct
    v['right1_match']=v.matched_v5_correct1
    v['subset4590']=v.matched_v4&~v.old_any
    assert not (v.top1&~v.top3|v.top3&~v.top5|v.top5&~v.any_correct).any()
    q=v.subset4590.to_numpy()
    g=v[q].copy()
    if which=='historic':
        orig=pd.read_csv(M/'cases4590.csv',dtype={'source_id':'int64'})
        assert g[KEYS+['hash']].astype({'trial':'int64'}).reset_index(drop=True).equals(orig)
        assert len(g)==4590 and g.multi.all()
        d0=pd.read_parquet(V/'results/decisions.parquet').sort_values(KEYS,ignore_index=True)
        assert (z.matched_v4==d0.matched_hy).all()
        assert (z.matched_v4_correct==d0.matched_hy_correct).all()
    cols=KEYS+['hash','region','G','noise','P','p_bin','m_bin','e','snr','m2_mj','v4_period','v5_period','v5_rel','primary_origin',
        'any_correct','top1','top3','top5','v5_matched','v5_deploy','right_match','right_deploy','right1_match','rank_2','rank_3','rank_4','rank_5']
    pd.concat([g[cols],c.loc[q,Pcols+Scols]],axis=1).to_csv(folder/('retrospective_new.csv' if which=='fresh' else 'retrospective.csv'),index=False)
    if which=='historic':
        (folder/'retrospective.csv').replace(M/'retrospective.csv')
    def counts(x,subset,by):
        return dict(subset=subset,group=by,n=len(x),hosts=x.source_id.nunique(),**{k:int(x[k].sum()) for k in
          ['multi','old_any','any_correct','top1','top3','top5','matched_v4','matched_v4_correct','matched_v5','right_match','right1_match','v5_deploy','right_deploy']})
    rows=[]
    for label,u in [('all_positive',v),('lost3',g),('v5_selected',v[v.matched_v5]),('v4_selected',v[v.matched_v4])]:
        rows.append(counts(u,label,'all'))
        for key in ('noise','p_bin','m_bin','g_bin','region','primary_origin'):
            for k,h in u.groupby(key):rows.append(counts(h,label,key+'_'+str(k)))
        for k,h in u.groupby(np.searchsorted([.3,.6,.8],u.e,side='right')):rows.append(counts(h,label,'e_bin_'+str(k)))
    pd.DataFrame(rows).to_csv(out/'recovery_path.csv',index=False)
    # Origin families can overlap in coverage. Count unique hits and actual top-selected recoveries separately.
    hits=[]
    for name,(i,j) in {'refit':(3,5),'independent':(5,7),'half':(7,8),'double':(8,9),'annual':(9,11),'long':(11,15)}.items():
        any_=good[q,i:j].any(1)
        sole=any_&~good[q,:i].any(1)&~good[q,j:].any(1)
        sel=g.v5_peak.between(i,j-1)
        hits.append(dict(origin=name,hits=int(any_.sum()),sole=int(sole.sum()),chosen=int(sel.sum()),top1=int((sel&g.top1).sum()),recovered=int((sel&g.right_match).sum())))
    pd.DataFrame(hits).to_csv(out/'families.csv',index=False)
    # Report full migration, including correctly recovered v4 orbits lost to the upgrade.
    migration=[]
    for protocol in ['matched','deploy']:
        for metric in ['','_correct','_correct1']:
            for tag in ['v4','oo']:
                u=v[protocol+'_v5'+metric];b=v[protocol+'_'+tag+metric]
                migration.append(dict(protocol=protocol,metric=metric.lstrip('_') or 'detect',base=tag,
                    both=int((u&b).sum()),gain=int((u&~b).sum()),lost=int((~u&b).sum()),neither=int((~u&~b).sum())))
    pd.DataFrame(migration).to_csv(out/'migration.csv',index=False)
    z[z.status.eq('failed')].to_csv(out/'failures.csv',index=False)
    z[~z.positive&z[['matched_v5','matched_v4','matched_oo','deploy_v5','deploy_v4']].any(axis=1)].to_csv(out/'controls.csv',index=False)
    print('Three-candidate miss diagnostics',counts(g,'lost3','all'),flush=True)
def reveal(which):
    t=assembled(which)
    folder,out=paths(which)
    assert len(t)==(100000 if which=='historic' else 200000)
    result=evaluate(t,out)
    s=result['summary'];print(s[s.group=='all'].to_string(index=False),flush=True)
    outcomes(which,t,result['decisions'])
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('phase',choices=['historic','fresh'])
    ap.add_argument('action',choices=['predict','reveal','both'],default='both',nargs='?')
    args=ap.parse_args()
    if args.action!='reveal':predict(args.phase)
    if args.action!='predict':reveal(args.phase)
