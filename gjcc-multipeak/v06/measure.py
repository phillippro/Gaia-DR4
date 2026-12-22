"""Scoring only after all predictions are saved. Uses no candidate data in any training procedure."""
from pathlib import Path
import os,sys,json,hashlib,shutil
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from eval6 import evaluate,REQUIRED,Ranking,_key,METHODS
import numpy as np,pandas as pd
from sklearn.isotonic import IsotonicRegression
D=Path(__file__).resolve().parent;E=D/'external';OUT=D/'results';KEYS=['source_id','trial']
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def loadtable(left,right):
    lock=json.loads((D/'committed.json').read_text());native=json.loads((E/'native_check.json').read_text())
    assert lock['sha']==sha(D/'predictions.parquet') and native['native_sha256']==sha(E/'native.parquet')
    assert lock['model']==sha(D/'lock.json')
    a=pd.read_parquet(E/'native.parquet',columns=KEYS+left)
    # Scatter prediction batches into the sorted native order using both integer
    # keys. The per-host trial numbers are contiguous and start at zero.
    import pyarrow.parquet as pq
    assert len(a)==2000000
    sid=a.source_id.to_numpy();trial=a.trial.to_numpy()
    starts=np.r_[0,np.flatnonzero(sid[1:]!=sid[:-1])+1]
    hosts=sid[starts]
    assert len(hosts)==6221 and np.all(np.diff(hosts)>0)
    seen=np.zeros(len(a),bool);cols={}
    for batch in pq.ParquetFile(D/'predictions.parquet').iter_batches(batch_size=24000,columns=KEYS+right,use_threads=False):
        b=batch.to_pandas(use_threads=False)
        ix=starts[np.searchsorted(hosts,b.source_id.to_numpy())]+b.trial.to_numpy()
        assert not seen[ix].any() and len(np.unique(ix))==len(ix)
        assert np.array_equal(sid[ix],b.source_id) and np.array_equal(trial[ix],b.trial)
        seen[ix]=True
        for k in right:
            if k not in cols:cols[k]=np.empty(len(a),dtype=b[k].dtype)
            cols[k][ix]=b[k].to_numpy()
    assert seen.all()
    return pd.DataFrame({**{k:a[k].to_numpy() for k in a},**cols},copy=False)
def main():
    left=[k for k in REQUIRED if k not in KEYS and k[:2] not in ['v5','v6']]
    right=[k for k in REQUIRED if k[:2] in ['v5','v6']]
    t=loadtable(left,right)
    assert len(t)==2000000 and int(t.positive.sum())==1000000
    assert t.groupby(['positive','g_bin','p_bin','m_bin','noise']).size().eq(5000).all()
    OUT.mkdir(exist_ok=True)
    z=evaluate(t,OUT);s=z['summary']
    print(s[s.group=='all'].to_string(index=False),flush=True)
def detail():
    import pyarrow.parquet as pq
    cols=pq.read_schema(D/'predictions.parquet').names
    right=[k for k in cols if k not in KEYS and (k.startswith('p_') or k in ['v5','v6','v4','v5_period','v6_period','v5_rel','v6_raw','reliability','multi','v6_peak','margin'] or k[-3:-1]=='_p')]
    left='P positive noise region G oo_period oo status'.split()
    t=loadtable(left,right)
    z=pd.read_parquet(OUT/'decisions.parquet')
    for key in KEYS:assert np.array_equal(z[key],t[key])
    for c in z:
        if c.startswith(('matched_','deploy_')):t[c]=z[c].to_numpy()
    del z
    y=t.positive.to_numpy()
    true=t.P.to_numpy()
    assert (t.oo==t.matched_oo).all()
    a=t.matched_v5.to_numpy();b=t.matched_v6.to_numpy()
    hit={m:np.abs(t[m+'_period'].to_numpy()/true-1)<.05 for m in METHODS}
    pp=[k for k in cols if k.startswith('p_')]
    assert len(pp)==15 and pp[:3]==['p_old_raw','p_old_clean','p_openorbit']
    anyp=np.zeros(len(t),bool);old=anyp.copy()
    for j,c in enumerate(pp):
        anyp|=np.abs(t[c].to_numpy()/true-1)<.05
        if j==2:old=anyp.copy()
    assert not ((hit['v5']|hit['v6'])&~anyp).any()
    ranktop={}
    for m in ['v5','v6']:
        r=hit[m].copy()
        for j in range(2,6):
            r|=np.abs(t[m+'_p'+str(j)].to_numpy()/true-1)<.05
            if j in [3,5]:ranktop[m+'_top'+str(j)]=r.copy()
    yy=np.array([_key(s,i) for s,i in zip(t.source_id,t.trial)],dtype='S32')
    k=int((~y&t.matched_oo).sum())
    r=Ranking(t.v4.to_numpy(),y,yy);fail=y&(r.rank<r.cut(k)[0])&~old; del r
    path=[]
    for name,mask in [('all',y),('v5_selected',a&y),('v6_selected',b&y),('both',a&b&y),('three_missed',fail),('three_covered',fail&anyp)]:
        h=mask
        path.append(dict(subset=name,n=h.sum(),covered=(h&anyp).sum(),**{m+'_first':int((h&hit[m]).sum()) for m in ['v5','v6']},**{m+'_correct':int((h&t['matched_'+m+'_correct']).sum()) for m in ['v5','v6']},**{j:int((h&v).sum()) for j,v in ranktop.items()},win=(h&~hit['v5']&hit['v6']).sum(),lose=(h&hit['v5']&~hit['v6']).sum()))
    pd.DataFrame(path).to_csv(OUT/'rankpath.csv',index=False)
    t.loc[fail&anyp,KEYS+['region','noise','P','v5_period','v6_period','v5_rel','v6_raw','reliability','margin','v6_peak','matched_v5_correct','matched_v6_correct']].to_parquet(OUT/'covered.parquet',compression='zstd',index=False)
    rows=[]
    for method in ['v5','oo']:
        for tag in ['matched','deploy']:
            v=t[tag+'_v6'].to_numpy()&y;prior=t[tag+'_'+method].to_numpy()&y
            for name,mask in [('all',y),('both',v&prior),('new_only',v&~prior),('other_only',~v&prior)]:
                u=mask&v&hit['v6'];w=mask&prior&hit[method]
                rows.append(dict(protocol=tag,baseline=method,group=name,n=mask.sum(),gained=(u&~w).sum(),lost=(~u&w).sum(),retained=(u&w).sum(),net=int(u.sum())-int(w.sum())))
    pd.DataFrame(rows).to_csv(OUT/'changes.csv',index=False)
    rows=[];quality=[];rel=[]
    # Give 0.5 the same calibration opportunity on its own deploy-selected sample.
    ca=pd.read_parquet(D/'calibration.parquet')
    for m,key in [('v5','v5_rel'),('v6','v6_raw')]:
        use=ca[m+'_deploy'].to_numpy()
        model=IsotonicRegression(y_min=0,y_max=1,out_of_bounds='clip')
        ok=np.abs(ca[m+'_period'].to_numpy()/ca.P.to_numpy()-1)<.05
        model.fit(ca[key].to_numpy()[use],ok[use].astype(float))
        est=model.predict(t[key].to_numpy())
        if m=='v6':np.testing.assert_allclose(est,t.reliability.to_numpy(),atol=1e-12,rtol=1e-12)
        else:t['v5_iso']=est
    for m,key in [('v5','v5_rel'),('v5','v5_iso'),('v6','reliability'),('v6','v6_raw')]:
        use=t['deploy_'+m].to_numpy()
        good=hit[m][use];score=t[key].to_numpy()[use];assert np.isfinite(score).all()
        bins=np.minimum((score*10).astype(int),9)
        ece=0
        for val in range(10):
            w=bins==val
            if w.any():
                ece+=w.sum()*abs(score[w].mean()-good[w].mean())
                rel.append(dict(method=m,score=key,bin=val,n=w.sum(),average=score[w].mean(),rate=good[w].mean()))
        quality.append(dict(method=m,score=key,n=len(score),brier=((score-good)**2).mean(),ece=ece/len(score)))
        for label,w in [('all',use),('A',use&t[key].ge(.95).to_numpy()),('B',use&t[key].between(.70,.95,inclusive='left').to_numpy()),('C',use&t[key].lt(.7).to_numpy())]:
            rows.append(dict(method=m,score=key,grade=label,n=w.sum(),fp=(~y&w).sum(),tp=(y&w).sum(),correct=(w&hit[m]).sum(),correct1=(w&t['deploy_'+m+'_correct1']).sum(),purity=hit[m][w].mean(),recovery=(w&hit[m]).sum()/y.sum()))
    pd.DataFrame(rows).to_csv(OUT/'grades.csv',index=False)
    pd.DataFrame(quality).to_csv(OUT/'quality.csv',index=False)
    pd.DataFrame(rel).to_csv(OUT/'reliability.csv',index=False)
    common=(t.deploy_v6&t.deploy_v5).to_numpy();newscore=t.reliability.to_numpy()
    pd.DataFrame([dict(score=c,n=common.sum(),correct=hit[m][common].sum(),brier=((t[c].to_numpy()[common]-hit[m][common])**2).mean()) for c,m in [('v5_rel','v5'),('v5_iso','v5'),('v6_raw','v6'),('reliability','v6')]]).to_csv(OUT/'common.csv',index=False)
    f=t.loc[(~y)&(t.matched_v5|t.matched_v6|t.matched_oo|t.deploy_v5|t.deploy_v6),KEYS+['region','G','noise','matched_v5','matched_v6','matched_oo','deploy_v5','deploy_v6','v6','v5','reliability']]
    f[KEYS+['region','G','noise','matched_v5','matched_v6','matched_oo','deploy_v5','deploy_v6','v6','v5','reliability']].to_csv(OUT/'false.csv',index=False)
    failmask=t.status.eq('failed')
    problems=t.loc[failmask,KEYS+['region','positive','noise','oo','matched_v5','matched_v6']].copy()
    problems['hash']=pd.read_parquet(E/'native.parquet',columns=['hash'],filters=[('status','==','failed')])['hash'].to_numpy()
    problems.to_csv(OUT/'failures.csv',index=False)
    print('failure and ranking accounting',len(f),fail.sum(),(fail&anyp).sum())
    # Sensitivity to FP threshold. Only the native budget corresponds to OpenOrbit.
    ranking={m:Ranking(t[m].to_numpy(),y,yy) for m in ('v5','v6')}
    sensitivity=[]
    for budget in sorted(set([0,1,5,10,20,50,100,200,500,1000,k])):
        row=dict(fp=budget,native=budget==k)
        for m,c in ranking.items():
            keep=c.rank<c.cut(budget)[0]
            assert (~y&keep).sum()==budget
            row[m+'_tp']=int((keep&y).sum());row[m+'_correct']=int((keep&hit[m]).sum())
        sensitivity.append(row)
    pd.DataFrame(sensitivity).to_csv(OUT/'sensitivity.csv',index=False)
if __name__=='__main__':
    if len(sys.argv)==1:main()
    elif sys.argv[1]=='detail':detail()
    else:raise ValueError(sys.argv)
