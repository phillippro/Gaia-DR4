"""Replay 0.6 on archived skies without fitting, and perform an ID-preserving comparison."""
from rank import *
from eval6 import Ranking,_key
def replay(which):
    model=load()
    x,idx,z,pp,aug,t=archive(which)
    pred,period,score5,score6=apply(model,x,idx,z,pp,aug,full=True)
    folder=M/'former' if which=='historic' else M
    original=pd.read_parquet(folder/'predictions.parquet')
    assert original[KEYS].equals(t[KEYS])
    for col in ('v5_period','v5','v5_deploy','v5_rel'):
        np.testing.assert_allclose(original[col].to_numpy(),pred[col].to_numpy(),atol=1e-12,rtol=1e-12)
    old=pd.read_parquet(folder/'results/decisions.parquet')
    for k in KEYS:assert np.array_equal(t[k],old[k])
    pos=t.positive.to_numpy()
    budget=int(t.oo.to_numpy()[~pos].sum())
    hashes=np.array([_key(a,b) for a,b in zip(t.source_id,t.trial)])
    for tag in ['v5','v6']:
        r=Ranking(pred[tag].to_numpy(),pos,hashes)
        pred[tag+'_matched']=r.rank<r.cut(budget)[0]
        assert int((~pos&pred[tag+'_matched']).sum())==budget
    assert (pred.v5_matched==old.matched_v5).all()
    hit=np.abs(period/t.P.to_numpy()[:,None]-1)<.05
    right1=np.abs(period/t.P.to_numpy()[:,None]-1)<.01
    n=len(pos);i=np.arange(n)
    sub=old.matched_v4.to_numpy()&pos&~hit[:,:3].any(1)
    assert int(sub.sum())==(4590 if which=='historic' else 7971)
    out=D/'history';out.mkdir(exist_ok=True)
    a=pd.concat([t,pred],axis=1)
    a['covered']=hit.any(1)
    for tag,sc in [('v5',score5),('v6',score6)]:
        k=sc.argmax(1)
        assert np.array_equal(period[i,k],pred[tag+'_period'].to_numpy())
        a[tag+'_right']=hit[i,k];a[tag+'_right1']=right1[i,k]
        r=base.top_different(period,sc)
        for z0 in [3,5]:a[tag+'_top'+str(z0)]=(np.abs(r[:,:z0]/t.P.to_numpy()[:,None]-1)<.05).any(1)
    a[sub].to_csv(out/(which+'_misses.csv'),index=False)
    if which=='historic':
        b=pd.read_csv(M/'cases4590.csv')
        assert len(b.merge(a[sub],on=KEYS+['hash'],validate='1:1'))==4590
        assert (sub&a.covered).sum()==1617 and (sub&a.v5_right).sum()==259
    rows=[]
    for key,mask in [('all',pos),('three_misses',sub),('covered_misses',sub&hit.any(1)),('v5_selected',pos&a.v5_matched)]:
        u=a[mask]
        rows.append(dict(set=key,n=len(u),covered=int(u.covered.sum()),new_right=(~u.v5_right&u.v6_right).sum(),lost=(u.v5_right&~u.v6_right).sum(),**{m+'_'+k:int(u.loc[:,m+'_'+k].sum()) for m in ('v5','v6') for k in ['right','top3','top5','matched','deploy']},**{m+'_'+k+'_correct':int((u[m+'_'+k]&u[m+'_right']).sum()) for m in ['v5','v6'] for k in ['matched','deploy']},**{m+'_matched1':int((u[m+'_matched']&u[m+'_right1']).sum()) for m in ['v5','v6']}))
    result=pd.DataFrame(rows);result.to_csv(out/(which+'.csv'),index=False)
    print(which,result.to_string(index=False),flush=True)
    v=a[sub&a.covered]
    cols=KEYS+['region','P','e','noise','v5_period','v6_period','v5_right','v6_right','v6_matched','v6_deploy','v5_rel','v6_raw','reliability','margin','grade','v6_peak']
    v[cols].to_csv(out/(which+'_covered.csv'),index=False)
if __name__=='__main__':
    for k in ['historic','fresh']:replay(k)
