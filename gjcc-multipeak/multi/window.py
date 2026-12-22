"""Descriptive checks after reveal. No estimates from this script enter selection or ranking."""
from bench import paths, partition, KEYS, np, pd, argparse
from peaks import obs
def window(which):
    folder,out=paths(which)
    field,_,native,_=partition(which)
    a=pd.read_parquet(native,columns=KEYS+['P','e','positive','oo_period'])
    pred=pd.read_parquet(folder/'predictions.parquet',columns=KEYS+['v4_period','v5_period'])
    dec=pd.read_parquet(out/'decisions.parquet')
    cols=KEYS+[name for name in dec if name.startswith('matched_')]
    t=a.merge(pred,on=KEYS,validate='1:1').merge(dec[cols],on=KEYS,validate='1:1')
    assert len(t)==len(pred)==len(a)
    t=t[t.positive].copy()
    obs_data=obs(field)
    span={int(sid):365.25*np.ptp(d['epochs']['t_ast_yr']) for sid,d in obs_data.items() if len(d['epochs']['t_ast_yr'])}
    t['span']=t.source_id.map(span)
    assert np.isfinite(t.span).all()
    t['arc']=t.span/t.P
    data=[]
    # Windows around the sidereal-timescale signal are descriptive, not identified aliases.
    for k,s in [('all',t.P>0),('annual',(t.P/365.25-1).abs()<.05),
                ('below_year',(t.P/365.25).between(.8,.95,inclusive='left')),
                ('above_year',(t.P/365.25).between(1.05,1.20,inclusive='left')),
                ('lt_0.5',t.arc<.5),('0.5_1',t.arc.between(.5,1,inclusive='left')),
                ('1_2',t.arc.between(1,2,inclusive='left')),('ge_2',t.arc>=2)]:
        for tag in ['v5','v4','oo']:
            q=t[s];N=len(q);u=q[q['matched_'+tag]]
            p=u.P.to_numpy();v=u[tag+'_period'].to_numpy()
            ok=(np.abs(v/p-1)<.05)
            assert ok.sum()==u['matched_'+tag+'_correct'].sum()
            # Do not call a numerical proximity to a wrong harmonic a physical diagnosis.
            half=~ok&(np.abs(v/(p/2)-1)<.05)
            double=~ok&(np.abs(v/(2*p)-1)<.05)
            annual=~ok&((np.abs(v*(1/p+1/365.25)-1)<.05)|(np.abs(v*np.abs(1/p-1/365.25)-1)<.05))
            data.append(dict(window=k,method=tag,n=N,tp=len(u),correct=ok.sum(),correct1=u['matched_'+tag+'_correct1'].sum(),
                 detection=len(u)/N,recovery=ok.sum()/N,wrong=(~ok).sum(),
                 half=half.sum(),double=double.sum(),annual=annual.sum(),any_alias=(half|double|annual).sum()))
    result=pd.DataFrame(data)
    assert result.loc[result.window.isin(['lt_0.5','0.5_1','1_2','ge_2'])].groupby('method').n.sum().eq(len(t)).all()
    result.to_csv(out/'window.csv',index=False)
    g=pd.read_csv(folder/'retrospective_new.csv' if which=='fresh' else folder.parent/'retrospective.csv',
                  usecols=KEYS+['right_match','any_correct','top1'],dtype={'source_id':'int64'})
    y=t.merge(g,on=KEYS,validate='one_to_one')
    assert len(y)==len(g) and (y.right_match==y.matched_v5_correct).all()
    diag=[]
    for tag,q in [('all',y),('ge_1',y[y.arc>=1]),('0.5_1',y[y.arc.between(.5,1,inclusive='left')]),('lt_0.5',y[y.arc<.5])]:
        diag.append(dict(window=tag,n=len(q),hosts=q.source_id.nunique(),any_correct=q.any_correct.sum(),top1=q.top1.sum(),
            recovered=q.right_match.sum(),recovered1=q.matched_v5_correct1.sum(),median_cycles=q.arc.median()))
    pd.DataFrame(diag).to_csv(out/'lost3_window.csv',index=False)
    print('Checked',which,len(t),'positive injections and',len(y),'three-peak misses')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('phase',choices=['historic','fresh'])
    window(ap.parse_args().phase)
