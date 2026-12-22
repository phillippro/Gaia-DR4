"""Paired diagnostics after reveal. Does not modify decisions."""
from bench import assembled,paths,M,KEYS,np,pd,argparse
def stats(which):
    folder,out=paths(which)
    t=assembled(which)
    dec=pd.read_parquet(out/'decisions.parquet')
    z=t.merge(dec.drop(columns=['region','positive','pair','noise']),on=KEYS,validate='one_to_one')
    rows=[]
    for method in ['v5','v4','oo']:
        for p in ['matched','deploy']:
            u=z[~z.positive&z[p+'_'+method]]
            rows.append(dict(protocol=p,method=method,n=len(u),hosts=u.source_id.nunique(),fields=u.region.nunique(),
                maximum=int(u.groupby('source_id').size().max()) if len(u) else 0,empirical=u.noise.eq('empirical').sum()))
    pd.DataFrame(rows).to_csv(out/'false_hosts.csv',index=False)
    pos=z[z.positive].copy()
    a=pos.matched_v4_correct;b=pos.matched_v5_correct
    pos['gained']=~a&b;pos['lost']=a&~b
    pos['e_bin']=np.searchsorted([.3,.6,.8],pos.e,side='right')
    pos['v4_conf']=np.searchsorted([.5,.8,.95],pos.v4_rel,side='right')
    pos['v5_conf']=np.searchsorted([.5,.8,.95],pos.v5_rel,side='right')
    pos['same_P']=np.abs(pos.v5_period/pos.v4_period-1)<.05
    shift=[]
    for name in ['p_bin','e_bin','m_bin','g_bin','region','noise','primary_origin','v4_conf','v5_conf']:
        for key,u in pos.groupby(name):
            shift.append(dict(dimension=name,bin=key,n=len(u),gained=u.gained.sum(),lost=u.lost.sum(),net=int(u.gained.sum())-int(u.lost.sum()),
                co_selected=(u.matched_v4&u.matched_v5).sum(),co_disagree=(u.matched_v4&u.matched_v5&~u.same_P).sum(),
                c5=u.matched_v5_correct.sum(),c4=u.matched_v4_correct.sum(),cOO=u.matched_oo_correct.sum()))
    pd.DataFrame(shift).to_csv(out/'switches.csv',index=False)
    # Uncertainty for descriptive recovery rates in the originally problematic subgroup.
    g=pd.read_csv(M/'retrospective.csv' if which=='historic' else M/'retrospective_new.csv',float_precision='round_trip',dtype={'source_id':str,'region':str})
    cross=pd.read_csv(out/'cross_host.csv',dtype={'source_id':str})
    g=g.merge(cross,on=KEYS+['p_bin'],validate='one_to_one')
    assert g.donors.gt(0).all()
    g['excess']=g.right_match-g.expected_matched
    g['n']=1
    cols=['any_correct','top5','top3','top1','right_match','right1_match','excess']
    both=[]
    for group in ['source_id','region']:
        agg=g.groupby(group)[cols+['n']].sum().to_numpy(dtype=float)
        count=len(agg)
        w=np.random.default_rng(271230).multinomial(count,np.full(count,1/count),size=2000)
        sample=w@agg
        for i,k in enumerate(cols):
            frac=sample[:,i]/sample[:,-1]
            both.append(dict(group=group,metric=k,n=len(g),rate=g[k].mean(),lo=np.quantile(frac,.025),hi=np.quantile(frac,.975)))
    pd.DataFrame(both).to_csv(out/'lost3_intervals.csv',index=False)
    # Independent checks of the opportunity/assignment decomposition
    assert pos.gained.sum()-pos.lost.sum()==int(b.sum())-int(a.sum())
    print('recovered, gains, losses',which,a.sum(),b.sum(),pos.gained.sum(),pos.lost.sum(),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('phase',choices=['historic','fresh'])
    stats(p.parse_args().phase)
