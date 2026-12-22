"""Audit repeated background draws and repeat the comparison on distinct AL vectors only."""
from measure import *
def run():
    t=loadtable(['hash','positive','noise','region','visits','pair','P','oo','oo_period'],['v5','v6','v5_period','v6_period'])
    rep=t.duplicated('hash',keep=False)
    extra=t.duplicated('hash',keep='first')
    z=t.loc[rep]
    print('Repeated total / extra / groups / hosts',rep.sum(),extra.sum(),z['hash'].nunique(),z.source_id.nunique(),flush=True)
    print(z.groupby(['noise','positive']).agg({'source_id':'size','visits':['min','max'],'oo':'sum'}),flush=True)
    assert not z.positive.any() and z.noise.eq('empirical').all()
    d=z.groupby('hash')
    assert d.source_id.nunique().eq(1).all()
    for k in ['oo','v5','v6','v5_period','v6_period','oo_period']:
        assert d[k].nunique(dropna=False).eq(1).all(),k
    z.to_csv(OUT/'repetitions.csv',index=False)
    keys=['source_id','pair','noise']
    omit=t[keys].merge(t.loc[extra,keys].assign(omit=True),on=keys,how='left',validate='m:1').omit.eq(True).to_numpy()
    assert omit.sum()==extra.sum()*2
    rows=[]
    for label,w in [('all',np.ones(len(t),bool)),('unique_control',~extra.to_numpy()),('unique_pair',~omit)]:
        q=t.loc[w]
        y=q.positive.to_numpy()
        hashes=np.array([_key(s,i) for s,i in zip(q.source_id,q.trial)],dtype='S32')
        b=q.oo.to_numpy(bool)
        k=int((~y&b).sum())
        for m in ['oo','v5','v6']:
            choose=b
            if m!='oo':
                r=Ranking(q[m].to_numpy(),y,hashes)
                choose=r.rank<r.cut(k)[0]
            err=abs(q[m+'_period'].to_numpy()/q.P.to_numpy()-1)
            assert (~y&choose).sum()==k
            rows.append(dict(sample=label,method=m,n_positive=y.sum(),n_negative=(~y).sum(),fp=k,
                tp=(y&choose).sum(),correct=(y&choose&(err<.05)).sum(),correct1=(y&choose&(err<.01)).sum()))
    out=pd.DataFrame(rows)
    print(out.to_string(index=False));out.to_csv(OUT/'repeat_sensitivity.csv',index=False)
if __name__=='__main__':
    from eval6 import _key
    run()
