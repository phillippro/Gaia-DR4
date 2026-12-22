"""Post-freeze audits. No outputs from this script feed back into the model or thresholds."""
from bench import M,KEYS,V,branches,Pcols,Scols,paths,assembled,np,pd,json,argparse
def chance(g,out):
    """Expected hits from a period belonging to another failed system in the same period bin,
    conditional on the three historical candidates still all failing. Not a significance test."""
    rec=[]
    for k,b in g.groupby('p_bin'):
        n=len(b)
        p=b[Pcols].to_numpy()
        y=b.P.to_numpy()
        sid=b.source_id.to_numpy()
        q=b.v5_period.to_numpy()
        take=b.v5_matched.to_numpy()
        for i in range(0,n,96):
            sl=slice(i,i+96)
            ok=sid[sl,None]!=sid[None,:]
            for v in p[sl,:3].T:ok&=~(np.abs(v[:,None]/y[None,:]-1)<.05)
            hit=np.zeros_like(ok)
            for v in p[sl,3:].T:hit|=np.abs(v[:,None]/y[None,:]-1)<.05
            prim=np.abs(q[sl,None]/y[None,:]-1)<.05
            count=ok.sum(1)
            avg=(prim&ok).sum(1)/np.where(count==0,np.nan,count)
            any_=(hit&ok).sum(1)/np.where(count==0,np.nan,count)
            for l,s in enumerate(count):
                u=b.iloc[i+l]
                rec.append((u.source_id,u.trial,k,s,any_[l],avg[l],avg[l]*take[i+l]))
    r=pd.DataFrame(rec,columns=KEYS+['p_bin','donors','expected_any','expected_top','expected_matched'])
    r.to_csv(out/'cross_host.csv',index=False)
    print('Other-host diagnostic, unsupported rows',sum(r.donors==0),r.filter(regex='expected_').sum().round(2).to_dict())
def main(which):
    folder,out=paths(which)
    t=assembled(which)
    d=pd.read_parquet(out/'decisions.parquet')
    assert np.array_equal(d[KEYS].to_numpy(),t[KEYS].to_numpy())
    z=t.merge(d.drop(columns=['region','positive','pair','noise']),on=KEYS,validate='one_to_one')
    c=pd.read_parquet(folder/'candidates.parquet')
    assert c[KEYS].equals(t[KEYS])
    p=c[Pcols].to_numpy()
    y=z.positive.to_numpy(bool)
    good=np.abs(p/z.P.to_numpy()[:,None]-1)<.05
    assert np.array_equal(good[np.arange(len(z)),z.v5_peak],np.abs(z.v5_period/z.P-1)<.05)
    z['o_any']=good[:,:3].any(1)
    z['n_any']=good.any(1)
    z['right_v5']=np.abs(z.v5_period/z.P-1)<.05
    z['right_v4']=np.abs(z.v4_period/z.P-1)<.05
    rec=[]
    for protocol in ('matched','deploy'):
        a,b=z[protocol+'_v4'],z[protocol+'_v5']
        err4=a&z.right_v4; err5=b&z.right_v5
        for u,flag in [('both',a&b),('v4_only',a&~b),('v5_only',~a&b),('neither',~a&~b),('v4_selected',a),('v5_selected',b),('all',a|~a)]:
            m=y&flag
            rec.append(dict(protocol=protocol,subset=u,n=m.sum(),old_candidates=(m&z.o_any).sum(),new_candidates=(m&z.n_any).sum(),
                       v4_peak=(m&z.right_v4).sum(),v5_peak=(m&z.right_v5).sum(),v4_recovery=(m&err4).sum(),v5_recovery=(m&err5).sum(),
                       gained=(m&err5&~err4).sum(),lost=(m&err4&~err5).sum(),lost3_recovered=(m&err5&a&~z.o_any).sum(),
                       misrank_fix=(m&err5&a&z.o_any&~z.right_v4).sum()))
    pd.DataFrame(rec).to_csv(out/'decomposition.csv',index=False)
    rows=[]
    for k,cut in enumerate([0,.5,.8,.95]):
        r=z.v5_rel.ge(cut)
        for protocol in ('matched','deploy'):
            a=z[protocol+'_v5']&r
            tp=(a&y).sum();ok=(a&z.right_v5).sum()
            rows.append(dict(protocol=protocol,minimum_rank=cut,fp=(a&~y).sum(),tp=tp,correct=ok,recovery=ok/y.sum(),fraction=ok/tp))
    pd.DataFrame(rows).to_csv(out/'reliability.csv',index=False)
    g=pd.read_csv((folder/'retrospective_new.csv') if which=='fresh' else (M/'retrospective.csv'),dtype={'source_id':'int64','region':str},float_precision='round_trip')
    assert len(g)==(y&z.matched_v4&~z.o_any).sum()
    assert int(g.right_match.sum())==int((z.matched_v5_correct&z.matched_v4&~z.o_any).sum())
    chance(g,out)
    outliers=[]
    for lab,qq in [('all',g),('short',g[g.p_bin.lt(3)]),('medium',g[g.p_bin.eq(3)]),('long',g[g.p_bin.eq(4)])]:
        for tol in [.01,.02,.05,.10]:
            mat=np.abs(qq[Pcols[3:]].to_numpy()/qq.P.to_numpy()[:,None]-1)<tol
            ok=np.abs(qq.v5_period/qq.P-1)<tol
            outliers.append(dict(group=lab,n=len(qq),tol=tol,any_new=mat.any(1).sum(),top1=ok.sum(),matched=(ok&qq.v5_matched).sum()))
    pd.DataFrame(outliers).to_csv(out/'tolerance.csv',index=False)
    w=z.loc[y].copy()
    w['e_bin']=np.searchsorted([.3,.6,.8],w.e,side='right')
    breakdown=[]
    for (pe,e),u in w.groupby(['p_bin','e_bin']):
        breakdown.append(dict(p_bin=pe,e_bin=e,n=len(u),**{m:u['matched_'+m+'_correct'].mean() for m in ['v5','v4','oo']}))
    pd.DataFrame(breakdown).to_csv(out/'period_e.csv',index=False)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('phase',choices=['historic','fresh'])
    main(ap.parse_args().phase)
