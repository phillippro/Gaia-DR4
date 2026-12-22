"""Paired attribution on the committed archive. All cuts and chosen periods are held fixed here."""
from measure import loadtable,OUT,D,np,pd
def pair():
    t=loadtable(['positive','P','region','noise','g_bin','p_bin','m_bin','e','n_obs'],
       ['v5_period','v6_period','multi','v6_deploy','v5_deploy','grade','reliability','v6_raw','margin'])
    a=pd.read_parquet(OUT/'decisions.parquet',columns=['source_id','trial','matched_v5','matched_v6','matched_oo'])
    assert np.array_equal(a.source_id,t.source_id) and np.array_equal(a.trial,t.trial)
    y=t.positive.to_numpy()
    p=t.P.to_numpy()
    w0=t.matched_v5.to_numpy() if 'matched_v5' in t else a.matched_v5.to_numpy()
    w1=a.matched_v6.to_numpy()
    h0=abs(t.v5_period.to_numpy()/p-1)
    h1=abs(t.v6_period.to_numpy()/p-1)
    assert np.array_equal(t.v5_period[~t.multi].to_numpy(),t.v6_period[~t.multi].to_numpy())
    sky=t.region.to_numpy()
    rows=[]
    def subsets():
        yield 'all',np.ones(len(y),bool)
        for k in ['noise','region','g_bin','p_bin','m_bin']:
            for j in sorted(t[k].unique()):
                yield k+'_'+str(j),t[k].to_numpy()==j
        yield 'v5_accepted',w0
        yield 'v6_accepted',w1
        yield 'both',w0&w1
        yield 'new_only',w1&~w0
        yield 'old_only',w0&~w1
    for tol in [.05,.01]:
        u=h0<tol;v=h1<tol
        for k,z in subsets():
            q=z&y
            oldold=int((q&w0&u).sum());oldnew=int((q&w0&v).sum())
            newold=int((q&w1&u).sum());newnew=int((q&w1&v).sum())
            # Average the two possible orders of replacing ranker and detector.
            rank=((oldnew-oldold)+(newnew-newold))/2
            det=((newold-oldold)+(newnew-oldnew))/2
            assert rank+det==newnew-oldold
            rows.append(dict(tolerance=tol,subset=k,n=q.sum(),old_old=oldold,old_new=oldnew,new_old=newold,new_new=newnew,
                    gain=newnew-oldold,by_ranking=rank,by_detection=det,
                    rank_wins=(q&v&~u).sum(),rank_losses=(q&u&~v).sum(),changed_over_5pct=(q&(abs(t.v6_period/t.v5_period-1)>.05)).sum()))
    pd.DataFrame(rows).to_csv(OUT/'attribution.csv',index=False)
    rows=[]
    for key,z in subsets():
        if key.startswith(('v5','v6','new','old','both')):continue
        for grade in ['all','A','B','C']:
            w=z&t.v6_deploy.to_numpy()
            if grade!='all':w=w&t.grade.eq(grade).to_numpy()
            n=w.sum()
            if n:
                rows.append(dict(group=key,grade=grade,selected=n,fp=(w&~y).sum(),correct=(h1[w]<.05).sum(),
                    correct1=(h1[w]<.01).sum(),reliability=t.reliability.to_numpy()[w].mean(),observed=(h1[w]<.05).mean(),
                    coverage=(h1[w]<.05).sum()/(z&y).sum()))
    pd.DataFrame(rows).to_csv(OUT/'grade_groups.csv',index=False)
    # Keeping all ties in a period score is preferable to selecting the order with knowledge of truth.
    periods=abs(t.v6_period/t.v5_period-1)
    info=[]
    for key,z in [('multipass',t.multi.to_numpy()),('unrouted',~t.multi.to_numpy()),('any',np.ones(len(t),bool))]:
        info.append(dict(group=key,n=z.sum(),n_true=(z&y).sum(),n_control=(z&~y).sum(),
                  old_det=(z&w0&y).sum(),new_det=(z&w1&y).sum(),
                  moved_2pct=(z&y&(periods>=.02)).sum(),moved_5pct=(z&y&(periods>=.05)).sum()))
    pd.DataFrame(info).to_csv(OUT/'route.csv',index=False)
    print('Attribution and grade checks passed')
def history():
    h=D/'history'
    c=pd.read_csv(D/'histdiag/cases1617.csv',dtype={'region':str})
    a=pd.read_csv(h/'historic_covered.csv',dtype={'region':str})
    v=c.merge(a,how='inner',on=['source_id','trial'],validate='1:1',suffixes=('','_new'))
    assert len(v)==1617 and np.array_equal(v.top1,v.v5_right)
    out=[]
    for k,z in [('all',np.ones(len(v),bool)),('constrained_only',v.narrow_only),('unrestricted_hit',v.wide_hit),
       ('neither',~v.wide_hit&~v.narrow_hit),('edge_only',v.all_right_boundary),('interior',~v.all_right_boundary),
       ('precise_interior',v.has_precise_interior),('partial',v.cycles<1),('complete',v.cycles>=1)]:
        t=v[z]
        out.append(dict(group=k,n=len(t),v5=t.v5_right.sum(),v6=t.v6_right.sum(),gained=(~t.v5_right&t.v6_right).sum(),lost=(t.v5_right&~t.v6_right).sum(),
                        v6_detected_correct=(t.v6_matched&t.v6_right).sum(),grade_A=t.grade.eq('A').sum(),grade_B=t.grade.eq('B').sum(),grade_C=t.grade.eq('C').sum()))
    pd.DataFrame(out).to_csv(h/'diagnostic_groups.csv',index=False)
if __name__=='__main__':
    import sys
    if '--historic' in sys.argv:history()
    else:pair()
