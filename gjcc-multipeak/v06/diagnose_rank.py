"""Post-hoc diagnostic for the historic 0.5 selection, never used to fit a model.
Run from the project root with python -B v06/diagnose_rank.py.
Requires 0.5 main package and multi/historic_orbit.npz (optional orbit package).
"""
from pathlib import Path
import sys
import os
import argparse
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent; OUT=HERE/'histdiag'
sys.path.insert(0,str(ROOT/'multi'))
from learn import branches,rankmatrix,ranking,load,check,M,V,KEYS,np,pd,joblib
from peaks import partition,obs,read,make,array,digest,refine
Pcols=['p_'+k for k in branches]
Scols=['r_'+k for k in branches]
def collect():
    check()
    a=pd.read_csv(M/'retrospective.csv',dtype={'region':str,'source_id':'int64'},float_precision='round_trip')
    original=pd.read_csv(M/'cases4590.csv',dtype={'source_id':'int64'})
    assert a[KEYS+['hash']].equals(original) and len(a)==4590
    x,idx,z,pp=load('historic')
    r=a[KEYS].merge(x.reset_index(),how='left',on=KEYS,validate='1:1')
    ii=np.searchsorted(idx,r['index'])
    assert np.array_equal(idx[ii],r['index'])
    z=z[ii];pp=pp[ii]
    f,p,cols=rankmatrix(r,z,pp)
    np.testing.assert_array_equal(p,a[Pcols].to_numpy())
    model=joblib.load(M/'frozen.joblib')
    scores=ranking(r,np.arange(len(r)),z,pp,model['rank'],model['columns'])
    np.testing.assert_allclose(scores,a[Scols].to_numpy(),rtol=1e-12,atol=1e-12)
    y=a.P.to_numpy()[:,None]
    ok=np.abs(p/y-1)<.05
    assert not ok[:,:3].any()
    assert np.array_equal(ok.any(1),a.any_correct) and a.any_correct.sum()==1617
    assert np.array_equal(ok[np.arange(len(a)),scores.argmax(1)],a.top1) and a.top1.sum()==259
    assert np.array_equal(a.v5_matched&a.top1,a.right_match) and a.right_match.sum()==259
    return a,p,scores,ok,{k:f[:,:,j].astype(float) for j,k in enumerate(cols)}
def recenter(a,p,ok,f):
    """Independent re-search on each of the 12 added seeds, using its converged period as new start.
    Keep raw 5-param and harmonic 9-param branches separate, repeat on opposite channel too.
    Only the diagnostic case list is selected by truth, no truth is passed to the orbital solver.
    """
    field,layout,native,_=partition('historic')
    dat=obs(field);rows={r['source_id']:r for r in read(layout)}
    blocks=a[a.any_correct].groupby('source_id',sort=False).groups
    w=np.zeros(len(a),bool)
    pt=np.full((len(a),12,2),np.nan)
    c2=pt.copy();bd=pt.copy()
    for j,(sid,ids) in enumerate(blocks.items(),1):
        key=str(sid);d=dat[key]
        Y,_=make(rows[key],d)
        yy=np.ascontiguousarray(Y[a.loc[ids,'trial'].to_numpy()])
        assert [digest(yi) for yi in yy]==a.loc[ids,'hash'].tolist()
        matrix=array(d)
        assert np.max(np.abs(365.25*np.ptp(matrix[:,0])-f['span'][ids,0]))<.001
        periods=p[ids,3:]
        ch=f['channel'][ids,3:]
        assert np.all((ch==0)|(ch==1))
        inputs=np.concatenate((periods,periods),axis=1)
        assert np.min(inputs)>=7-1.e-8 and np.max(inputs)<=6500+1.e-8
        inputs=np.clip(inputs,7.,6500.)
        clean=np.concatenate((ch,1-ch),axis=1)
        z=refine(matrix,yy,inputs,clean)
        for target,v in [(pt,z['period']),(c2,z['rchi']*(len(matrix)-12-4*clean)),(bd,z['boundary'])]:
            target[ids]=v.reshape(len(ids),2,12).transpose(0,2,1)
        w[ids]=True
        if j%250==0 or j==len(blocks):print('Re-centred',j,len(blocks),int(w.sum()),flush=True)
    np.testing.assert_array_equal(w,a.any_correct)
    old=f['rchi'][:,3:]*(f['n'][:,3:]-12-4*f['channel'][:,3:])
    gain=old-c2[:,:,0]
    rec={}
    for k,z in [('newP',pt[:,:,0]),('new_boundary',bd[:,:,0]),('delta_chi2',gain),('otherP',pt[:,:,1]),
                ('other_boundary',bd[:,:,1]),('oldP',p[:,3:]),('old_boundary',f['boundary'][:,3:]),('channel',f['channel'][:,3:])]:
        rec[k]=z[ok[:,3:]]
    i,j=np.nonzero(ok[:,3:])
    out=a.iloc[i][KEYS+['P','hash']].copy().reset_index(drop=True)
    out['branch']=np.asarray(branches)[j+3]
    for key,v in rec.items():out[key]=v
    assert out[key].notna().all()
    return out
def continue_engine(tmp):
    """Build a temporary instrumented solver. Never replace the original scoring code."""
    import importlib.util
    p=Path(tmp)/'refine.py'
    p.write_bytes((M/'refine.py').read_bytes())
    src=(M/'refine.cpp').read_text()
    key='        if(best2<1.e99&&opt(p2)<best)p=p2;'
    assert src.count(key)==1
    # Run exactly the same starting solution under both sets of bounds. Overload the first
    # seven slots only in this temporary diagnostic engine. The original solver is unchanged.
    mod=src.replace(key,key+"""
        double chi_initial=fit(p,true);
        Pt narrow=p,wide=p;
        double chi_narrow=opt(narrow);
        lo=span/6500.;hi=span/7.;
        double chi_wide=opt(wide);
        std::fill(out,out+16,0.);
        out[0]=span/p.f;
        out[1]=chi_initial;
        out[2]=span/narrow.f;
        out[3]=chi_initial-chi_narrow;
        out[4]=span/wide.f;
        out[5]=chi_initial-chi_wide;
        out[6]=std::hypot(p.k,p.h);
        return;
""",1)
    p.with_suffix('.cpp').write_text(mod)
    spec=importlib.util.spec_from_file_location('continue_probe',p)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.build()
    return module.refine
def continue_boundaries(a,p,ok,f):
    """Doubly controlled continuation from identical (f,k,h), at most 12 steps.
    Hold the frequency interval fixed for control, remove the local frequency bounds for treatment.
    The physical eccentricity and global frequency bounds are always respected.
    """
    from tempfile import TemporaryDirectory
    from peaks import seeds
    field,layout,native,_=partition('historic')
    dat=obs(field);rows={r['source_id']:r for r in read(layout)}
    y=pd.read_parquet(V/'predictions.parquet',columns=KEYS+['hy_period','r_raw','r_clean'])
    with np.load(M/'historic_orbit.npz') as old:
        y=y.iloc[old['idx']].reset_index(drop=True)
    route=y.groupby('source_id',sort=False).indices
    si=a[KEYS].merge(y.reset_index(),how='left',on=KEYS,validate='1:1')
    np.testing.assert_array_equal(si.hy_period,a.v4_period)
    ids0=si['index'].to_numpy()
    base=y.hy_period.to_numpy();chan=(y.r_clean>y.r_raw).to_numpy(int)
    blocks=a[a.any_correct].groupby('source_id',sort=False).groups
    pt=np.full((len(a),12,4),np.nan)
    with TemporaryDirectory(prefix='probe_',dir=HERE) as tmp:
        probe=continue_engine(tmp)
        for j,(sid,ids) in enumerate(blocks.items(),1):
            key=str(sid);d=dat[key];Y,_=make(rows[key],d)
            all_idx=route[sid]
            yy=np.ascontiguousarray(Y[y.trial.to_numpy()[all_idx]])
            take=np.searchsorted(all_idx,ids0[ids])
            assert np.array_equal(all_idx[take],ids0[ids])
            assert [digest(yi) for yi in yy[take]]==a.loc[ids,'hash'].tolist()
            matrix=array(d)
            seed,clean=seeds(matrix,yy,base[all_idx],chan[all_idx]);seed=seed[take];clean=clean[take]
            np.testing.assert_array_equal(seed.astype('float32'),f['seed'][ids,3:])
            np.testing.assert_array_equal(clean,f['channel'][ids,3:])
            v=probe(matrix,yy[take],seed,clean)
            np.testing.assert_allclose(v['period'],p[ids,3:],rtol=1e-11,atol=1e-11)
            np.testing.assert_array_equal(v['gap'].astype('float32'),f['e'][ids,3:])
            np.testing.assert_array_equal((v['gain']/(len(matrix)-12-4*clean)).astype('float32'),f['rchi'][ids,3:])
            pt[ids]=np.stack([v[col] for col in ['ecc','rchi','phase','snr']],axis=-1)
            if j%250==0 or j==len(blocks):print('Bounds checked',j,len(blocks),flush=True)
    assert (pt[ok[:,3:]][:,[1,3]]>=-1e-9).all()
    return pt[ok[:,3:]]

def tops(p,s,hit):
    # Rebuild the 0.5 distinct-peak rule without consulting p_true for ranking.
    order=np.argsort(-s,axis=1,kind='stable')
    naive=1+np.take_along_axis(hit,order,axis=1).argmax(1)
    idx=[];distinct=[]
    for vec,sc,mask,o in zip(p,s,hit,order):
        acc=[];ids=[]
        for j in o:
            if sc[j]<0 or any(abs(vec[j]/q-1)<.02 for q in acc):continue
            ids.append(j);acc.append(vec[j])
        idx.append(next((r+1 for r,j in enumerate(ids) if mask[j]),0))
        distinct.append(len(ids))
    return naive,np.asarray(idx),np.asarray(distinct)
def donor(a,p,s,ok):
    orig=pd.read_csv(M/'former/results/cross_host.csv',dtype={'source_id':'int64'},float_precision='round_trip')
    cross=a[KEYS].merge(orig,how='left',on=KEYS,validate='1:1')
    assert len(cross)==len(a) and cross.donors.gt(0).all()
    # Repeat the comparison using one vectorized donor row at a time.
    checks=[]
    for k,group in a.groupby('p_bin'):
        sid=group.source_id.to_numpy();y=group.P.to_numpy()
        for j,i in enumerate(group.index):
            valid=(sid!=sid[j])
            for per in p[i,:3]:
                if np.isfinite(per):valid &= np.abs(per/y-1)>=.05
            target=y[valid]
            assert len(target)>0 and len(target)==cross.donors.iat[i]
            hits=(np.abs(p[i,3:,None]/target[None,:]-1)<.05).any(0)
            first=(np.abs(p[i,s[i].argmax()]/target-1)<.05)
            checks.append((i,hits.mean(),first.mean()))
    arr=np.array(sorted(checks))
    np.testing.assert_allclose(cross[['expected_any','expected_top']],arr[:,1:],rtol=1e-13,atol=1e-13)
    np.testing.assert_allclose(cross.expected_matched,cross.expected_top*a.v5_matched,atol=1.e-13)
    out=[]
    for key,u in [('all',a.index)]+[('p_bin_'+str(k),group.index) for k,group in a.groupby('p_bin')]:
        v=a.loc[u];c=cross.loc[u]
        out.append(dict(group=key,n=len(u),hosts=v.source_id.nunique(),actual_any=ok[u].any(1).sum(),
                        donor_any=c.expected_any.sum(),actual_first=v.top1.sum(),donor_first=c.expected_top.sum(),
                        actual_accepted=v.right_match.sum(),donor_accepted=c.expected_matched.sum()))
    pd.DataFrame(out).to_csv(OUT/'donor.csv',index=False)
def report(a,p,s,ok,f,new):
    donor(a,p,s,ok)
    i,j=np.nonzero(ok)
    assert len(new)==len(i) and new[KEYS+['hash']].equals(a.loc[i,KEYS+['hash']].reset_index(drop=True))
    np.testing.assert_array_equal(new.branch,np.asarray(branches)[j])
    np.testing.assert_allclose(new.oldP,p[ok],atol=1e-10,rtol=1e-13)
    # Keep only covered examples. Evaluate every originally correct period and the highest-scored one.
    sub=ok.any(1)
    aux={}
    for col in ['narrowP','wideP','narrow_gain','wide_gain','newP','delta_chi2','otherP','new_boundary','other_boundary']:
        u=np.full_like(p,np.nan);u[ok]=new[col];aux[col]=u[sub]
    g=a[sub].reset_index(drop=True)
    p=p[sub];s=s[sub];ok=ok[sub]
    f={k:r[sub] for k,r in f.items()}
    best=s.argmax(1);right=np.where(ok,s,-np.inf).argmax(1)
    n=np.arange(len(g))
    def at(q,cols=right):return q[n,cols]
    true=g.P.to_numpy()[:,None]
    naive,rank,dist=tops(p,s,ok)
    for k in [1,3,5]:
        np.testing.assert_array_equal((rank>0)&(rank<=k),g['top'+str(k)])
    assert ((best==right)==g.top1).all()
    assert np.allclose(at(p,best),g.v5_period) and np.allclose(at(s,best),g.v5_rel)
    ch=f['channel'];obj=f['rchi']*(f['n']-12-4*ch)
    # The two channels have different nuisance spaces. Compare sums of squares only within the same channel.
    delta=np.full_like(p,np.inf)
    for c in (0,1):
        use=(ch==c)
        x=np.where(use,obj,np.inf)
        delta=np.where(use,x-x.min(1)[:,None],delta)
    near=np.where(ok,delta,np.inf).min(1)
    eq=(at(ch,best)==at(ch))
    top5=np.where(np.isfinite(at(ch,best)),np.where(eq,'same','different'),'native')
    objdiff=np.where(eq,at(obj)-at(obj,best),np.nan)
    # Only the 12 new branches can be correct in this historical failure cohort.
    fhat=f['span']/p;f0=f['span']/f['seed']
    lo=np.maximum(np.maximum(f0-.50,.50*f0),f['span']/6500)
    hi=np.minimum(np.minimum(f0+.50,1.65*f0),f['span']/7.)
    freq=((fhat<=lo+.0001)|(fhat>=hi-.0001))
    ecc=f['e']>=.969
    edge=f['boundary']>.5
    assert ((freq|ecc)[ok]==edge[ok]).all()
    assert np.isfinite(f['sigp'][ok]).all()
    gap=at(s,best)-at(s)
    proposed=np.abs(aux['newP']/true-1)<.05
    other=np.abs(aux['otherP']/true-1)<.05
    same=proposed&ok
    stable=(np.abs(aux['newP']/p-1)<.05)&ok
    x=g[KEYS+['hash','region','noise','P','p_bin','m_bin','G','e','snr','m2_mj','top1','top3','top5','v5_matched','v5_period','primary_origin','v5_rel']].copy()
    x['cycles']=f['span'][:,0]/g.P
    x['n_hits']=ok.sum(1);x['first_hit_rank']=naive;x['distinct_rank']=rank;x['n_distinct']=dist
    x['right_origin']=np.asarray(branches)[right];x['right_period']=at(p);x['right_score']=at(s)
    x['margin']=gap;x['rel_to_winner']=np.abs(at(p,best)/at(p)-1)
    x['same_ch']=top5;x['within_dchi2']=near;x['right_dchi2']=at(delta);x['dchi2_vs_winner']=objdiff
    for k in ('e','cv','boundary','channel','sigp','support0.01','gap','phasegap','dseed','seed'):
        x['right_'+k]=at(f[k]);x['winner_'+k]=at(f[k],best)
    x['right_freq_boundary']=at(freq);x['right_e_boundary']=at(ecc)
    x['right_at_lower']=at(fhat<=lo+.0001);x['right_at_upper']=at(fhat>=hi-.0001)
    x['all_right_boundary']=np.all(edge|~ok,axis=1)
    x['all_right_uncertain']=np.all((f['sigp']>=.05)|~ok,axis=1)
    x['has_precise_interior']=(ok&~edge&(f['sigp']<.05)).any(1)
    x['right_recentered']=at(aux['newP']);x['right_improvement']=at(aux['delta_chi2'])
    x['right_recentered_within5']=at(stable);x['right_still_correct']=at(proposed)
    x['right_still_boundary']=at(aux['new_boundary']);x['right_otherP']=at(aux['otherP'])
    x['right_other_correct']=at(other);x['some_still_correct']=same.any(1);x['some_both_correct']=(same&other).any(1)
    x['moved_out_and_improved']=(~x.right_still_correct)&(x.right_improvement>.01)
    x['moved_out_no_worse']=(~x.right_still_correct)&(x.right_improvement>=-.01)
    x['recentered_strong_gain']=(~x.right_still_correct)&(x.right_improvement>4)
    for typ in ['narrow','wide']:
        v=aux[typ+'P'];hits=(np.abs(v/true-1)<.05)&ok
        x[typ+'_P']=at(v);x[typ+'_gain']=at(aux[typ+'_gain'])
        x[typ+'_hit']=at(hits);x[typ+'_any_hit']=hits.any(1)
    x['narrow_only']=x.narrow_hit&~x.wide_hit
    x['wide_only']=x.wide_hit&~x.narrow_hit
    x['widen_gain']=x.wide_gain-x.narrow_gain
    x['within_annual_alias']=((np.abs(x.v5_period*(1/x.P+1/365.25)-1)<.05)|(np.abs(x.v5_period*np.abs(1/x.P-1/365.25)-1)<.05))&~x.top1
    x['within_harmonic']=((np.abs(x.v5_period/(2*x.P)-1)<.05)|(np.abs(x.v5_period/(x.P*.5)-1)<.05))&~x.top1
    x['winner_near_v4_5']=np.abs(x.v5_period/g.v4_period-1)<.05
    x.to_csv(OUT/'cases1617.csv',index=False)
    stats=[]
    def stat(label,t):
        count=lambda b:int(np.count_nonzero(b))
        defs={'N':len(t),'hosts':t.source_id.nunique(),'one_hit':count(t.n_hits==1),'has3':t.top3.sum(),'has5':t.top5.sum(),'without_distinct':count(t.distinct_rank==0),
              'first':t.top1.sum(),'matched':t.v5_matched.sum(),'T_lt_P':count(t.cycles<1),'T_lt_P2':count(t.cycles<.5),
              'old_origin':count(t.primary_origin.isin(branches[:3])),'winner_openorbit':count(t.primary_origin.eq('openorbit')),
              'winner_close_v4':t.winner_near_v4_5.sum(),'any_alias':count(t.within_harmonic|t.within_annual_alias),
              'all_boundary':t.all_right_boundary.sum(),'all_imprecise':t.all_right_uncertain.sum(),'any_precise_interior':t.has_precise_interior.sum(),
              'chosen_boundary':count(t.right_boundary>.5),'freq_edge':t.right_freq_boundary.sum(),'e_edge':t.right_e_boundary.sum(),
              'both_edges':count(t.right_freq_boundary&t.right_e_boundary),'chosen_sig5':count(t.right_sigp>=.05),
              'right_supported':count(t['right_support0.01']>=2),'winner_supported':count(t['winner_support0.01']>=2),
              'same_channel':count(t.same_ch=='same'),'right_better':count(t.dchi2_vs_winner<-.01),'right_lower':count(t.dchi2_vs_winner<0),
              'right_worse':count(t.dchi2_vs_winner>.01),'right_cv_better':count((t.same_ch=='same')&(t.right_cv>t.winner_cv)),
              'within_1':count(t.within_dchi2<=1),'within_4':count(t.within_dchi2<=4),'within_9':count(t.within_dchi2<=9),
              'low_gap05':count(t.margin<.05),'tie':count(t.margin==0),'winner_ge50':count(t.v5_rel>=.5),
              'winner_ge95':count(t.v5_rel>=.95),'winner_within5':count(t.rel_to_winner<.05),
              'median_right':t.right_score.median(),'median_winner':t.v5_rel.median(),'median_gap':t.margin.median(),
              'median_P':t.P.median(),'median_arc':t.cycles.median(),'median_sigp':t.right_sigp.median(),'median_dchi2':t.within_dchi2.median(),
              'recentered_close':t.right_recentered_within5.sum(),'recentered_hit':t.right_still_correct.sum(),'recentered_other_hit':t.right_other_correct.sum(),
              'recentered_both_hit':count(t.right_still_correct&t.right_other_correct),'some_hit':t.some_still_correct.sum(),'some_both':t.some_both_correct.sum(),
              'moved_out_improved':t.moved_out_and_improved.sum(),'moved_out_noworse':t.moved_out_no_worse.sum(),'moved_out_improved4':t.recentered_strong_gain.sum()}
        defs.update(narrow_hit=t.narrow_hit.sum(),wide_hit=t.wide_hit.sum(),wide_any=t.wide_any_hit.sum(),
                    narrow_only=t.narrow_only.sum(),wide_only=t.wide_only.sum(),narrow_any=t.narrow_any_hit.sum(),
                    narrow_only_betterwide=count(t.narrow_only&(t.widen_gain>.01)),
                    narrow_only_gain1=count(t.narrow_only&(t.widen_gain>1)),
                    narrow_only_strong=count(t.narrow_only&(t.widen_gain>4)),
                    narrow_only_edge=count(t.narrow_only&t.right_freq_boundary),
                    diff_med=t.widen_gain.median())
        stats.append(dict(group=label,**defs))
    stat('all',x);stat('winner',x[x.top1]);stat('missed',x[~x.top1])
    stat('freq_edge',x[x.right_freq_boundary]);stat('interior',x[x.right_boundary<.5])
    for cname in ['region','noise','p_bin','right_origin','distinct_rank','same_ch']:
        for key,u in x.groupby(cname):stat(cname+'_'+str(key),u)
    summary=pd.DataFrame(stats)
    summary.to_csv(OUT/'summary.csv',index=False)
    print(summary.iloc[:5].set_index('group').T.to_string())
    # Conditional selection diagnostics and an unselected-by-period reference cohort.
    hist=pd.read_parquet(M/'former/predictions.parquet',columns=KEYS+['v5_rel'])
    dec=pd.read_parquet(M/'former/results/decisions.parquet',columns=KEYS+['matched_v5','matched_v5_correct','positive'])
    z=hist.merge(dec,on=KEYS,validate='1:1')
    z=z[z.positive&z.matched_v5]
    assert len(z)==22242 and z.matched_v5_correct.sum()==16786
    out=[]
    for cohort,d,tag in [('all_detected',z,'matched_v5_correct'),('covered',x,'top1'),('covered_detected',x[x.v5_matched],'top1')]:
        for lo,hi in zip([0,.2,.5,.95],[.2,.5,.95,1.01]):
            r=d[d.v5_rel.between(lo,hi,inclusive='left')]
            out.append(dict(sample=cohort,low=lo,n=len(r),hits=r[tag].sum(),rate=r[tag].mean(),mean_score=r.v5_rel.mean()))
    pd.DataFrame(out).to_csv(OUT/'score_bins.csv',index=False)

def run(refit,keep):
    OUT.mkdir(exist_ok=True)
    a,p,s,ok,f=collect()
    if refit:
        new=recenter(a,p,ok,f)
    else:
        new=pd.read_csv(OUT/'recenter.csv',float_precision='round_trip')
    if refit or keep:
        ext=continue_boundaries(a,p,ok,f)
        for i,k in enumerate(['narrowP','narrow_gain','wideP','wide_gain']):new[k]=ext[:,i]
        new.to_csv(OUT/'recenter.csv',index=False)
    report(a,p,s,ok,f,new)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--reuse',action='store_true',help='Reuse previously written recenter.csv')
    parser.add_argument('--continue-only',action='store_true')
    args=parser.parse_args()
    run(not (args.reuse or args.continue_only),args.continue_only)
