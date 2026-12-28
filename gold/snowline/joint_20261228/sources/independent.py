"""Separate participating RV targets before calculating the Gaia survey integral."""
import sys
from pathlib import Path
import numpy as np,pandas as pd,pyarrow.parquet as pq

def run(proj,rv,out):
    v=proj/'selection'
    inputs=v/'inputs'
    vol=inputs/'volume'
    h=pq.read_table(vol/'catalogue.parquet',use_threads=False).to_pandas()
    assert h.source_id.dtype==np.int64 and h.source_id.is_unique
    seq=pd.read_csv(inputs/'dwarf_G.csv').sort_values('m_msun')
    g=h.phot_g_mean_mag+5*np.log10(h.parallax/100)
    m=np.interp(g,seq.M_G_monotone.to_numpy()[::-1],seq.m_msun.to_numpy()[::-1])
    colour=h.bp_rp-np.interp(m,seq.m_msun,seq.bp_rp)
    h['host_msun']=m
    h['sky']=h.source_id//(1<<59)
    h['stratum']=4*np.searchsorted([.8,1],m,side='right')+2*(h.parallax>=10).astype(int)+(~h.sky.isin([0,1,3,5,6,10])).astype(int)
    sub=h[(m>=.6)&(m<=1.4)&(abs(colour)<=.15)].copy()
    obs=pd.read_csv(rv/'results/target_checks.csv',dtype=str)
    rvset=set(obs.dr4.dropna().astype(np.int64))
    assert len(rvset)==1152
    sub['rv']=sub.source_id.isin(rvset)
    assert len(sub)==339385 and sub.rv.sum()==786
    assert set(sub.loc[sub.rv,'source_id'])==set(obs.loc[obs.parent=='True','dr4'].astype(np.int64))
    sel=pd.read_csv(v/'results/volume_detections.tsv',sep='\t')
    new=sel[~sel.source_id.isin(rvset)].copy()
    assert len(new)==443
    by=sub.set_index('source_id')
    new['stratum']=by.loc[new.source_id,'stratum'].values
    np.testing.assert_allclose(new.host_msun,by.loc[new.source_id,'host_msun'],rtol=1.e-6)
    sub['selected']=sub.source_id.isin(sel.source_id)
    stat=sub.groupby('stratum').agg(full=('source_id','size'),excluded=('rv','sum'))
    stat['stars']=stat.full-stat.excluded
    stat['events']=new.groupby('stratum').size()
    stat['orbits_removed']=sub[sub.rv&sub.selected].groupby('stratum').size().reindex(stat.index,fill_value=0)
    stat.to_csv(out/'field_strata.csv')
    sub[sub.rv][['source_id','stratum','host_msun','selected']].to_csv(out/'field_removed.csv',index=False)
    # Include the original stars and all selected trials, with zero denominator controls audited below.
    schedules=pd.read_csv(vol/'sample.tsv',sep='\t')
    schedules['overlap']=schedules.source_id.isin(rvset)
    print('mock schedules also on RV list',schedules.overlap.sum(),flush=True)
    schedules[['star','source_id','host_msun','stratum','overlap','N_parent']].to_csv(out/'schedules.csv',index=False)
    checks=[]
    for source in ['field','twins','intact']:
        cols='star block true_days true_mj true_e area fit_mj period_days bits'.split()
        if source!='intact':cols+=['noise','injected']
        t=pq.read_table(vol/(source+'.parquet'),columns=cols,use_threads=False).to_pandas()
        if source=='intact':t['noise']='intact';t['injected']=True
        t['passed']=(t.bits==0)&(t.fit_mj>=5)&(t.fit_mj<20)
        for (noise,sig),a in t.groupby(['noise','injected']):
            tag=source+'_'+noise
            assert a.star.isin(schedules.star).all()
            blocks=a.groupby(['star','block']).area.sum()
            norm=np.log(80.)*(1 if source=='twins' else np.log(25.))
            np.testing.assert_allclose(blocks,norm,rtol=1e-10)
            assert len(blocks)==a.star.nunique()*3
            checks.append(dict(source=source,scenario=noise,injected=int(sig),observations=len(a),
                             selected=int(a.passed.sum()),schedules=a.star.nunique(),integral=norm))
            if not sig:
                assert a.passed.sum()==0
                continue
            b=a[a.passed]
            count=np.bincount(schedules.set_index('star').loc[a.star.unique(),'stratum'],minlength=12)
            s=schedules.set_index('star').loc[b.star]
            np.savez_compressed(out/(tag+'.npz'),star=b.star.to_numpy(),block=b.block.to_numpy(dtype=np.int8),
              stratum=s.stratum.to_numpy(dtype=np.int8),m=s.host_msun.to_numpy(),p=b.true_days.to_numpy(),
              q=b.true_mj.to_numpy(),e=b.true_e.to_numpy(),fitp=b.period_days.to_numpy(),fitq=b.fit_mj.to_numpy(),
              area=b.area.to_numpy(),counts=count)
    pd.DataFrame(checks).to_csv(out/'field_checks.csv',index=False)
    with np.load(inputs/'physical/survey.npz') as src:
        np.testing.assert_array_equal(sel.source_id,src['source_id'])
        np.testing.assert_allclose(sel.host_msun,src['host'],rtol=1.e-11)
        theta=src['draws'];stats=src['metrics'];labels=list(src['fields'])
    with np.load(inputs/'physical/refinement.npz') as up:
        refined=up['design']=='survey'
        ix=pd.Index(sel.source_id).get_indexer(up['source_id'][refined])
        assert min(ix)>=0 and len(set(ix))==len(ix)
        theta[ix]=up['draws'][refined]
        stats[ix]=up['metrics'][refined]
    new['refined']=new.index.isin(ix)
    for k in ['dark_log','twin_log','dark_ess','twin_ess','dark_max','twin_max']:
        for j in range(2):new['%s_%d'%(k,j)]=stats[new.index,j,labels.index(k)]
    new.to_csv(out/'field_events.csv',index=False)
    np.savez_compressed(out/'field_orbits.npz',id=new.source_id.to_numpy(),theta=theta[new.index].astype('f4'))
    print('parent remaining',stat.stars.sum(),'physical',len(new),'refinements',new.refined.sum(),theta.shape)
    print('dark prior limits',np.min(theta,axis=(0,1,3)),np.max(theta,axis=(0,1,3)))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
