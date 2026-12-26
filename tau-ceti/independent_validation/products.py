"""Per-star and per-transit data for inspection, including training-star omissions."""
from study import *
from outer_archive import outer_stars
from brightness_archive import brightness_stars
from cap_archive import cap_stars
from colour import estimate_field
from apply import apply_row

BATCHES=['train','original','adjacent','outer','brightness','captest','target','positive']
def eval_sets(p,partial=False):
    old=p.ctrl.set_index('source_id')
    for j in p.all:
        s=p.stars[j]
        r=old.loc[s.sid]
        tier=r.tier if str(r.tier)!='screened_other' else 'screened'
        yield ('train' if j in p.train else 'original'),s,dict(HD=int(r.HD),
              SpType=r.SpType,side='central',tier=tier,evidence=r.evidence,source_fit=j)
    for batch,get,table_name in [('adjacent',cohort,'stars'),('outer',outer_stars,'outer_stars'),
                                  ('brightness',brightness_stars,'brightness_stars'),('captest',cap_stars,'captest_stars')]:
        if (partial and batch in ('brightness','captest')) or ('--no-cap' in sys.argv and batch=='captest'):continue
        f=table(table_name).set_index('source_id')
        for s in get():
            r=f.loc[s.sid]
            yield batch,s,dict(HD=int(r.HD),SpType=r.SpType,side=s.st.split,tier=r.tier,
                               evidence=r.evidence,source_fit=-1)
    yield 'target',tau_star(),dict(HD=10700,SpType='G8.5',side='central',tier='target',
                         evidence='Tau Ceti',source_fit=-1)
    yield 'positive',beta_star(),dict(HD=39060,SpType='A6 V',side='blue',tier='positive',
                         evidence='Beta Pic b + c',source_fit=-1)

def ledger(partial=False):
    p=original()
    known=set(meta('calibration',I)['training_source_ids'])
    frozen=meta('calibration',I)
    rows=[]; observations=[];arr=[];ids=[]; inputs=[]
    for batch,s,info in eval_sets(p,partial):
        j=info.pop('source_fit')
        train=p.train[p.train!=j]
        assert len(train)==58-int(batch=='train')
        assert s.sid not in set(p.s.iloc[train].source_id)
        assert (s.sid in known)==(batch=='train')
        q=project(s.X)
        M=np.eye(len(q))-q@q.T
        U=project(M@wave(s.a,GRID)).transpose(0,2,1)
        R=project(M@wave(s.a,P)).transpose(0,2,1)
        E=s.held()
        f=s.a.copy()
        f['G']=s.st.G;f['color']=s.st.color
        who=dict(batch=batch,source_id=s.sid,hip_id=s.hip)
        inputs.append(f[['source_id','transit_id','G','color','year_offset','fov','row','ac_rate','zeta','g_mag','median','weighted']].copy())
        for m,method in enumerate(METHODS):
            names=['raw','G_only','old','visits']
            b=np.stack([fit(p,m,key,train) for key in names])
            if len(train)==58:
                for k,v in zip(names,b):close(v,coefs(m,k)[0])
            bounded=b[-1].copy()
            # The viewer also allows this counterfactual for beta Pic (G=3.8108492).
            # The planet-control analysis always uses the frozen uncapped fit.
            bounded[0]+=bounded[1]*(np.clip(s.st.G,2.81,3.81)-s.st.G)
            cap=s.corr(bounded)
            caperr=errors(E,s,bounded,m)
            adj=s.corr(b)
            y=s.y[:,m]-adj
            pred=M@y.T
            err=errors(E,s,b,m)
            cv=rms(err,axis=1)
            frac=np.sum((U@y.T)**2,axis=1).T/np.sum(pred**2,axis=0)[:,None]
            peak=GRID[np.argmax(frac,axis=1)]
            amp=np.sqrt(np.sum((R@y.T)**2,axis=1).T/len(q))
            delta=amp[0]-amp
            contrast=delta[:,1]-.5*(delta[:,0]+delta[:,2])
            from_model=np.array([bias(r,frozen,method) for r in f.to_dict('records')])
            close(adj[-1],from_model,1.e-7)
            stats=dict(**who,**info,method=method,G=s.st.G,color=s.st.color,n_train=len(train),visits=len(s.g),
                 groups=s.st.groups,ccd=s.st.nccd if hasattr(s.st,'nccd') else int(s.st.ccd),
                 field_fit=estimate_field(s,m,b[-1]),field_adopted=b[-1,4],mean_bias=np.mean(adj[-1]),
                 gain=cv[2]-cv[3],gain_raw=cv[0]-cv[3],annual=contrast[1],visit_contrast=contrast[3],
                 **{'cv_'+k:x for k,x in zip(names,cv)},**{'peak_'+k:x for k,x in zip(names,peak)},
                 **{'power_'+k:x for k,x in zip(names,np.max(frac,axis=1))})
            rows.append(stats)
            ids.append((s.sid,method))
            extra=y[-1]+adj[-1]-cap
            term=np.sum((U@extra)**2,axis=1)/np.sum((M@extra)**2)
            stats['peak_capped']=GRID[term.argmax()]
            stats['cv_capped']=rms(caperr)
            stats['mean_capped']=np.mean(cap)
            arr.append(np.vstack([frac[[0,2,3]],term]))
            observations.append(pd.DataFrame(dict(**who,method=method,transit_id=f.transit_id,group=s.g,year=2017.5+f.year_offset,
                       fov=f.fov,row=f.row,raw=s.y[:,m],bias=adj[3],corrected=y[3],resid5=pred[:,3],
                       held_raw=err[0],held_old=err[2],held_visits=err[3],capped_bias=cap,held_capped=caperr)))
        if len(rows)%60==0:print('Built',len(rows)//2,'per-star records',flush=True)
    t=pd.DataFrame(rows)
    assert t.source_id.nunique()==len(t)//2
    for batch,k in [('adjacent','stars'),('outer','outer_stars'),('brightness','brightness_stars'),('captest','captest_stars')]:
        if (partial and batch in ('brightness','captest')) or ('--no-cap' in sys.argv and batch=='captest'):continue
        a=table(k).set_index('source_id')
        b=t[(t.batch==batch)&(t.method=='median')].set_index('source_id').loc[a.index]
        close(b[['cv_raw','cv_old','cv_visits','gain']],a[['cv_raw','cv_old','cv_visits','gain']])
        if batch in ('brightness','captest'):close(b.cv_capped,a.cv_capped)
    store_table('correction_input',pd.concat(inputs,ignore_index=True))
    store_table('comparison_stars',t)
    store_table('comparison_visits',pd.concat(observations,ignore_index=True))
    # This quantization is for the interactive display only. The TSV summaries are full precision.
    np.savez_compressed(O/'display_spectra.npz',indices=np.array(ids),days=GRID,power=np.round(np.array(arr)*10000).astype(np.uint16))
    stats=[]
    for (batch,method),f in t.groupby(['batch','method']):
        for name,u in [('all',f)]+list(f.groupby('tier')):
            stats.append(dict(batch=batch,method=method,tier=name,n=len(u),before=u.cv_old.median(),
                   after=u.cv_visits.median(),gain=u.gain.median(),improve=int((u.gain>0).sum())))
    store_table('comparison_summary',stats)
    print(pd.DataFrame(stats).query("method=='median' and tier in ['all','screened_RV']").round(3).to_string(index=False))
def target():
    s=tau_star()
    f=s.a.copy()
    f['G']=s.st.G;f['color']=s.st.color
    basic=['source_id','transit_id','G','color','year_offset','fov','row','ac_rate','zeta','g_mag','median','weighted']
    store_table('tau_input',f[basic])
    keep=f[basic+['ccd','group','n_gate4','n_sat']].copy()
    keep['year']=2017.5+keep.year_offset
    for m,method in enumerate(METHODS):
        b=coefs(m,'visits')
        bias=s.corr(b)
        u,v=interval(bias[1:])
        tag=method+'_'
        coeff=b[0]
        keep[tag+'mean_part']=coeff[:4]@s.H
        keep[tag+'field_part']=s.Z[:,0]*coeff[4]
        keep[tag+'row_part']=s.Z[:,1:7]@coeff[5:11]
        keep[tag+'remaining_part']=s.Z[:,7:]@coeff[11:]
        close(keep[[tag+k+'_part' for k in ['mean','field','row','remaining']]].sum(1),bias[0])
        keep[tag+'bias_uas']=bias[0];keep[tag+'bias_lo']=u;keep[tag+'bias_hi']=v
        keep[tag+'add_to_al_uas']=-bias[0]
        vals=s.y[:,m]-bias[0]
        keep[tag+'corrected_uas']=vals
        a=table('tau_visits').query("method==@method and fit=='base'")
        assert list(a.transit_id)==list(f.transit_id)
        close(a.signed,vals)
        for k in ['residual_5','orbit_385','predicted_590','held_5','held_9']:
            keep[tag+k]=a[k].to_numpy()
    store_table('tau_ceti_corrections',keep)
    print('Signed bias range',keep.median_bias_uas.min(),keep.median_bias_uas.max(),flush=True)
if __name__=='__main__':
    target()
    ledger('--core' in sys.argv)

